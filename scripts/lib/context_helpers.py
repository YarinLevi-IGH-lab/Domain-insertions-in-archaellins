"""Helpers for step 05 (genomic context / archaellum-operon annotation).

Owned by step 05; kept out of lib/common.py on purpose. All network access goes
through lib.common (cached under data/raw/, logged in logs/api_calls.jsonl).

Contents
--------
* Reference neighbourhood proteins (curated UniProt/UniParc accessions) and
  the builder that fetches them -> data/interim/reference_neighbourhood_proteins.{tsv,fasta}
* Contig length lookup (efetch rettype=docsum, XML; works for new WGS contigs
  for which esummary returns "Invalid uid") and grid-aligned region fetch.
* GenBank region parsing into absolute-coordinate CDS records.
* BLAST helpers (best hit with query/subject coverage from merged HSPs).
* Product/gene annotation keyword rules.
* Distance / relative-position helpers.
"""
from __future__ import annotations

import logging
import csv
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from .common import LOGS, ROOT, cached_id_batches, eutils, run_tool, uniprot_get, UNIPROT

# --------------------------------------------------------------------------- #
# Categories
# --------------------------------------------------------------------------- #
OPERON_CATS = ["flaH", "flaI", "flaJ", "flaF", "flaG", "flaCDE", "flaX"]
CHE_CATS = ["cheA", "cheB", "cheC", "cheD", "cheF", "cheR", "cheW", "cheY", "mcp"]
DECOY_CATS = ["T4P_ATPase", "T4P_platform", "T4P_pilin", "KaiC_RadA"]
# N-termini of these categories compete with archaellin N-termini (class III signal peptides)
NTERM_DECOY_CATS = ["T4P_pilin", "flaF", "flaG"]
ARCHAELLIN_CAT = "archaellin"

# --------------------------------------------------------------------------- #
# Curated reference proteins (UniProtKB) — selected from UniProt REST searches of
# six model archaea (queries in MODEL_ORG_QUERY; results saved for audit). Each
# entry: accession, category, label, selection note. FlaH/FlaI/FlaJ come from the
# PI's input/flaH_I_J.xlsx (UniParc UPIs) and are added at run time.
# Decoys (non-archaellum type IV filament ATPases/platform proteins and RecA/KaiC
# family ATPases) compete for the best hit so that pilus homologs of ArlI/ArlJ
# and KaiC/RadA homologs of ArlH are not called archaellum genes.
# --------------------------------------------------------------------------- #
MODEL_ORGS = {
    64091: "Halobacterium salinarum NRC-1",
    309800: "Haloferax volcanii DS2",
    267377: "Methanococcus maripaludis S2",
    330779: "Sulfolobus acidocaldarius DSM 639",
    186497: "Pyrococcus furiosus DSM 3638",
    272569: "Haloarcula marismortui ATCC 43049",
}
MODEL_ORG_QUERY = ("organism_id:{oid} AND (gene:fla* OR gene:arl* OR gene:che* OR gene:htr* "
                   "OR gene:mcp* OR gene:fap* OR gene:flp* OR protein_name:chemotaxis "
                   "OR protein_name:flagell* OR protein_name:archaell* OR protein_name:transducer)")
EXTRA_QUERIES = {
    "cheF_archaea": "taxonomy_id:2157 AND (gene:cheF OR gene:cheF1 OR gene:cheF2 OR protein_name:CheF)",
    "flaX_archaea": "taxonomy_id:2157 AND (gene:flaX OR gene:arlX OR protein_name:FlaX OR protein_name:ArlX)",
    "Sac_T4P": "organism_id:330779 AND (gene:Saci_1494 OR gene:Saci_1495 OR gene:Saci_2317 OR gene:Saci_2318)",
    "Hfx_pilBC": "organism_id:309800 AND (gene:pilB* OR gene:pilC*)",
    "radA_kaiC": "(organism_id:186497 OR organism_id:309800 OR organism_id:330779 OR organism_id:267377) "
                 "AND (gene:radA OR protein_name:KaiC)",
    "archaellin_dev": "accession:Q9C4Q2 OR accession:Q9C4Q0 OR accession:Q5V881",
    "pilins": "(organism_id:309800 AND gene:pilA*) OR (organism_id:267377 AND protein_name:pilin) "
              "OR (taxonomy_id:2157 AND reviewed:true AND protein_name:pilin)",
}

# Corrections to the PI's flaH_I_J.xlsx (verified 2026-10-18 by UniParc cross-references
# and all-vs-all blastp of the reference set; see report):
PI_REF_OVERRIDES = {
    # 'Hbt FlaI' = identical to Q9HR79 (gspE2/VNG_0823G) = PilB1 type IV pilus ATPase
    # (UniParc xrefs 'pilB1'); 67% id to Hfx PilB3, <=37% id to the other FlaI references.
    "UPI000164DA0C": ("T4P_ATPase", "PI listed as Hbt FlaI; UniParc = Hbt PilB1 (OE pilB1, VNG_0823G gspE2); "
                                    "reassigned to decoy T4P_ATPase"),
    # 'Hbt FlaH' = OE_4365F/VNG_2400H, 192 aa 'KaiC-like domain-containing protein' (DUF7090),
    # outside the fla cluster; no blastp similarity (E<=1e-3) to any other FlaH reference.
    "UPI000164DAFC": ("excluded", "PI listed as Hbt FlaH; UniParc = OE_4365F KaiC-like/DUF7090 protein with no "
                                  "similarity to other FlaH; excluded (true Hbt ArlH = Q9HQY2 VNG_0950G)"),
}

CURATED_REFS = [
    # --- true H. salinarum NRC-1 ArlH / ArlI (replace the PI entries above)
    ("Q9HQY2", "flaH", "fapH/arlH", "VNG_0950G 'Flagella-related protein H'; 69-75% id to Hfx/Hma ArlH"),
    ("Q9HQY3", "flaI", "gspE3/arlI", "VNG_0949G; 63-83% id to Hfx/Hma ArlI; next to fapJ (VNG_0947G)"),
    # --- archaellins (full length; their N-terminal region (lib.common.nterm_region_length) also seeds the N-term DB)
    ("P61116", ARCHAELLIN_CAT, "flaB1", "UniProt gene flaB1"),
    ("P13077", ARCHAELLIN_CAT, "flaB2", "UniProt gene flaB2"),
    ("P13078", ARCHAELLIN_CAT, "flaB3", "UniProt gene flaB3"),
    ("P61118", ARCHAELLIN_CAT, "flaA1a", "UniProt gene flaA1a"),
    ("P13075", ARCHAELLIN_CAT, "flaA2", "UniProt gene flaA2"),
    ("D4GWY0", ARCHAELLIN_CAT, "flgA1/arlA1", "UniProt gene flgA1"),
    ("D4GWY2", ARCHAELLIN_CAT, "flgA2/arlA2", "UniProt gene flgA2"),
    ("Q6LWP3", ARCHAELLIN_CAT, "flaB1", "UniProt gene flaB1"),
    ("Q6LWP2", ARCHAELLIN_CAT, "flaB2", "UniProt gene flaB2"),
    ("Q6LWP1", ARCHAELLIN_CAT, "flaB3", "UniProt gene flaB3"),
    ("Q4J9K5", ARCHAELLIN_CAT, "flaB", "Saci_1178, 'Flagellin' in fla operon"),
    ("Q8U3W3", ARCHAELLIN_CAT, "flaB2", "PF0338 'Flagellin b2'"),
    ("Q8U3W4", ARCHAELLIN_CAT, "flaB", "PF0337 'Flagellin'"),
    ("A0A0B4ZYM1", ARCHAELLIN_CAT, "flaB0", "UniProt gene flaB0"),
    ("Q5V0B8", ARCHAELLIN_CAT, "flaB", "rrnAC2198 flaB"),
    ("Q5V881", ARCHAELLIN_CAT, "flaA2", "pNG1026 flaA2 (plasmid; solved structure)"),
    ("Q9C4Q2", ARCHAELLIN_CAT, "flaB1", "M. thermolithotrophicus flaB1 (solved structure)"),
    ("Q9C4Q0", ARCHAELLIN_CAT, "flaB3", "M. thermolithotrophicus flaB3"),
    # --- ArlF
    ("Q6LWN7", "flaF", "flaF", "MMP1672 flaF"),
    ("Q4J9K8", "flaF", "flaF", "Saci_1175 'Conserved flagellar protein F'"),
    ("D4GWY7", "flaF", "arlF", "HVO_1214 arlF"),
    ("Q5V0C5", "flaF", "flaF", "rrnAC2190 flaF"),
    # --- ArlG
    ("Q6LWN6", "flaG", "flaG", "MMP1673 flaG"),
    ("Q4J9K7", "flaG", "flaG", "Saci_1176 'Flagellar protein FlaG'"),
    ("D4GWY8", "flaG", "arlG", "HVO_1215 arlG"),
    ("Q5V0C6", "flaG", "flaG", "rrnAC2187 'Flagella-related protein G'"),
    ("Q8U3W8", "flaG", "flaG", "PF0333 'Flagella-related protein g'"),
    # --- ArlC/D/E (incl. CE fusion)
    ("Q6LWP0", "flaCDE", "flaC", "MMP1669 flaC"),
    ("Q6LWN9", "flaCDE", "flaD", "MMP1670 flaD"),
    ("Q6LWN8", "flaCDE", "flaE", "MMP1671 flaE"),
    ("D4GWY6", "flaCDE", "arlCE", "HVO_1213 arlCE fusion"),
    ("D4GWW3", "flaCDE", "arlD2", "HVO_1200 arlD2"),
    ("D4GWW9", "flaCDE", "arlD1", "HVO_1203 arlD1"),
    ("Q8U3W5", "flaCDE", "flaC", "PF0336 'Flagellar protein FlaC'"),
    ("Q8U3W6", "flaCDE", "flaD", "PF0335 'Flagella-related protein d'"),
    ("Q9HQY0", "flaCDE", "flaCE", "VNG_0954C 'FlaD/E domain-containing'"),
    ("Q9HQX9", "flaCDE", "fapE", "VNG_0955G 'Flagella-related protein E'"),
    ("Q5V0C4", "flaCDE", "fapE1", "rrnAC2191 'Flagella-related protein E'"),
    ("Q5V245", "flaCDE", "fapE2", "rrnAC1482 'Flagella-related protein E'"),
    # --- ArlX (Thermoproteota)
    ("Q4J9K6", "flaX", "flaX", "Saci_1177 flaX"),
    ("A0A8F5C010", "flaX", "flaX", "Saccharolobus shibatae 'Flagella-related protein FlaX'"),
    # --- chemotaxis
    ("Q9HQW7", "cheA", "cheA", "VNG_0971G"), ("D4GWZ9", "cheA", "cheA", "HVO_1223"),
    ("Q6LYR1", "cheA", "cheA", "MMP0927"), ("Q5V0B2", "cheA", "cheA3", "rrnAC2205"),
    ("P0DMI2", "cheB", "cheB", "VNG_0973G"), ("D4GX02", "cheB", "cheB", "HVO_1224"),
    ("P62647", "cheB", "cheB", "MMP0926"), ("Q5V0B3", "cheB", "cheB", "rrnAC2204"),
    ("F2Z5Y8", "cheC", "cheC1", "VNG_0970G"), ("Q9HPJ6", "cheC", "cheC2", "VNG_1607G"),
    ("D4GWX3", "cheC", "cheC", "HVO_1206"), ("Q5V4K4", "cheC", "cheC1", "rrnAC0528"),
    ("Q5V2Q2", "cheC", "cheC2", "rrnAC1258"),
    ("Q9HQW9", "cheD", "cheD", "VNG_0967G"), ("D4GWX2", "cheD", "cheD", "HVO_1205"),
    ("Q6LYR0", "cheD", "cheD", "MMP0928"), ("Q5V0C3", "cheD", "cheD", "rrnAC2192"),
    ("B0R4J3", "cheF", "cheF1", "Hbt. salinarum R1 OE_2402F"), ("B0R4J4", "cheF", "cheF2", "Hbt. salinarum R1 OE_2404R"),
    ("D4GWZ6", "cheF", "cheF1", "HVO_1221"), ("D4GWZ4", "cheF", "cheF2", "HVO_1219"),
    ("Q59010", "cheF", "cheF-like", "M. jannaschii MJ1615 'CheF taxis protein family'"),
    ("Q9HQX0", "cheR", "cheR", "VNG_0966G"), ("D4GWZ8", "cheR", "cheR", "HVO_1222"),
    ("Q6LYQ8", "cheR", "cheR", "MMP0930"), ("Q5V0B1", "cheR", "cheR", "rrnAC2206"),
    ("Q9HQW5", "cheW", "cheW1", "VNG_0976G"), ("Q9HQY8", "cheW", "cheW2", "VNG_0942G"),
    ("D4GX03", "cheW", "cheW1", "HVO_1225"), ("Q6LYR3", "cheW", "cheW", "MMP0925"),
    ("Q5V0B4", "cheW", "cheW1", "rrnAC2203"),
    ("F2Z6H5", "cheY", "cheY", "VNG_0974G"), ("D4GWX6", "cheY", "cheY", "HVO_1207"),
    ("Q6LYQ5", "cheY", "cheY", "MMP0933"), ("Q5V0C1", "cheY", "cheY", "rrnAC2194"),
    ("P0DMI3", "mcp", "htr1", "Hbt. salinarum HtrI"), ("Q9HP81", "mcp", "htr2", "Hbt. salinarum HtrII"),
    ("Q6LYQ9", "mcp", "mcp", "MMP0929 MCP (che cluster)"), ("D4GSF1", "mcp", "basT", "HVO_0554 BasT"),
    # --- decoys: non-archaellum type IV filament machinery and RecA/KaiC ATPases
    ("Q4J8S4", "T4P_ATPase", "upsE", "Saci_1494 UV-inducible pilus ATPase"),
    ("Q4J6H9", "T4P_ATPase", "aap-ATPase", "Saci_2317 'Type II/IV secretion system protein' (Aap pilus locus)"),
    ("D4GSL6", "T4P_ATPase", "pilB1", "HVO_0620"), ("D4GVL0", "T4P_ATPase", "pilB3", "HVO_1034"),
    ("Q4J8S3", "T4P_platform", "upsF", "Saci_1495 UV-inducible pilus membrane protein"),
    ("Q4J6H8", "T4P_platform", "aap-membrane", "Saci_2318 (Aap pilus locus)"),
    ("D4GSL5", "T4P_platform", "pilC1", "HVO_0619"), ("D4GVK9", "T4P_platform", "pilC3", "HVO_1033"),
    # archaeal type IV pilins (class III signal peptide like archaellins): decoys for the
    # full-length DB and, by their N-termini, for the archaellin N-terminal test
    ("D4GV79", "T4P_pilin", "pilA1", "HVO_0972"), ("D4GU75", "T4P_pilin", "pilA2", "HVO_2062"),
    ("D4GT29", "T4P_pilin", "pilA3", "HVO_2450"), ("D4GT31", "T4P_pilin", "pilA4", "HVO_2451"),
    ("D4GRU0", "T4P_pilin", "pilA5", "HVO_A0632"), ("D4GRU1", "T4P_pilin", "pilA6", "HVO_A0633"),
    ("Q6LWM4", "T4P_pilin", "epdE", "MMP1685 major pilin"), ("Q6M0N7", "T4P_pilin", "epdA", "MMP0233"),
    ("Q6M0N4", "T4P_pilin", "epdB", "MMP0236"), ("Q6M0N3", "T4P_pilin", "epdC", "MMP0237"),
    ("Q6LZM4", "T4P_pilin", "MMP0600", "probable minor pilin"), ("Q6LZM3", "T4P_pilin", "MMP0601", "probable minor pilin"),
    ("Q6LZC0", "T4P_pilin", "MMP0709", "probable minor pilin"),
    ("P81322", "T4P_pilin", "MJ0832.1", "probable pilin"), ("P81323", "T4P_pilin", "MJ0835.1", "probable pilin"),
    ("O74036", "KaiC_RadA", "radA", "PF1926"), ("Q48328", "KaiC_RadA", "radA", "HVO_0104"),
    ("D4GWY5", "KaiC_RadA", "cirA", "HVO_1212 KaiC-type (inside Hfx arl cluster)"),
    ("D4GWL2", "KaiC_RadA", "cirB", "HVO_2364 KaiC-type"),
    ("Q8U4I5", "KaiC_RadA", "kaiC-like", "PF0102 KaiC domain"),
]


def _api_log_index() -> dict:
    """{(url, params_json): first retrieval utc} from logs/api_calls.jsonl."""
    idx = {}
    p = LOGS / "api_calls.jsonl"
    if p.exists():
        with open(p, encoding="utf-8") as fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                k = (r.get("url"), json.dumps(r.get("params", {}), sort_keys=True))
                idx.setdefault(k, r.get("utc"))
    return idx


def _parse_fasta_text(text: str) -> list[tuple[str, str]]:
    out, hdr, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(seq)))
            hdr, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if hdr is not None:
        out.append((hdr, "".join(seq)))
    return out


def read_fasta(path: Path) -> list[tuple[str, str]]:
    return _parse_fasta_text(Path(path).read_text(encoding="utf-8"))


def build_reference_set(cfg: dict, out_tsv: Path, out_fasta: Path, search_tsv: Path, logger) -> list[dict]:
    """Fetch curated reference proteins + PI's FlaH/I/J UPIs; write TSV/FASTA."""
    import openpyxl

    log_idx = None
    # 1) audit searches (cached); saved so the selection can be reviewed
    search_rows = []
    queries = {f"model_{oid}": MODEL_ORG_QUERY.format(oid=oid) for oid in MODEL_ORGS}
    queries.update(EXTRA_QUERIES)
    fields = "accession,id,gene_names,protein_name,organism_name,organism_id,length,reviewed"
    for qname, q in queries.items():
        txt = uniprot_get("uniprotkb/search", ext="tsv", query=q, format="tsv", fields=fields, size=500)
        rows = list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
        for r in rows:
            r["query_name"] = qname
            r["query"] = q
        search_rows.extend(rows)
        logger.info("UniProt search %s: %d entries", qname, len(rows))
    with open(search_tsv, "w", encoding="utf-8", newline="") as fh:
        cols = ["query_name", "query", "Entry", "Entry Name", "Gene Names", "Protein names", "Organism",
                "Organism (ID)", "Length", "Reviewed"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(search_rows)
    searched_accs = {r["Entry"] for r in search_rows}

    refs = []
    # 2) PI FlaH/FlaI/FlaJ (UniParc)
    xlsx = ROOT / cfg["inputs"]["flaHIJ_refs"]
    ws = openpyxl.load_workbook(xlsx, data_only=True).active
    header = [c.value for c in next(ws.iter_rows(min_row=1, max_row=1))]
    for row in ws.iter_rows(min_row=2, values_only=True):
        rec = dict(zip(header, row))
        sp = (rec.get("species") or "").strip()
        for gene in ("flaH", "flaI", "flaJ"):
            upi = (rec.get(gene) or "").strip()
            if not upi:
                continue
            path = f"uniparc/{upi}.fasta"
            try:
                txt = uniprot_get(path, ext="fasta")
                recs = _parse_fasta_text(txt)
            except Exception as err:  # noqa: BLE001
                logger.warning("UniParc %s (%s %s) not retrieved: %s", upi, sp, gene, err)
                continue
            if not recs:
                logger.warning("UniParc %s empty", upi)
                continue
            cat, note = gene, "PI-provided flaH_I_J.xlsx"
            if upi in PI_REF_OVERRIDES:
                cat, note = PI_REF_OVERRIDES[upi]
                logger.warning("PI reference %s (%s %s) -> %s: %s", upi, sp, gene, cat, note)
            refs.append({"accession": upi, "category": cat, "gene": gene, "organism": sp,
                         "source": f"UniParc ({xlsx.name})", "protein_name": f"{gene} (PI reference)",
                         "selection_note": note, "sequence": recs[0][1],
                         "_url": UNIPROT + path})
    # 3) curated UniProtKB entries
    for acc, cat, label, note in CURATED_REFS:
        path = f"uniprotkb/{acc}.fasta"
        try:
            txt = uniprot_get(path, ext="fasta")
            recs = _parse_fasta_text(txt)
        except Exception as err:  # noqa: BLE001
            logger.warning("UniProtKB %s (%s) not retrieved: %s", acc, cat, err)
            continue
        if not recs:
            logger.warning("UniProtKB %s (%s) returned no sequence", acc, cat)
            continue
        hdr, seq = recs[0]
        os_m = re.search(r" OS=(.+?) OX=", hdr)
        ox_m = re.search(r" OX=(\d+)", hdr)
        gn_m = re.search(r" GN=(\S+)", hdr)
        pn_m = re.match(r"\S+\s+(.+?) OS=", hdr)
        refs.append({"accession": acc, "category": cat, "gene": gn_m.group(1) if gn_m else label,
                     "organism": os_m.group(1) if os_m else "", "source": "UniProtKB",
                     "protein_name": pn_m.group(1) if pn_m else "",
                     "selection_note": f"{label}; {note}; in_audit_search={acc in searched_accs}",
                     "taxid": ox_m.group(1) if ox_m else "",
                     "sequence": seq, "_url": UNIPROT + path})

    # de-duplicate identical sequences (keep first; warn on category conflicts)
    seen: dict[str, dict] = {}
    final = []
    for r in refs:
        h = hashlib.sha1(r["sequence"].encode()).hexdigest()
        if h in seen:
            if seen[h]["category"] != r["category"]:
                logger.warning("identical sequence %s (%s) and %s (%s)", r["accession"], r["category"],
                               seen[h]["accession"], seen[h]["category"])
            continue
        seen[h] = r
        final.append(r)

    log_idx = _api_log_index()
    for i, r in enumerate(final, 1):
        r["ref_id"] = f"REF{i:03d}_{r['category']}"
        r["length_aa"] = len(r["sequence"])
        r["retrieval_utc"] = log_idx.get((r.pop("_url"), json.dumps({}, sort_keys=True)), "")

    cols = ["ref_id", "category", "gene", "organism", "accession", "source", "retrieval_utc",
            "protein_name", "length_aa", "selection_note"]
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(final)
    with open(out_fasta, "w", encoding="utf-8") as fh:
        for r in final:
            if r["category"] == "excluded":
                continue
            fh.write(f">{r['ref_id']} {r['accession']} {r['gene']} [{r['organism']}]\n{r['sequence']}\n")

    # coverage report: categories per model organism
    expected = OPERON_CATS + CHE_CATS + [ARCHAELLIN_CAT]
    by_cat = {}
    for r in final:
        by_cat.setdefault(r["category"], []).append(r["organism"])
    for c in expected + DECOY_CATS:
        logger.info("reference %-12s n=%d (%s)", c, len(by_cat.get(c, [])),
                    "; ".join(sorted({o.split(' (')[0] for o in by_cat.get(c, [])})))
    # which categories were NOT retrieved for each model organism (UniProtKB curated part;
    # FlaH/I/J come from the PI table for all six)
    for oid, oname in MODEL_ORGS.items():
        have = {r["category"] for r in final if r.get("taxid") == str(oid)}
        missing = [c for c in OPERON_CATS[3:] + CHE_CATS + [ARCHAELLIN_CAT] if c not in have]
        logger.info("model organism %s: not retrieved from UniProtKB: %s", oname, ", ".join(missing) or "-")
    return final


# --------------------------------------------------------------------------- #
# Contig lengths and region fetch
# --------------------------------------------------------------------------- #
def contig_info(nuc_accs: list[str], batch: int = 200) -> dict[str, dict]:
    """{nuc_acc: {length, title}} via efetch db=nuccore rettype=docsum retmode=xml.

    esummary rejects new-style WGS contig accessions ("Invalid uid"), the docsum
    efetch does not. Accessions are matched with and without version. A batch that
    NCBI keeps rejecting (HTTP 500) is split in halves until the offending accession
    is isolated; isolated failures get no contig length (window truncation is then
    reported as unknown) and are logged.
    """
    out: dict[str, dict] = {}
    failed: list[str] = []

    def fetch(chunk: list[str]) -> list[str]:
        try:
            return [eutils("efetch.fcgi", ext="xml", post=True, db="nuccore", id=",".join(chunk),
                           rettype="docsum", retmode="xml")]
        except RuntimeError:
            if len(chunk) == 1:
                failed.append(chunk[0])
                return []
            mid = len(chunk) // 2
            return fetch(chunk[:mid]) + fetch(chunk[mid:])

    accs = sorted(set(nuc_accs))
    for chunk in cached_id_batches("efetch.fcgi", accs, batch, db="nuccore", rettype="docsum", retmode="xml"):
        for x in fetch(chunk):
            try:
                root = ET.fromstring(x)
            except ET.ParseError:
                continue
            for ds in root.iter("DocSum"):
                d = {it.get("Name"): (it.text or "") for it in ds.iter("Item")}
                av = d.get("AccessionVersion", "")
                if not av:
                    continue
                rec = {"length": int(d["Length"]) if d.get("Length", "").isdigit() else None,
                       "title": d.get("Title", "")}
                out[av] = rec
                out.setdefault(av.split(".")[0], rec)
    if failed:
        logging.getLogger("05_genomic_context").warning(
            "contig_info: %d accessions failed at NCBI (no contig length): %s", len(failed), failed[:20])
    return {a: out.get(a) or out.get(a.split(".")[0]) for a in accs}


def grid_region(start: int, stop: int, window: int, grid: int, contig_len: int | None) -> tuple[int, int]:
    """Grid-aligned fetch interval that contains [start-window, stop+window].

    Aligning to a grid lets nearby proteins on the same contig share one cached fetch.
    """
    lo = max(1, start - window)
    hi = stop + window
    fs = ((lo - 1) // grid) * grid + 1
    fe = -(-hi // grid) * grid
    if contig_len:
        fe = min(fe, contig_len)
    return fs, fe


def fetch_region_gb(nuc_acc: str, fs: int, fe: int) -> str:
    return eutils("efetch.fcgi", ext="gb", db="nuccore", id=nuc_acc, rettype="gbwithparts",
                  retmode="text", seq_start=fs, seq_stop=fe)


def parse_region(gb_text: str, fs: int) -> dict:
    """Parse a GenBank region; return header info and CDS list in absolute coordinates."""
    from Bio import SeqIO
    try:
        rec = next(SeqIO.parse(io.StringIO(gb_text), "genbank"))
    except ValueError:
        # Rarely NCBI returns records whose 21-column feature indent is replaced by
        # binary junk; blank such indents and retry.
        fixed = "\n".join((" " * 21 + ln[21:]) if re.search(r"[^\x20-\x7e]", ln[:21]) else ln
                          for ln in gb_text.splitlines())
        rec = next(SeqIO.parse(io.StringIO(fixed), "genbank"))
    dbx = {}
    for x in rec.dbxrefs:
        if ":" in x:
            k, v = x.split(":", 1)
            dbx.setdefault(k.strip(), v.strip())
    src_q = {}
    for f in rec.features:
        if f.type == "source":
            src_q = f.qualifiers
            break
    plasmid = src_q.get("plasmid", [""])[0]
    chromosome = src_q.get("chromosome", [""])[0]
    cds = []
    for f in rec.features:
        if f.type != "CDS":
            continue
        q = f.qualifiers
        loc = f.location
        s_rel, e_rel = int(loc.start) + 1, int(loc.end)
        strand = "+" if loc.strand == 1 else ("-" if loc.strand == -1 else ".")
        partial = ("<" in str(loc)) or (">" in str(loc))
        cds.append({
            "start": s_rel + fs - 1, "end": e_rel + fs - 1, "strand": strand,
            "protein_id": q.get("protein_id", [""])[0],
            "locus_tag": q.get("locus_tag", [""])[0],
            "gene": q.get("gene", [""])[0],
            "product": q.get("product", [""])[0],
            "note": q.get("note", [""])[0],
            "translation": q.get("translation", [""])[0],
            "pseudo": ("pseudo" in q) or ("pseudogene" in q),
            "partial_in_fetch": partial,
            "joined": len(getattr(loc, "parts", [loc])) > 1,
        })
    cds.sort(key=lambda c: (c["start"], c["end"]))
    return {
        "record_len": len(rec), "definition": rec.description, "topology": rec.annotations.get("topology", ""),
        "biosample": dbx.get("BioSample", ""), "bioproject": dbx.get("BioProject", ""),
        "dblink_assembly": dbx.get("Assembly", ""), "plasmid": plasmid, "chromosome": chromosome,
        "organism": rec.annotations.get("organism", ""), "cds": cds,
    }


# --------------------------------------------------------------------------- #
# BLAST
# --------------------------------------------------------------------------- #
BLAST_FIELDS = "qseqid sseqid evalue bitscore pident length qstart qend sstart send qlen slen"


def _rel(p: Path, base: Path) -> str:
    import os
    return os.path.relpath(Path(p).resolve(), Path(base).resolve())


# BLAST+ 2.17 on Windows refuses absolute DB paths ("You do not have write
# permissions"), so DBs are addressed relative to their folder (cwd).
def makeblastdb(fasta: Path, db_prefix: Path, step: str, logger=None):
    db_prefix.parent.mkdir(parents=True, exist_ok=True)
    base = db_prefix.parent
    run_tool("makeblastdb", ["-in", _rel(fasta, base), "-dbtype", "prot", "-out", db_prefix.name,
                             "-title", db_prefix.name], step=step, cwd=base, logger=logger)


def blastp(query: Path, db_prefix: Path, out: Path, evalue: float, step: str, threads: int = 4,
           extra: list | None = None, logger=None):
    base = db_prefix.parent
    args = ["-query", _rel(query, base), "-db", db_prefix.name, "-out", _rel(out, base), "-evalue", evalue,
            "-outfmt", f"6 {BLAST_FIELDS}", "-max_target_seqs", 100, "-num_threads", threads]
    run_tool("blastp", args + (extra or []), step=step, cwd=base, logger=logger)


def _merged_len(intervals: list[tuple[int, int]]) -> int:
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted((min(a, b), max(a, b)) for a, b in intervals):
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        tot += cur_e - cur_s + 1
    return tot


def parse_blast_pairs(path: Path) -> dict[str, list[dict]]:
    """{qseqid: [per-subject summary sorted by best bitscore desc]}.

    Per (query, subject): min E-value, max HSP bitscore, pident of the best HSP,
    query/subject coverage = merged HSP length / sequence length.
    """
    pairs: dict[tuple[str, str], dict] = {}
    if not Path(path).exists():
        return {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q, s = p[0], p[1]
            ev, bs, pid = float(p[2]), float(p[3]), float(p[4])
            qs, qe, ss, se, ql, sl = map(int, p[6:12])
            d = pairs.setdefault((q, s), {"sseqid": s, "evalue": ev, "bitscore": bs, "pident": pid,
                                          "qiv": [], "siv": [], "qlen": ql, "slen": sl})
            if bs > d["bitscore"]:
                d["bitscore"], d["pident"] = bs, pid
            d["evalue"] = min(d["evalue"], ev)
            d["qiv"].append((qs, qe))
            d["siv"].append((ss, se))
    out: dict[str, list[dict]] = {}
    for (q, s), d in pairs.items():
        d["qcov"] = round(_merged_len(d.pop("qiv")) / d["qlen"], 3)
        d["scov"] = round(_merged_len(d.pop("siv")) / d["slen"], 3)
        out.setdefault(q, []).append(d)
    for q in out:
        out[q].sort(key=lambda d: (-d["bitscore"], d["evalue"]))
    return out


# --------------------------------------------------------------------------- #
# Annotation keyword rules (product + gene name). First matching rule wins.
# 'ambiguous' categories are reported but never counted as archaellum genes.
# --------------------------------------------------------------------------- #
def _letter_rx(letters: str) -> str:
    return (rf"\b(?:fla|arl|fap|flp)[-_ ]?(?:{letters})\d?\b"
            rf"|flagell\w*(?:[- ](?:accessory|related|associated|motor|biogenesis|assembly))?[- ]protein (?:{letters})\b"
            rf"|arl cluster protein arl(?:{letters})\b")


ANNOT_RULES = [
    ("cheD", r"\bche[-_ ]?D\d*\b|chemoreceptor glutamine deamidase"),
    ("cheB", r"\bche[-_ ]?B\d*\b|protein-glutamate methylesterase"),
    ("cheR", r"\bche[-_ ]?R\d*\b|protein-glutamate O-methyltransferase"),
    ("cheA", r"\bche[-_ ]?A\d*\b"),
    ("cheC", r"\bche[-_ ]?C\d*\b"),
    ("cheF", r"\bche[-_ ]?F\d*\b"),
    ("cheW", r"\bche[-_ ]?W\d*\b"),
    ("cheY", r"\bche[-_ ]?Y\d*\b"),
    ("mcp", r"methyl-accepting|\btransducer\b|\bhtr\d+[a-z]?\b|\bhtr[IV]+\b|\bMCP\b|chemoreceptor"),
    ("flaH", _letter_rx("H")),
    ("flaI", _letter_rx("I")),
    ("flaJ", _letter_rx("J")),
    ("flaF", _letter_rx("F")),
    ("flaG", _letter_rx("G")),
    ("flaX", _letter_rx("X")),
    ("flaCDE", _letter_rx(r"C|D|E|CE|DE|CD|C/E|D/E|D\\E|C\\E")),
    ("archaellin_or_pilin_ambiguous", r"archaellin/type IV pilin|type IV pilin.*archaellin"),
    ("archaellin", r"flagellin|archaellin|\b(?:fla|arl|flg)[AB]\d*[a-z]?\b"),
    ("che_unspecified", r"chemotaxis|\btaxis protein"),
    ("fla_unspecified_ambiguous", r"flagell|archaell"),
    ("T4F_platform_ambiguous", r"type II secretion system F|\bGspF\b|\bTadC\b|\bPilC\b|"
                                r"pilus biogenesis complex membrane|pilus assembly protein"),
    ("T4F_ATPase_ambiguous", r"type II/IV secretion|secretion system ATPase|secretion system protein E\b|"
                              r"\bGspE\b|\bPilB\b|\bTadA\b|\bVirB11\b|pilus .*ATPase|ATPase .*pilus|"
                              r"ATPase.*\bT(?:2SS|4P|4SS)\b|\bT(?:2SS|4P|4SS)\b.*ATPase|"
                              r"type II secretion system protein"),
    ("T4P_pilin_ambiguous", r"\bpilin\b"),
]
_ANNOT_COMPILED = [(c, re.compile(rx, re.I)) for c, rx in ANNOT_RULES]

COMPATIBLE = {
    "T4F_ATPase_ambiguous": {"flaI", "T4P_ATPase"},
    "T4F_platform_ambiguous": {"flaJ", "T4P_platform"},
    "archaellin_or_pilin_ambiguous": {ARCHAELLIN_CAT},
    "che_unspecified": set(CHE_CATS),
    "T4P_pilin_ambiguous": {ARCHAELLIN_CAT, "T4P_pilin"},
}
COMPATIBLE["archaellin_or_pilin_ambiguous"] = {ARCHAELLIN_CAT, "T4P_pilin"}
COMPATIBLE["fla_unspecified_ambiguous"] = set(OPERON_CATS) | {ARCHAELLIN_CAT}


def annotate(product: str, gene: str) -> tuple[str, str]:
    """Return (annotation_category, matched_text) from product + gene name."""
    text = f"{gene} | {product}" if gene else product
    if re.fullmatch(r"\s*(hypothetical protein|uncharacterized protein)?\s*", product or "", re.I) and not gene:
        return "", ""
    for cat, rx in _ANNOT_COMPILED:
        m = rx.search(text)
        if m:
            return cat, m.group(0)
    return "", ""


def combine_calls(hom: str, ann: str, raw_hom: str = "") -> tuple[str, str, bool]:
    """(final_category, call_basis, conflict). Homology preferred; annotation supplementary.

    ``raw_hom`` = category of the best hit passing the E-value but not the coverage
    rule. A specific annotation is rejected when such a hit points to another
    category (e.g. a 1,200-aa 'FlaI' whose best hit is a pilus ATPase).
    """
    if hom and ann:
        agree = hom == ann or hom in COMPATIBLE.get(ann, set())
        return hom, ("homology+annotation" if agree else "homology(annotation_conflict)"), not agree
    if hom:
        return hom, "homology", False
    if ann and not ann.endswith("_ambiguous"):
        if raw_hom and raw_hom != ann and raw_hom not in COMPATIBLE.get(ann, set()):
            return "", f"annotation_rejected(low_cov_best_hit={raw_hom})", True
        if raw_hom == ann:
            return ann, "annotation+low_cov_homology", False
        return ann, "annotation", False
    if ann:
        return ann, "annotation_ambiguous", False
    return "", "", False


# --------------------------------------------------------------------------- #
# Geometry
# --------------------------------------------------------------------------- #
def edge_distance(a_s: int, a_e: int, b_s: int, b_e: int) -> int:
    """Edge-to-edge nucleotide distance; 0 if overlapping or adjacent."""
    if b_s > a_e:
        return b_s - a_e - 1
    if a_s > b_e:
        return a_s - b_e - 1
    return 0


def relative_position(q_s: int, q_e: int, q_strand: str, n_s: int, n_e: int) -> str:
    if n_s <= q_e and n_e >= q_s:
        return "overlapping"
    right = n_s > q_e
    if q_strand == "-":
        return "upstream" if right else "downstream"
    return "downstream" if right else "upstream"
