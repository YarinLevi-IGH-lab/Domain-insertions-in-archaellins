"""Step 01: reference structures (production) and, in the LEGACY full mode, the lab's source tables.

Production (USER 2026-11-15, standalone rebase on the Alignment.aln seed; the lab list plays NO part):
    env\\Scripts\\python.exe scripts\\01_parse_inputs.py --references-only
  -> data/interim/reference_structures.tsv / .fasta, results/manifests/01_reference_structures.json.
  The 12 reference archaellins are defined by REFERENCES / THIS_STUDY below (PDB IDs of published structures and the
  UniProt accessions of the structures solved in this study) plus the RCSB search for Haloarcula marismortui ArlB
  filaments; input/Source_data.xlsx is not read.
LEGACY full mode (no option; not part of the production chain): also parses input/Source_data.xlsx and
  Source_data_niche.xlsx -> data/interim/source_members.tsv / .fasta, results/manifests/01_parse_inputs.json (subset
  map from config legacy_lab_list.subsets).

Methods summary
---------------
* Source_data.xlsx (Sheet1) is read with openpyxl so that formulas stay visible:
  column D cells of the form =HYPERLINK(url, "ACC") are reduced to their display
  text (the NCBI protein accession), and the formula in column F (e.g. "=75000")
  is kept verbatim as text. The 'Good' cell style of column D (fill FFC6EFCE)
  is the PI's mark for a motility-related genomic context.
* Sequences are retrieved, in order of preference, from (1) NCBI Protein by the
  accession in column D (efetch, FASTA), (2) UniProtKB by accession or entry
  name, (3) UniParc by UPI (or UniParc 'dbid' for UniProtKB entries that have
  become obsolete). If the NCBI sequence length differs from the length reported
  by the PI and the UniProt/UniParc identifier yields a sequence of exactly the
  reported length, that sequence is used instead (the PI's lengths were taken
  from UniProt); every such case is listed in the manifest.
* Reference archaellin structures: PDB entries are mapped to UniProtKB with the
  PDBe SIFTS API; the full-length precursor (with signal peptide) is taken from
  UniProtKB. RCSB is searched for deposited Haloarcula marismortui ArlB filaments.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, ROOT, get_logger, http_get, load_config,  # noqa: E402
                        uniprot_get, write_step_manifest)
from lib.ncbi_helpers import fetch_protein_fasta, parse_fasta  # noqa: E402

STEP = "01_parse_inputs"
log = get_logger(STEP)
cfg = load_config()

GREEN_FILL = "FFC6EFCE"  # Excel 'Good' style fill = PI's motility-context mark
NICHE_BLOCK1_LAST_ROW = 227  # Source_data_niche.xlsx block 1 = rows 1-227

# PI's illustrative examples (given by the PI; UniParc IDs as in Source_data.xlsx).
PI_EXAMPLE_ROLE = {
    "UPI0019EB21B3": "flaHIJ_example", "UPI0016ACDDE8": "flaHIJ_example",
    "UPI0019DABE95": "flaHIJ_example",
    "UPI00232AEE92": "archaellin_neighbour_example", "UPI00232C2D81": "archaellin_neighbour_example",
    "UPI0031B86AC2": "archaellin_neighbour_example",
    "UPI0035E9C8E7": "chemotaxis_example", "UPI0035EBBC36": "chemotaxis_example",
    "UPI0035E96726": "chemotaxis_example",
}

UNIPROT_ACC_RE = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
UNIPARC_RE = re.compile(r"^UPI[0-9A-F]{10}$")
HYPERLINK_RE = re.compile(r'^=HYPERLINK\(\s*"[^"]*"\s*,\s*"([^"]+)"\s*\)\s*$', re.I)

# Reference structures. 'pick' resolves PDB entries whose SIFTS mapping returns
# more than one UniProtKB entry. For 7OFQ (M. villosus ArlB1 + ArlB2 alternating
# filament; Gambelli et al. 2022 Nat Commun 13:690) ArlB2 is the subunit with the
# NNTT glycosylation motif (A0A8X6EH07); ArlB1 is therefore A0A8X6EH06.
REFERENCES = [
    # pdb, organism, short organism label, protein, status, pick
    ("5TFY", "Methanospirillum hungatei", "Msp.hungatei", "ArlB3", "published", None),
    ("9EQ7", "Halobacterium salinarum", "Hbt.salinarum", "ArlB1", "published", None),
    ("7OFQ", "Methanocaldococcus villosus", "Mcd.villosus", "ArlB1", "published", "A0A8X6EH06"),
    ("5Z1L", "Methanococcus maripaludis", "Mcc.maripaludis", "ArlB1", "published", None),
    ("5O4U", "Pyrococcus furiosus", "Pyr.furiosus", "ArlB", "published", None),
    ("8RH5", "Oxyplasma meridianum", "Oxy.meridianum", "ArlB", "published", None),
    ("8QX4", "Sulfolobus acidocaldarius", "Sul.acidocaldarius", "ArlB", "published", None),
    ("8CWM", "Saccharolobus islandicus", "Sac.islandicus", "ArlB", "published", None),
]
THIS_STUDY = [
    # uniprot_acc, organism, short label, protein
    ("Q9C4Q2", "Methanothermococcus thermolithotrophicus", "Mtc.thermolithotrophicus", "ArlB1"),
    ("Q9C4Q0", "Methanothermococcus thermolithotrophicus", "Mtc.thermolithotrophicus", "ArlB3"),
    ("Q5V881", "Haloarcula marismortui", "Har.marismortui", "ArlA2"),
]


# --------------------------------------------------------------------------- #
# Spreadsheet parsing
# --------------------------------------------------------------------------- #
def cell_text(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    return str(value).strip()


def classify_id(source_id: str) -> str:
    if not source_id:
        return "none"
    if UNIPARC_RE.match(source_id):
        return "uniparc"
    if UNIPROT_ACC_RE.match(source_id):
        return "uniprotkb_acc"
    if "_" in source_id:
        return "uniprotkb_name"
    raise ValueError(f"Unrecognised identifier: {source_id!r}")


def parse_ncbi_cell(value) -> str:
    text = cell_text(value)
    m = HYPERLINK_RE.match(text)
    return m.group(1).strip() if m else text


def read_source_data(path: Path) -> pd.DataFrame:
    ws = openpyxl.load_workbook(path)["Sheet1"]  # not data_only: keep formulas
    subset_map = {k.strip(): v for k, v in cfg["legacy_lab_list"]["subsets"]["map"].items()}
    rows = []
    for r in range(2, ws.max_row + 1):
        vals = [ws.cell(r, c).value for c in range(1, 7)]
        if all(v is None or cell_text(v) == "" for v in vals):
            continue
        source_id = cell_text(vals[0])
        group = cell_text(vals[1])
        if group and group not in subset_map:
            raise ValueError(f"row {r}: unmapped group {group!r}; add it to config subsets.map")
        d_cell = ws.cell(r, 4)
        green = (d_cell.fill is not None and d_cell.fill.fgColor is not None
                 and d_cell.fill.fgColor.rgb == GREEN_FILL)
        rows.append({
            "sd_row": r,
            "source_id": source_id,
            "id_type": classify_id(source_id),
            "subset_code": subset_map.get(group, ""),
            "subset_label": group,
            "ncbi_protein_acc": parse_ncbi_cell(vals[3]),
            "reported_length_aa": int(vals[2]) if vals[2] not in (None, "") else None,
            "operon_note": cell_text(vals[4]),
            "flaHIJ_distance_note": cell_text(vals[5]),  # raw text, formulas verbatim
            "motility_context_green": bool(green),
            "pi_example_role": PI_EXAMPLE_ROLE.get(source_id, ""),
        })
    return pd.DataFrame(rows)


def read_niche_block1(path: Path) -> dict[str, dict]:
    ws = openpyxl.load_workbook(path, data_only=True).worksheets[0]
    out: dict[str, dict] = {}
    for r in range(2, NICHE_BLOCK1_LAST_ROW + 1):
        sid = cell_text(ws.cell(r, 1).value)
        if not sid:
            continue
        if sid in out:
            log.warning("niche block 1: duplicate ID %s (row %s); keeping first", sid, r)
            continue
        out[sid] = {
            "lab_species": cell_text(ws.cell(r, 3).value),
            "lab_taxonomy": cell_text(ws.cell(r, 5).value),
            "lab_niche": cell_text(ws.cell(r, 6).value),
            "lab_metabolism": cell_text(ws.cell(r, 7).value),
        }
    return out


# --------------------------------------------------------------------------- #
# Sequence retrieval
# --------------------------------------------------------------------------- #
def first_fasta(text: str) -> tuple[str, str] | None:
    recs = parse_fasta(text)
    return recs[0] if recs else None


def fetch_uniprot_like(source_id: str, id_type: str) -> tuple[str, str] | None:
    """Return (seq_source, sequence) from UniProtKB/UniParc, or None."""
    if id_type == "uniparc":
        rec = first_fasta(uniprot_get("uniparc/search", ext="fasta", query=f"upi:{source_id}", format="fasta"))
        return (f"uniparc:{source_id}", rec[1]) if rec else None
    if id_type in ("uniprotkb_acc", "uniprotkb_name"):
        field = "accession" if id_type == "uniprotkb_acc" else "id"
        rec = first_fasta(uniprot_get("uniprotkb/search", ext="fasta", query=f"{field}:{source_id}", format="fasta"))
        if rec:
            acc = rec[0].split("|")[1] if "|" in rec[0] else source_id
            return f"uniprotkb:{acc}", rec[1]
        # Obsolete/demerged UniProtKB entries remain cross-referenced in UniParc.
        lookup = source_id if id_type == "uniprotkb_acc" else source_id.split("_")[0]
        if UNIPROT_ACC_RE.match(lookup):
            rec = first_fasta(uniprot_get("uniparc/search", ext="fasta", query=f"dbid:{lookup}", format="fasta"))
            if rec:
                return f"uniparc:{rec[0].split()[0]}(via obsolete {source_id})", rec[1]
    return None


def attach_sequences(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    ncbi = fetch_protein_fasta(df["ncbi_protein_acc"].tolist())
    seqs, sources, notes = [], [], {"length_mismatch": [], "replaced_by_uniprot": [], "missing": [],
                                    "ncbi_acc_not_returned": []}
    for row in df.itertuples():
        seq, src = "", ""
        if row.ncbi_protein_acc and row.ncbi_protein_acc in ncbi:
            rec = ncbi[row.ncbi_protein_acc]
            seq, src = rec["seq"], f"ncbi_protein:{rec['acc']}"
        elif row.ncbi_protein_acc:
            notes["ncbi_acc_not_returned"].append(f"sd{row.sd_row}:{row.ncbi_protein_acc}")
        reported = row.reported_length_aa
        if seq and reported and len(seq) != reported and row.id_type != "none":
            alt = fetch_uniprot_like(row.source_id, row.id_type)
            if alt and len(alt[1]) == reported:
                notes["replaced_by_uniprot"].append(
                    f"sd{row.sd_row}: {src} len {len(seq)} != reported {reported}; used {alt[0]}")
                src, seq = alt
        if not seq and row.id_type != "none":
            alt = fetch_uniprot_like(row.source_id, row.id_type)
            if alt:
                src, seq = alt
        if not seq:
            notes["missing"].append(f"sd{row.sd_row}:{row.source_id or row.ncbi_protein_acc}")
        elif reported and len(seq) != reported:
            notes["length_mismatch"].append(f"sd{row.sd_row}:{row.source_id}: {src} len {len(seq)} vs reported {reported}")
        seqs.append(seq)
        sources.append(src)
    df = df.assign(sequence=seqs, seq_source=sources, seq_len=[len(s) for s in seqs])
    for k, v in notes.items():
        for item in v:
            log.warning("%s: %s", k, item)
    return df, notes


# --------------------------------------------------------------------------- #
# Reference structures
# --------------------------------------------------------------------------- #
def sifts_uniprot(pdb: str) -> list[str]:
    data = json.loads(http_get("pdbe_sifts", f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb.lower()}", ext="json"))
    return sorted(next(iter(data.values()))["UniProt"].keys())


def rcsb_entry(pdb: str) -> dict:
    return json.loads(http_get("rcsb_data", f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", ext="json"))


def rcsb_entity_uniprots(pdb: str) -> list[str]:
    accs = []
    for ent in rcsb_entry(pdb)["rcsb_entry_container_identifiers"]["polymer_entity_ids"]:
        p = json.loads(http_get("rcsb_data", f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{ent}", ext="json"))
        accs += p.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids") or []
    return accs


def uniprot_entry(acc: str) -> dict:
    tsv = uniprot_get("uniprotkb/search", ext="tsv", query=f"accession:{acc}", format="tsv",
                      fields="accession,id,gene_names,organism_name,length,sequence")
    lines = tsv.strip().splitlines()
    if len(lines) < 2:
        raise RuntimeError(f"UniProtKB entry {acc} not found")
    head, vals = lines[0].split("\t"), lines[1].split("\t")
    return dict(zip(head, vals))


def find_hma_structures() -> dict[str, str]:
    """RCSB full-text search for Haloarcula marismortui archaellum entries -> {pdb: title}."""
    q = {"query": {"type": "terminal", "service": "full_text",
                   "parameters": {"value": "Haloarcula marismortui archaellum"}},
         "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 100}}}
    res = json.loads(http_get("rcsb_search", "https://search.rcsb.org/rcsbsearch/v2/query",
                              ext="json", json=json.dumps(q)))
    found = {}
    for pdb in sorted(h["identifier"] for h in res.get("result_set", [])):
        found[pdb] = rcsb_entry(pdb)["struct"]["title"]
        log.info("RCSB H. marismortui archaellum entry %s: %s", pdb, found[pdb])
    return found


def build_references(notes: list[str]) -> pd.DataFrame:
    refs = list(REFERENCES)
    this_study_accs = {t[0] for t in THIS_STUDY}
    for pdb, title in find_hma_structures().items():
        if "ArlB" in title:
            refs.append((pdb, "Haloarcula marismortui", "Har.marismortui", "ArlB", "published", None))
            notes.append(f"RCSB search found H. marismortui ArlB filament {pdb} ('{title}'); added as published reference.")
        else:
            overlap = this_study_accs & set(rcsb_entity_uniprots(pdb))
            if overlap:
                notes.append(f"RCSB entry {pdb} ('{title}') contains {sorted(overlap)}, which the lab lists as "
                             "this_study; status left as this_study, check before publication.")
    rows = []
    for pdb, organism, short, protein, status, pick in refs:
        try:
            accs, method = sifts_uniprot(pdb), "PDBe SIFTS"
        except RuntimeError as err:
            log.warning("SIFTS failed for %s (%s); using RCSB entity annotation", pdb, err)
            accs, method = sorted(set(rcsb_entity_uniprots(pdb))), "RCSB polymer_entity uniprot_ids"
        if pick:
            if pick not in accs:
                raise RuntimeError(f"{pdb}: expected {pick} among {accs}")
            method += f" ({len(accs)} UniProt entries: {';'.join(accs)}; {pick} chosen, see script REFERENCES)"
            acc = pick
        elif len(accs) == 1:
            acc = accs[0]
        else:
            raise RuntimeError(f"{pdb}: ambiguous UniProt mapping {accs}; set 'pick'")
        rows.append((pdb, acc, organism, short, protein, status, method))
    for acc, organism, short, protein in THIS_STUDY:
        rows.append(("", acc, organism, short, protein, "this_study", "UniProtKB accession supplied by the lab"))

    out = []
    for pdb, acc, organism, short, protein, status, method in rows:
        ent = uniprot_entry(acc)
        if organism.split()[0] not in ent["Organism"]:
            raise RuntimeError(f"{acc}: organism {ent['Organism']!r} does not match {organism!r}")
        out.append({
            "ref_label": f"{pdb or acc}_{short}_{protein}",
            "pdb_ids": pdb, "uniprot_acc": acc, "uniprot_name": ent["Entry Name"],
            "gene_names": ent["Gene Names"], "organism": ent["Organism"], "protein": protein,
            "status": status, "mapping_method": method,
            "seq_len": len(ent["Sequence"]), "sequence": ent["Sequence"],
        })
    return pd.DataFrame(out)


# --------------------------------------------------------------------------- #
def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for h, s in records:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")


def references_only():
    """Production: the reference structures only (no lab list)."""
    ref_notes: list[str] = []
    refs = build_references(ref_notes)
    refs_tsv = INTERIM / "reference_structures.tsv"
    refs_fa = INTERIM / "reference_structures.fasta"
    refs.to_csv(refs_tsv, sep="\t", index=False)
    write_fasta(refs_fa, [(r.ref_label, r.sequence) for r in refs.itertuples()])
    for r in refs.itertuples():
        log.info("reference %s -> %s (%d aa, %s)", r.ref_label, r.uniprot_acc, r.seq_len, r.mapping_method)
    write_step_manifest(
        "01_reference_structures",
        params={"mode": "--references-only (USER 2026-11-15: the lab list input/Source_data.xlsx is not read)",
                "references_published": [list(x[:5]) + [x[5] or ""] for x in REFERENCES],
                "references_this_study": [list(x) for x in THIS_STUDY],
                "rcsb_search": "full text 'Haloarcula marismortui archaellum' (ArlB filament entries are added)",
                "mapping": "PDB -> UniProtKB by PDBe SIFTS (RCSB entity annotation as fallback); full-length precursor "
                           "from UniProtKB"},
        inputs=[], outputs=[refs_tsv, refs_fa],
        stats={"n_references": len(refs), "references": refs.drop(columns=["sequence"]).to_dict("records")},
        notes=ref_notes, requests=True)
    log.info("done: %d references", len(refs))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--references-only", action="store_true",
                    help="production: write only the reference structures (the lab list is not read)")
    if ap.parse_args().references_only:
        references_only()
        return
    log.warning("LEGACY full mode: parses the lab list (input/Source_data.xlsx); not part of the production chain")
    src_xlsx = ROOT / cfg["inputs"]["source_data"]
    niche_xlsx = ROOT / cfg["inputs"]["source_data_niche"]

    df = read_source_data(src_xlsx)
    log.info("Source_data.xlsx: %d data rows", len(df))
    niche = read_niche_block1(niche_xlsx)
    for col in ("lab_species", "lab_taxonomy", "lab_niche", "lab_metabolism"):
        df[col] = [niche.get(s, {}).get(col, "") for s in df["source_id"]]
    df, seq_notes = attach_sequences(df)

    cols = ["sd_row", "source_id", "id_type", "subset_code", "subset_label", "ncbi_protein_acc",
            "reported_length_aa", "operon_note", "flaHIJ_distance_note", "motility_context_green",
            "pi_example_role", "sequence", "seq_source", "seq_len",
            "lab_species", "lab_taxonomy", "lab_niche", "lab_metabolism"]
    members_tsv = INTERIM / "source_members.tsv"
    members_fa = INTERIM / "source_members.fasta"
    df[cols].to_csv(members_tsv, sep="\t", index=False)
    # Header: sd<row>|<subset>|<source_id>; rows without a UniProt/UniParc ID use the NCBI accession.
    write_fasta(members_fa, [(f"sd{r.sd_row}|{r.subset_code}|{r.source_id or r.ncbi_protein_acc}", r.sequence)
                             for r in df.itertuples() if r.sequence])

    ref_notes: list[str] = []
    refs = build_references(ref_notes)
    refs_tsv = INTERIM / "reference_structures.tsv"
    refs_fa = INTERIM / "reference_structures.fasta"
    refs.to_csv(refs_tsv, sep="\t", index=False)
    write_fasta(refs_fa, [(r.ref_label, r.sequence) for r in refs.itertuples()])
    for r in refs.itertuples():
        log.info("reference %s -> %s (%d aa, %s)", r.ref_label, r.uniprot_acc, r.seq_len, r.mapping_method)

    stats = {
        "n_rows": len(df),
        "n_rows_by_subset": df["subset_code"].value_counts().to_dict(),
        "n_by_id_type": df["id_type"].value_counts().to_dict(),
        "n_with_ncbi_acc": int((df["ncbi_protein_acc"] != "").sum()),
        "n_with_sequence": int((df["seq_len"] > 0).sum()),
        "n_by_seq_source_db": df["seq_source"].str.split(":").str[0].value_counts().to_dict(),
        "n_motility_context_green": int(df["motility_context_green"].sum()),
        "n_pi_examples": df.loc[df["pi_example_role"] != "", "pi_example_role"].value_counts().to_dict(),
        "n_with_lab_annotation": int((df["lab_species"] != "").sum()),
        "seq_qc": seq_notes,
        "n_references": len(refs),
        "references": refs.drop(columns=["sequence"]).to_dict("records"),
    }
    write_step_manifest(
        STEP,
        params={"subsets_map": cfg["legacy_lab_list"]["subsets"]["map"], "green_fill": GREEN_FILL,
                "niche_block1_rows": f"2-{NICHE_BLOCK1_LAST_ROW}", "pi_example_role": PI_EXAMPLE_ROLE,
                "sequence_source_priority": ["NCBI Protein (column D)", "UniProtKB", "UniParc"]},
        inputs=[src_xlsx, niche_xlsx],
        outputs=[members_tsv, members_fa, refs_tsv, refs_fa],
        stats=stats,
        notes=ref_notes,
    )
    log.info("done: %d members (%d with sequence), %d references", len(df), stats["n_with_sequence"], len(refs))


if __name__ == "__main__":
    main()
