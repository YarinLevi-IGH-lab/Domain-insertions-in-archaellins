"""NCBI helpers shared by several steps (cached via common.eutils).

``resolve_ipg`` maps protein accessions to one representative genomic CDS
location using Identical Protein Groups (IPG). Steps 05 (genomic context) and
06 (ecology) both call it, so they analyse the same genome for a given protein
and share the HTTP cache.

Choice rule (documented in Methods): among the IPG rows of the protein's group,
prefer (1) rows whose Protein column equals the queried accession, then
(2) rows with an assembly accession, (3) RefSeq-source rows, and (4) GCF_ over GCA_
assemblies. Ties are broken by lexical order of the nucleotide accession, so the
result is deterministic.
"""
from __future__ import annotations

import csv
import io

from .common import cached_id_batches, eutils

IPG_COLUMNS = ["Id", "Source", "Nucleotide Accession", "Start", "Stop", "Strand",
               "Protein", "Protein Name", "Organism", "Strain", "Assembly"]


def _strip_version(acc: str) -> str:
    return acc.split(".")[0]


def fetch_ipg_rows(accessions: list[str], batch: int = 100) -> dict[str, list[dict]]:
    """Return {queried_acc: [ipg rows of its identical-protein group]}."""
    out: dict[str, list[dict]] = {}
    for chunk in cached_id_batches("efetch.fcgi", accessions, batch, db="ipg", rettype="ipg", retmode="text"):
        text = eutils("efetch.fcgi", ext="tsv", post=True, db="ipg",
                      id=",".join(chunk), rettype="ipg", retmode="text")
        rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
        by_group: dict[str, list[dict]] = {}
        for r in rows:
            by_group.setdefault(r["Id"], []).append(r)
        prot_to_group: dict[str, str] = {}
        for gid, grows in by_group.items():
            for r in grows:
                prot_to_group.setdefault(_strip_version(r["Protein"]), gid)
        for acc in chunk:
            gid = prot_to_group.get(_strip_version(acc))
            out[acc] = by_group.get(gid, []) if gid else []
    return {a: out[a] for a in accessions}


def choose_ipg_row(acc: str, rows: list[dict]) -> dict | None:
    cds_rows = [r for r in rows if r.get("Nucleotide Accession") and r.get("Start")]
    if not cds_rows:
        return None

    def key(r):
        return (
            _strip_version(r["Protein"]) != _strip_version(acc),
            not r.get("Assembly"),
            r.get("Source") != "RefSeq",
            not r.get("Assembly", "").startswith("GCF_"),
            r["Nucleotide Accession"],
        )

    return sorted(cds_rows, key=key)[0]


def resolve_ipg(accessions: list[str]) -> dict[str, dict]:
    """{acc: {nuc_acc,start,stop,strand,assembly,organism,strain,ipg_id,ipg_n_cds,ipg_source}}"""
    rows = fetch_ipg_rows(accessions)
    res = {}
    for acc, grows in rows.items():
        best = choose_ipg_row(acc, grows)
        if best is None:
            res[acc] = {"ipg_status": "no_cds_location"}
            continue
        res[acc] = {
            "ipg_status": "ok",
            "ipg_id": best["Id"],
            "ipg_n_cds": sum(1 for r in grows if r.get("Nucleotide Accession")),
            "ipg_source": best["Source"],
            "ipg_protein": best["Protein"],
            "nuc_acc": best["Nucleotide Accession"],
            "start": int(best["Start"]),
            "stop": int(best["Stop"]),
            "strand": best["Strand"],
            "assembly": best.get("Assembly", ""),
            "organism": best.get("Organism", ""),
            "strain": best.get("Strain", ""),
        }
    return res


# --------------------------------------------------------------------------- #
# Protein sequences and taxonomy (steps 01, 03, 04)
# --------------------------------------------------------------------------- #
def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Tolerant FASTA parser -> [(header_without_'>', sequence)].

    Lines before the first '>' (e.g. E-utilities error messages) are ignored.
    Sequences are upper-cased; whitespace and terminal '*' are removed.
    """
    records: list[tuple[str, list[str]]] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            records.append((line[1:].strip(), []))
        elif records:
            records[-1][1].append(line)
    return [(h, "".join(parts).upper().rstrip("*")) for h, parts in records]


def _normalise_fasta_id(seq_id: str) -> str:
    """NCBI FASTA ids for PDB and Swiss-Prot come as 'pdb|9EQ7|A' and 'sp|P27802.1|NAME';
    BLAST reports them as '9EQ7_A' and 'P27802'. Return the BLAST-style accession."""
    parts = seq_id.split("|")
    if len(parts) >= 3 and parts[0] == "pdb":
        return f"{parts[1]}_{parts[2]}"
    if len(parts) >= 2 and parts[0] in ("sp", "tr", "ref", "gb", "emb", "dbj", "pir", "prf"):
        # PIR/PRF ids have an empty accession field: 'pir||S12345', 'prf||0407261A'
        return next((p for p in parts[1:] if p), seq_id)
    return seq_id


def _batches(endpoint: str, ids: list[str], batch: int, replay_cache: bool, **params) -> list[list[str]]:
    """POST batches: plain fixed-size batches, or (replay_cache=True, 2026-11-16) lib.common.cached_id_batches, which
    re-sends the logged earlier batches that contain already-retrieved ids, so they are read from the cache (raw records
    of the first retrieval) instead of being downloaded again under a new batch key."""
    if replay_cache:
        return cached_id_batches(endpoint, ids, batch, **params)
    return [ids[i:i + batch] for i in range(0, len(ids), batch)]


def fetch_protein_fasta(accessions: list[str], batch: int = 200, replay_cache: bool = False) -> dict[str, dict]:
    """Fetch NCBI protein records as FASTA via efetch (POST batches).

    Returns {requested_acc: {"acc": returned versioned accession, "title": defline
    text after the accession, "seq": sequence}}. Accessions are matched with and
    without version suffix, so unversioned input (e.g. 'QSW99196') resolves to the
    current version. Accessions NCBI does not return (suppressed/invalid) are
    simply absent from the result; efetch silently drops them.
    """
    wanted = list(dict.fromkeys(a for a in accessions if a))
    out: dict[str, dict] = {}
    for chunk in _batches("efetch.fcgi", wanted, batch, replay_cache, db="protein", rettype="fasta", retmode="text"):
        text = eutils("efetch.fcgi", ext="fasta", post=True, db="protein",
                      id=",".join(chunk), rettype="fasta", retmode="text")
        by_acc: dict[str, dict] = {}
        for header, seq in parse_fasta(text):
            acc, _, title = header.partition(" ")
            acc = _normalise_fasta_id(acc)
            rec = {"acc": acc, "title": title, "seq": seq}
            by_acc[acc] = rec
            by_acc.setdefault(_strip_version(acc), rec)
        for acc in chunk:
            rec = by_acc.get(acc) or by_acc.get(_strip_version(acc))
            if rec:
                out[acc] = rec
    return {a: out[a] for a in wanted if a in out}


def fetch_taxonomy(taxids: list[str], batch: int = 200, replay_cache: bool = False) -> dict[str, dict]:
    """efetch db=taxonomy (XML) -> {taxid: {"name", "rank", "lineage", "ranks": {rank: name}}}.

    ``ranks`` holds every ranked node of LineageEx plus the taxon itself. NCBI
    renamed the top archaeal/bacterial rank from 'superkingdom' to 'domain'
    (2025); both keys are kept exactly as NCBI returns them. Merged taxids are
    reported under the queried id (AkaTaxIds).
    """
    import xml.etree.ElementTree as ET

    wanted = list(dict.fromkeys(str(t) for t in taxids if str(t).strip() not in ("", "0", "nan")))
    out: dict[str, dict] = {}
    for chunk in _batches("efetch.fcgi", wanted, batch, replay_cache, db="taxonomy", retmode="xml"):
        text = eutils("efetch.fcgi", ext="xml", post=True, db="taxonomy",
                      id=",".join(chunk), retmode="xml")
        root = ET.fromstring(text)
        for tx in root.findall("Taxon"):
            tid = tx.findtext("TaxId")
            ranks = {}
            for node in tx.findall("LineageEx/Taxon"):
                rank = node.findtext("Rank")
                if rank and rank not in ("no rank", "clade"):
                    ranks[rank] = node.findtext("ScientificName")
            own_rank = tx.findtext("Rank")
            if own_rank and own_rank not in ("no rank", "clade"):
                ranks[own_rank] = tx.findtext("ScientificName")
            rec = {"name": tx.findtext("ScientificName"), "rank": own_rank,
                   "lineage": tx.findtext("Lineage") or "", "ranks": ranks}
            out[tid] = rec
            for aka in tx.findall("AkaTaxIds/TaxId"):
                out.setdefault(aka.text, rec)
    return {t: out[t] for t in wanted if t in out} if replay_cache else out


def fetch_protein_taxids(accessions: list[str], batch: int = 200, replay_cache: bool = False) -> dict[str, dict]:
    """{acc: {"taxid", "organism", "source"}} for NCBI protein accessions.

    First NCBI Protein esummary (JSON docsum TaxId/Organism). esummary rejects
    some valid accessions as 'Invalid uid' (seen for MAG proteins such as
    HDP73365, HII60882), so accessions it does not return are looked up in the
    GenPept record (efetch rettype=gp, XML; source feature /db_xref="taxon:N").
    """
    import json
    import xml.etree.ElementTree as ET

    wanted = list(dict.fromkeys(a for a in accessions if a))
    out: dict[str, dict] = {}
    for chunk in _batches("esummary.fcgi", wanted, batch, replay_cache, db="protein", retmode="json"):
        res = json.loads(eutils("esummary.fcgi", ext="json", post=True, db="protein",
                                id=",".join(chunk), retmode="json")).get("result", {})
        by_acc = {}
        for uid in res.get("uids", []):
            d = res[uid]
            rec = {"taxid": str(d.get("taxid", "")), "organism": d.get("organism", ""), "source": "esummary"}
            accver = d.get("accessionversion", "")
            by_acc[accver] = rec
            by_acc.setdefault(_strip_version(accver), rec)
            by_acc.setdefault(d.get("caption", ""), rec)
        for a in chunk:
            rec = by_acc.get(a) or by_acc.get(_strip_version(a))
            if rec and rec["taxid"] not in ("", "0"):
                out[a] = rec
    missing = [a for a in wanted if a not in out]
    for chunk in _batches("efetch.fcgi", missing, batch, replay_cache, db="protein", rettype="gp", retmode="xml"):
        root = ET.fromstring(eutils("efetch.fcgi", ext="xml", post=True, db="protein",
                                    id=",".join(chunk), rettype="gp", retmode="xml"))
        by_acc = {}
        for gb in root.findall("GBSeq"):
            accver = gb.findtext("GBSeq_accession-version") or ""
            taxid = ""
            for q in gb.iter("GBQualifier"):
                val = q.findtext("GBQualifier_value") or ""
                if q.findtext("GBQualifier_name") == "db_xref" and val.startswith("taxon:"):
                    taxid = val.split(":", 1)[1]
                    break
            rec = {"taxid": taxid, "organism": gb.findtext("GBSeq_organism") or "", "source": "genpept"}
            by_acc[accver] = rec
            by_acc.setdefault(_strip_version(accver), rec)
            by_acc.setdefault(gb.findtext("GBSeq_primary-accession") or "", rec)
        for a in chunk:
            rec = by_acc.get(a) or by_acc.get(_strip_version(a))
            if rec and rec["taxid"] and a not in out:
                out[a] = rec
    return {a: out[a] for a in wanted if a in out}
