"""Step 04: full-length sequences, taxonomy and cross-references for PSI-BLAST hits.

Inputs   data/interim/hits.tsv (step 03b), reference_structures.tsv/.fasta (step 01 --references-only),
         data/raw/psiblast_local/search_db.json (the searched database)
         (USER 2026-11-15: the lab list is not read; the former columns in_source_data / source_subset are gone)
Outputs  data/interim/hits_full.fasta   header '>protein_acc'
         data/interim/hits_meta.tsv     one row per protein_acc
         (with --hits/--outdir, e.g. for a test run, outputs go to --outdir)

Methods summary
---------------
* Full-length sequences are taken from the local BLAST database searched in step
  03b (blastdbcmd), i.e. exactly the sequences that were searched, including
  UniParc-only entries (UPI identifiers). Accessions missing there are fetched
  from NCBI Protein (efetch, FASTA, POST batches of 200) or, for UPIs, from UniParc.
* Taxid: 'staxid' of hits.tsv (03b: NCBI esummary for NCBI accessions; the active
  archaeal UniParc cross-reference for UPI entries). For hits tables without it,
  NCBI esummary (GenPept fallback) is queried, not a BLAST defline, because a
  non-redundant entry can merge identical sequences from several taxa.
* Taxonomy: NCBI Taxonomy efetch (XML). The ranks returned by NCBI are reported
  as they are. NCBI renamed 'superkingdom' to 'domain' in 2025; the column
  'superkingdom' holds whichever of the two is present, and 'kingdom' (e.g.
  Methanobacteriati) is reported when NCBI assigns one. 'lineage' is NCBI's full
  lineage string. is_archaea = lineage contains Archaea.
* len_ge_280: length >= hits.long_length_flag_aa (PI heuristic for extra domains).
* matches_reference: reference structures with an identical full-length sequence.
  near_reference: references with >= 95 % identity over the longer of the two
  full-length sequences (BLASTP, identities / max(query length, reference length)).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import INTERIM, RAW, ROOT, get_logger, load_config, run_tool, uniprot_get, write_step_manifest  # noqa: E402
from lib.ncbi_helpers import fetch_protein_fasta, fetch_protein_taxids, fetch_taxonomy, parse_fasta  # noqa: E402

STEP = "04_hit_sequences"
log = get_logger(STEP)
cfg = load_config()
NEAR_REF_IDENTITY = 0.95
RANK_COLS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus"]


def strip_version(acc: str) -> str:
    return str(acc).split(".")[0]


def sequences_from_blastdb(accs: list[str], db_arg: str, workdir: Path) -> dict[str, dict]:
    """Sequences of DB entries via blastdbcmd (entries absent from the DB are skipped)."""
    ids = workdir / "hits_ids.txt"
    ids.write_text("\n".join(accs) + "\n", encoding="utf-8")
    try:
        proc = run_tool("blastdbcmd", ["-db", db_arg, "-entry_batch", ids.resolve(), "-outfmt", "%a\t%s"], step=STEP)
    except RuntimeError as err:  # entries missing from the DB -> those are fetched from NCBI instead
        log.warning("blastdbcmd: %s", str(err)[:300])
        ids.unlink()
        return {}
    ids.unlink()
    out = {}
    for ln in proc.stdout.splitlines():
        acc, _, seq = ln.partition("\t")
        out[acc] = {"acc": acc, "seq": seq}
    by_unv = {strip_version(a): v for a, v in out.items()}
    return {a: out.get(a) or by_unv[strip_version(a)] for a in accs if a in out or strip_version(a) in by_unv}


def near_references(fasta: Path, refs_fa: Path, workdir: Path) -> dict[str, list[str]]:
    """BLASTP hits vs. reference precursors; {acc: ['label(identity)', ...]} at >= NEAR_REF_IDENTITY."""
    db = workdir / "refdb"
    # BLAST+ 2.17 on Windows rejects absolute -out paths on the project drive ("no write
    # permissions"), so makeblastdb runs inside workdir with a bare DB name.
    run_tool("makeblastdb", ["-in", refs_fa.resolve(), "-dbtype", "prot", "-out", "refdb"], step=STEP, cwd=workdir)
    out_tsv = workdir / "hits_vs_references.tsv"
    run_tool("blastp", ["-query", fasta, "-db", db, "-evalue", "1e-10", "-max_target_seqs", 50,
                        "-outfmt", "6 qseqid sseqid nident qlen slen", "-out", out_tsv], step=STEP)
    for ext in (".pdb", ".phr", ".pin", ".pjs", ".pot", ".psq", ".ptf", ".pto", ".pos", ".pog"):
        Path(str(db) + ext).unlink(missing_ok=True)
    res: dict[str, dict[str, float]] = {}
    if out_tsv.stat().st_size:
        df = pd.read_csv(out_tsv, sep="\t", header=None, names=["q", "s", "nident", "qlen", "slen"])
        # sum identities over HSPs is not used: best single HSP must span ~the full length anyway
        df["ident"] = df["nident"] / df[["qlen", "slen"]].max(axis=1)
        for r in df.itertuples():
            if r.ident >= NEAR_REF_IDENTITY:
                res.setdefault(str(r.q), {})[r.s] = max(r.ident, res.get(str(r.q), {}).get(r.s, 0))
    return {q: [f"{s}({v:.3f})" for s, v in sorted(d.items())] for q, d in res.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hits", type=Path, default=INTERIM / "hits.tsv")
    ap.add_argument("--outdir", type=Path, default=INTERIM)
    ap.add_argument("--efetch-only", action="store_true", help="take sequences from NCBI efetch only")
    args = ap.parse_args()
    hits_path = args.hits if args.hits.is_absolute() else ROOT / args.hits
    outdir = args.outdir if args.outdir.is_absolute() else ROOT / args.outdir
    production = outdir.resolve() == INTERIM.resolve()

    hits = pd.read_csv(hits_path, sep="\t", dtype=str, keep_default_na=False)
    accs = hits["protein_acc"].tolist()
    log.info("%d hit accessions from %s", len(accs), hits_path)

    # Sequences: preferably exactly the sequences that were searched (local BLAST DB of step 03b,
    # which also holds UniParc 'UPI' entries), otherwise NCBI efetch.
    seqs = {}
    search_db = RAW / "psiblast_local" / "search_db.json"
    if search_db.exists() and not args.efetch_only:
        seqs = sequences_from_blastdb(accs, json.loads(search_db.read_text(encoding="utf-8"))["db"], outdir)
    rest = [a for a in accs if a not in seqs and not a.startswith("UPI")]
    if rest:
        seqs.update(fetch_protein_fasta(rest, batch=200, replay_cache=True))
    for upi in [a for a in accs if a not in seqs and a.startswith("UPI")]:
        recs = parse_fasta(uniprot_get(f"uniparc/{upi}.fasta", ext="fasta"))
        if recs:
            seqs[upi] = {"acc": upi, "seq": recs[0][1]}
    seq_source = ("local BLAST DB of 03b (NCBI efetch for missing entries)"
                  if search_db.exists() and not args.efetch_only else "NCBI efetch")
    missing = [a for a in accs if a not in seqs]
    if missing:
        log.warning("%d accessions without sequence: %s", len(missing), missing[:20])
    fasta = outdir / "hits_full.fasta"
    with open(fasta, "w", encoding="utf-8", newline="\n") as fh:
        for a in accs:
            if a in seqs:
                fh.write(f">{a}\n{seqs[a]['seq']}\n")

    # Taxonomy: hits.tsv from 03b already carries the taxid (NCBI esummary / UniParc
    # cross-references); otherwise it is looked up here.
    blast_taxid = dict(zip(hits["protein_acc"], hits["staxid"]))
    if "id_source" in hits.columns:
        taxid_of = {a: t for a, t in blast_taxid.items() if t}
    else:
        taxid_of = {a: r["taxid"] for a, r in fetch_protein_taxids(accs, replay_cache=True).items()}
    tax = fetch_taxonomy(sorted(set(taxid_of.values())), replay_cache=True)

    # Cross-references to the reference structures (USER 2026-11-15: no lab-list columns)
    refs = pd.read_csv(INTERIM / "reference_structures.tsv", sep="\t", dtype=str, keep_default_na=False)
    ref_by_seq = {}
    for r in refs.itertuples():
        ref_by_seq.setdefault(r.sequence, []).append(r.ref_label)
    near = near_references(fasta, INTERIM / "reference_structures.fasta", outdir)

    flag = int(cfg["hits"]["long_length_flag_aa"])
    rows = []
    for a in accs:
        seq = seqs.get(a, {}).get("seq", "")
        tid = taxid_of.get(a, "")
        t = tax.get(tid, {"name": "", "lineage": "", "ranks": {}})
        ranks = t["ranks"]
        top = ranks.get("domain") or ranks.get("superkingdom") or ""
        rows.append({
            "protein_acc": a, "length": len(seq) or None, "taxid": tid, "organism": t["name"],
            "superkingdom": top, **{c: ranks.get(c, "") for c in RANK_COLS[1:]},
            "species": ranks.get("species", ""),
            "lineage": t["lineage"],
            "is_archaea": "Archaea" in t["lineage"].split("; ") or top == "Archaea",
            "len_ge_280": bool(seq) and len(seq) >= flag,
            "matches_reference": ";".join(ref_by_seq.get(seq, [])) if seq else "",
            "near_reference": ";".join(near.get(a, [])),
            "blast_staxid": blast_taxid.get(a, ""),
        })
    meta = pd.DataFrame(rows)
    meta_path = outdir / "hits_meta.tsv"
    meta.to_csv(meta_path, sep="\t", index=False)

    rank_name = "domain" if any("domain" in v["ranks"] for v in tax.values()) else "superkingdom"
    stats = {
        "n_hits": len(accs), "n_sequences": len(seqs), "missing_sequences": missing,
        "n_no_taxid": int((meta["taxid"] == "").sum()),
        "n_taxid_differs_from_blast": int((meta["taxid"] != meta["blast_staxid"]).sum()),
        "ncbi_top_rank_name": rank_name,
        "n_is_archaea": int(meta["is_archaea"].sum()),
        "n_len_ge_280": int(meta["len_ge_280"].sum()),
        "length_min_median_max": [int(meta["length"].min()), float(meta["length"].median()),
                                  int(meta["length"].max())] if len(meta) and meta["length"].notna().any() else [],
        "n_matches_reference": int((meta["matches_reference"] != "").sum()),
        "n_near_reference": int((meta["near_reference"] != "").sum()),
        "phylum_counts": meta["phylum"].replace("", "(none)").value_counts().to_dict(),
    }
    write_step_manifest(
        STEP if production else f"{STEP}_test",
        params={"efetch_batch": 200, "long_length_flag_aa": flag, "near_reference_identity": NEAR_REF_IDENTITY,
                "near_reference_method": "blastp (E <= 1e-10); identities / max(len hit, len reference)",
                "taxid_source": "hits.tsv staxid (03b) when present; else NCBI esummary/GenPept", "sequence_source": seq_source, "hits_input": str(hits_path)},
        inputs=[hits_path, search_db, INTERIM / "reference_structures.tsv", INTERIM / "reference_structures.fasta"],
        outputs=[fasta, meta_path, outdir / "hits_vs_references.tsv"],
        stats=stats, requests=True,
    )
    log.info("done: %d hits, %d sequences, %d Archaea, %d >= %d aa, %d near reference",
             len(accs), len(seqs), stats["n_is_archaea"], stats["n_len_ge_280"], flag, stats["n_near_reference"])


if __name__ == "__main__":
    main()
