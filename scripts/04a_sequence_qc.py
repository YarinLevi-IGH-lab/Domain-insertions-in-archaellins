"""Step 04a: sequence-quality table of the PSI-BLAST hits (X / non-standard letters, non-Met starts) for the funnel.

The sequence-quality filter on the PSI-BLAST output (USER 2026-11-15): "the X and no start MET should be an additional
data filter on the output of the PSI blast"; rule "Strict: intact N-terminus". This step computes, for EVERY hit of the
current hits table, the metrics the rule needs and the call under the rule of config.yaml (funnel stage with `qc_file`,
key `qc_rules`). Step 07 applies the stage (re-evaluating the rule from the metrics, guarded: it refuses a table that
does not belong to the current hits table, sequences or rules), and lib.common.all_trees_excluded leaves the excluded
hits out of the annotation side (04b, 05, 09, 17). Metric and rule definitions: scripts/lib/sequence_qc.py.

Production order: 03b (search tables) -> 04 (hits_full.fasta) -> 04a (this step) -> 04b -> 05 -> 06 -> 07 -> 11 -> 07.

Usage (from project root):
    env\\Scripts\\python.exe scripts\\04a_sequence_qc.py
    env\\Scripts\\python.exe scripts\\04a_sequence_qc.py --hits <hits.tsv> --fasta <hits_full.fasta> \\
        --long <psiblast_hits_long.tsv> --out-dir <folder> --tag <name>      # another hit set (e.g. a new search)

Inputs (read only)
    data/interim/hits.tsv (03b), data/interim/hits_full.fasta (04), results/psiblast/psiblast_hits_long.tsv (03b; the
    best included HSP locates the signal-peptide + helix region), data/interim/reference_structures.tsv (01; hits
    identical to a published reference structure are exempt), config/config.yaml (funnel stage with qc_file:
    qc_rules; block sequence_qc: estimation settings); the N-terminal region length = the seed's master length
    (lib.common.nterm_region_length, data/interim/seeds/<seed>.seed_info.json; 67 aa)
Outputs
    data/interim/hits_sequence_qc.tsv (one row per hit; with --out-dir: <out-dir>/hits_sequence_qc.tsv)
    results/manifests/04a_sequence_qc[__<tag>].json (sha256 of the hits table, sequences, long table and output; the
        rules), logs/04a_sequence_qc[__<tag>]_<time>.log; work files in <out-dir>/sequence_qc_work[_<tag>]/ (deleted)

Columns of the table: protein_acc, length, best_ref_class, id_source, reference_structure, first_residue, starts_with_met, complete
(starts with M and only standard letters), n_nonstandard, nonstandard_letters, n_x, max_x_run, x_fraction,
nonstandard_positions, nterm_region_end, nterm_region_basis, nonstandard_in_nterm_region, search HSP (hsp_*),
missing_nterm_estimate, missing_nterm_status, missing_nterm_basis, nterm_* (best relative, offsets, ranges, aligned
start, residue there, nearest Met), in_relative_pool, qc_call, qc_rules_failed, qc_edge_group, qc_note.
"""
from __future__ import annotations

import argparse
import shutil
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import lib.sequence_qc as sq  # noqa: E402
from lib.common import (CONFIG_PATH, INTERIM, RESULTS, ROOT, all_trees_excluded, get_logger, load_config,  # noqa: E402
                        sha256_file, tool_version, write_step_manifest)

STEP = sq.QC_STEP
OUT_NAME = "hits_sequence_qc.tsv"


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def rel(p: Path) -> str:
    p = Path(p).resolve()
    return str(p.relative_to(ROOT)).replace("\\", "/") if ROOT in p.parents else str(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hits", type=Path, default=INTERIM / "hits.tsv")
    ap.add_argument("--fasta", type=Path, default=INTERIM / "hits_full.fasta")
    ap.add_argument("--long", type=Path, default=RESULTS / "psiblast" / "psiblast_hits_long.tsv")
    ap.add_argument("--references", type=Path, default=INTERIM / "reference_structures.tsv",
                    help="published reference structures (step 01); identical hits are exempt if qc_rules says so")
    ap.add_argument("--out-dir", type=Path, default=INTERIM)
    ap.add_argument("--tag", default="", help="suffix of the manifest, log and work folder (non-production hit sets)")
    ap.add_argument("--threads", type=int, default=None, help="blastp threads (default: config tree_threads)")
    args = ap.parse_args()
    step = STEP + (f"__{args.tag}" if args.tag else "")
    log = get_logger(step)
    t0 = time.time()
    cfg = load_config()
    stages = sq.qc_stages(cfg, enabled_only=False)
    if len(stages) != 1:
        sys.exit(f"config funnel.stages must have exactly one stage with qc_file (found {len(stages)})")
    st = stages[0]
    rules = sq.rules_of(st)
    par = sq.estimation_params(cfg)
    nterm = sq.nterm_len(cfg)
    qlen = sq.query_len(cfg)          # 2026-11-16: the search query = the seed's master (67 aa)
    threads = args.threads or int(cfg.get("tree_threads", 8))
    hits_path, fasta_path, long_path, ref_path = (p if p.is_absolute() else ROOT / p
                                                  for p in (args.hits, args.fasta, args.long, args.references))
    out_dir = args.out_dir if args.out_dir.is_absolute() else ROOT / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / OUT_NAME
    production = out_path.resolve() == sq.table_path(st).resolve()
    if production and hits_path.resolve() != (INTERIM / "hits.tsv").resolve():
        sys.exit("--hits differs from data/interim/hits.tsv: write the table elsewhere (--out-dir) for another hit set")
    work = out_dir / ("sequence_qc_work" + (f"_{args.tag}" if args.tag else ""))
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    sha = {"hits": sha256_file(hits_path), "fasta": sha256_file(fasta_path), "long": sha256_file(long_path),
           "references": sha256_file(ref_path)}

    # ---------------- hits and sequences ----------------
    hits = pd.read_csv(hits_path, sep="\t", dtype=str, keep_default_na=False)
    if hits["protein_acc"].duplicated().any():
        sys.exit("hits table has duplicated protein_acc")
    for c in ("best_ref_class", "id_source"):
        if c not in hits:
            hits[c] = ""
    seqs = read_fasta(fasta_path)
    no_seq = sorted(set(hits["protein_acc"]) - set(seqs))
    if no_seq:
        sys.exit(f"{len(no_seq)} hits have no sequence in {rel(fasta_path)} (e.g. {no_seq[:5]}): run step 04 first")
    hits["seq"] = hits["protein_acc"].map(seqs)
    hits["length"] = hits["seq"].str.len()
    refs = pd.read_csv(ref_path, sep="	", dtype=str, keep_default_na=False)
    ref_of: dict[str, list[str]] = {}
    for lab, s_ in zip(refs["ref_label"], refs["sequence"]):
        if s_:
            ref_of.setdefault(s_, []).append(lab)
    hits["reference_structure"] = hits["seq"].map(lambda s_: ";".join(ref_of.get(s_, [])))
    log.info("hits: %d from %s; sequences from %s", len(hits), rel(hits_path), rel(fasta_path))

    # ---------------- signal-peptide + helix region from the search's best included HSP ----------------
    hsp = sq.best_search_hsps(long_path, set(hits["protein_acc"]))
    hsp_by = hsp.set_index("protein_acc").to_dict("index")
    n_no_hsp = int((~hits["protein_acc"].isin(hsp_by)).sum())
    cov = {a: round((h["hsp_qend"] - h["hsp_qstart"] + 1) / qlen, 3) for a, h in hsp_by.items()}
    hc = pd.to_numeric(hits.get("helix_coverage", pd.Series("", index=hits.index)), errors="coerce")
    cov_check = [(a, c, cov.get(a)) for a, c in zip(hits["protein_acc"], hc) if pd.notna(c) and a in cov
                 and abs(c - cov[a]) > 0.0015]
    log.info("search HSPs: %d hits; %d without an included HSP; helix_coverage of hits table reproduced for %d/%d",
             len(hsp_by), n_no_hsp, len(hsp_by) - len(cov_check), len(hsp_by))
    if cov_check:
        log.warning("%d hits: best-HSP coverage differs from hits.tsv helix_coverage (ties of the best HSP?) e.g. %s",
                    len(cov_check), cov_check[:5])

    rows = []
    for r in hits.itertuples():
        h = hsp_by.get(r.protein_acc)
        r_end, basis = sq.region_end(r.length, h, nterm, qlen)
        d = {"protein_acc": r.protein_acc, "length": r.length, "best_ref_class": r.best_ref_class,
             "id_source": r.id_source, "reference_structure": r.reference_structure, "first_residue": r.seq[0], "starts_with_met": r.seq[0] == "M",
             "complete": sq.is_complete(r.seq), **sq.letter_metrics(r.seq, r_end),
             "nterm_region_end": r_end, "nterm_region_basis": basis}
        if h:
            d.update({"hsp_search": f"{h['hsp_subset']}:{h['hsp_iteration']}", "hsp_evalue": h["hsp_evalue"],
                      "hsp_query_range": f"{h['hsp_qstart']}-{h['hsp_qend']}",
                      "hsp_subject_range": f"{h['hsp_sstart']}-{h['hsp_send']}", "hsp_sstart": h["hsp_sstart"],
                      "nterm_region_start_estimate": h["hsp_sstart"] - (h["hsp_qstart"] - 1)})
        rows.append(d)
    q = pd.DataFrame(rows)
    q = q.merge(hits[["protein_acc", "seq"]], on="protein_acc")

    # ---------------- missing N-terminus of the non-Met hits ----------------
    earlier = {s["name"] for s in sq.qc_stages(cfg, enabled_only=False)}
    not_rel = all_trees_excluded(hits, cfg, ignore_stages=earlier)   # lab-supplement hits (not the QC stage itself)
    q["in_relative_pool"] = ((q["first_residue"] == "M") & (q["n_nonstandard"] == 0)
                             & (pd.to_numeric(q["hsp_sstart"], errors="coerce") <= int(par["relative_max_hsp_start"]))
                             & ~q["protein_acc"].isin(not_rel))
    nonmet = q[q["first_residue"] != "M"]
    pool = q[q["in_relative_pool"]]
    log.info("non-Met hits: %d; relatives (M start, no non-standard letter, search HSP within the first %d aa, not "
             "removed by an earlier annotation-excluded stage [%d hits]): %d", len(nonmet),
             par["relative_max_hsp_start"], len(not_rel), len(pool))
    est = sq.nterm_estimates(nonmet, pool, work, par, threads, step, log)
    q = q.merge(est, on="protein_acc", how="left")
    q["nterm_residue_at_aligned_start"] = ""
    q["nterm_nearest_met_to_aligned_start"] = ""
    for i in q.index[q["nterm_aligned_start_pos"].notna()]:
        p, s = int(q.at[i, "nterm_aligned_start_pos"]), q.at[i, "seq"]
        q.at[i, "nterm_residue_at_aligned_start"] = s[p - 1] if 1 <= p <= len(s) else ""
        mets = [k + 1 for k, c in enumerate(s) if c == "M"]
        if mets:
            m = min(mets, key=lambda k: (abs(k - p), k))
            q.at[i, "nterm_nearest_met_to_aligned_start"] = f"{m} ({m - p:+d})"
    off = q["nterm_offset_best"]
    q["missing_nterm_estimate"] = [("0" if fr == "M" else "" if pd.isna(o) else str(max(0, int(o))))
                                   for fr, o in zip(q["first_residue"], off)]
    q["missing_nterm_status"] = [("not estimated: starts with Met" if fr == "M" else
                                  "no estimate: no M-starting relative of the same class" if pd.isna(o) else
                                  "upstream extension (negative offset)" if o < 0 else "estimated (best relative)")
                                 for fr, o in zip(q["first_residue"], off)]
    q["missing_nterm_basis"] = [
        "" if fr == "M" or pd.isna(o) else
        (f"blastp of residues 1-{par['query_aa']} vs {rr} ({pi:.1f}% identity, E {ev:.1e}): query {qr} ~ relative "
         f"{sr}; offset {int(o):+d} (top-{int(nt)} median {md:+g}, range {int(mn):+d} to {int(mx):+d})")
        for fr, o, rr, pi, ev, qr, sr, nt, md, mn, mx in zip(
            q["first_residue"], off, q["nterm_relative"], q["nterm_relative_pident"], q["nterm_relative_evalue"],
            q["nterm_query_range"], q["nterm_relative_range"], q["nterm_n_top_hits"], q["nterm_offset_top_median"],
            q["nterm_offset_top_min"], q["nterm_offset_top_max"])]

    # ---------------- the rule (config) ----------------
    ev = pd.DataFrame([sq.evaluate(r, rules) for r in q.to_dict("records")], index=q.index)
    q = pd.concat([q, ev], axis=1)
    counts = sq.rule_counts(q, rules)
    log.info("rule: %s", sq.rule_text(rules))
    log.info("calls: %d pass, %d exclude; by rule (overlapping) %s", counts["n_pass"], counts["n_exclude"],
             counts["by_rule_overlapping"])
    for g, v in counts["edge_groups"].items():
        log.info("  N-terminus group %-58s %6d (excluded %d)", g, v["n"], v["n_exclude"])

    cols = ["protein_acc", "length", "best_ref_class", "id_source", "reference_structure", "first_residue", "starts_with_met", "complete",
            "n_nonstandard", "nonstandard_letters", "n_x", "max_x_run", "x_fraction", "nonstandard_positions",
            "nterm_region_end", "nterm_region_basis", "nonstandard_in_nterm_region", "hsp_search", "hsp_evalue",
            "hsp_query_range", "hsp_subject_range", "hsp_sstart", "nterm_region_start_estimate",
            "missing_nterm_estimate", "missing_nterm_status", "missing_nterm_basis",
            "nterm_offset_best", "nterm_offset_top_median", "nterm_offset_top_min", "nterm_offset_top_max",
            "nterm_n_top_hits", "nterm_relative", "nterm_relative_len", "nterm_relative_pident", "nterm_relative_evalue",
            "nterm_query_range", "nterm_relative_range", "nterm_relative_start", "nterm_aligned_start_pos",
            "nterm_residue_at_aligned_start", "nterm_nearest_met_to_aligned_start", "in_relative_pool",
            "qc_call", "qc_rules_failed", "qc_edge_group", "qc_note"]
    out = q[cols].copy()
    for c in ("nterm_offset_best", "nterm_offset_top_min", "nterm_offset_top_max", "nterm_n_top_hits",
              "nterm_relative_len", "nterm_relative_start", "nterm_aligned_start_pos", "hsp_sstart",
              "nterm_region_start_estimate"):
        out[c] = out[c].map(lambda x: "" if pd.isna(x) or x == "" else str(int(x)))
    out = out.sort_values("protein_acc")
    out.to_csv(out_path, sep="\t", index=False)
    shutil.rmtree(work, ignore_errors=True)

    # ---------------- manifest ----------------
    exc = q[q["qc_call"] == sq.CALL_EXCLUDE]
    stats = {"n_hits": len(q), **counts, "n_without_search_hsp": n_no_hsp,
             "helix_coverage_mismatches": cov_check[:50], "n_helix_coverage_mismatches": len(cov_check),
             "n_non_met": len(nonmet), "n_relative_pool": len(pool), "n_non_met_with_estimate": len(est),
             "not_relatives_earlier_stages": sorted(not_rel),
             "first_residue_non_met": dict(Counter(nonmet["first_residue"])),
             "nonstandard_letters_all_hits": dict(Counter(c for s in q["seq"] for c in s if c not in sq.STANDARD)),
             "n_complete": int(q["complete"].sum()),
             "excluded_by_class": dict(Counter(exc["best_ref_class"])), "excluded_accessions": sorted(exc["protein_acc"]),
             "runtime_s": round(time.time() - t0, 1)}
    params = {"stage": st["name"], "qc_rules": rules, "rule": sq.rule_text(rules), "estimation": par,
              "nterm_region_length_aa": nterm, "threads": threads, "blastp": f"BLAST+ {tool_version('blastp')}",
              "hits": rel(hits_path), "hits_sha256": sha["hits"], "fasta": rel(fasta_path), "fasta_sha256": sha["fasta"],
              "long": rel(long_path), "long_sha256": sha["long"], "references": rel(ref_path),
              "references_sha256": sha["references"], "tag": args.tag, "production": production,
              "user_decision": "USER 2026-11-15: 'Strict: intact N-terminus'; 'the X and no start MET should be an "
                               "additional data filter on the output of the PSI blast'"}
    inputs = [hits_path, fasta_path, long_path, ref_path, CONFIG_PATH]
    outside = [p for p in inputs + [out_path] if ROOT not in Path(p).resolve().parents]
    if outside:
        sys.exit(f"inputs/outputs must be inside the project folder (manifest checksums): {outside}")
    write_step_manifest(step, params=params, inputs=inputs, outputs=[out_path], stats=stats,
                        notes=["One row per hit of the hits table (all hits). The call uses the qc_rules of the funnel "
                               f"stage {st['name']} (config); step 07 and lib.common.all_trees_excluded re-evaluate it "
                               "from the metrics and refuse the table if the hits table, sequences or rules changed.",
                               "Work files (BLAST databases, blastp output) were deleted."])
    log.info("wrote %s (%d rows) in %.0f s", rel(out_path), len(out), time.time() - t0)


if __name__ == "__main__":
    main()
