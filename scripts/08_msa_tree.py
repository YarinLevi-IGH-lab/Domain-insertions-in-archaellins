"""Step 08: full-length multiple sequence alignment (MUSCLE 5) and approximate-ML tree (FastTree 2).

Usage (from project root), one run per tree (--tree choices = config funnel.trees; since USER 2026-11-24 one tree,
archaellin = all 6,943 archaellin-class sequences, no redundancy reduction; config expected_n_leaves is checked):
    env\\Scripts\\python.exe scripts\\08_msa_tree.py --tree archaellin
    env\\Scripts\\python.exe scripts\\08_msa_tree.py --tree archaellin --test-dir <dir> --subsample 400

Inputs (test runs: <test-dir>/interim)
    data/interim/tree_set_<tree>.tsv, data/interim/tree_set_<tree>.fasta (step 07; one row/sequence per leaf)
Outputs in results/tree/<tree>/ (test runs: <test-dir>/tree/<tree>/); <stem> = archaellins_full for the
archaellin tree, <tree>_full otherwise (e.g. duf_full):
    <stem>.fasta            leaf sequences, header '>leaf_id'
    <stem>.afa              MUSCLE alignment
    <stem>.trimmed.afa      alignment after removing gap-rich columns (input of FastTree)
    <stem>.nwk              FastTree tree, UNROOTED (primary result); internal node labels = FastTree
                            SH-like local supports (0-1)
    <stem>.midpoint.nwk     midpoint-rooted copy (Biopython), for display only
    leaf_map.tsv            leaf_id -> protein_acc, cluster, flags
    leaf_qc.tsv             terminal branch length, midpoint root-to-tip distance, occupancy of the trimmed
                            (core) alignment, flags long_branch / low_core_occupancy
    dedup_map.tsv           identical sequences collapsed before alignment (if any)
    <stem>.fasttree.log, .fasttree.stderr.txt, .muscle.stderr.txt

Methods
-------
Leaf IDs are protein accessions with every character outside [A-Za-z0-9_.-] replaced by '_'
(unique; mapping in leaf_map.tsv). Identical sequences are collapsed when tree.dedupe_identical
is true (normally none remain after step 07). Full-length sequences are aligned with MUSCLE 5.3:
'-align' (full PPP algorithm) when n <= tree.muscle_align_max_n, otherwise '-super5'; all CPU
threads. Columns with more than tree_trim.max_gap_fraction gaps are removed (optional). The tree
is inferred with FastTree 2.2.0 using tree.fasttree_args (-lg -gamma: LG matrix, 20-category CAT
approximation during the search, final branch lengths and likelihood under a discrete Gamma model
with 20 rate categories). Branch support = FastTree SH-like local support (1,000 resamples, default).
The FastTree tree is unrooted; a midpoint-rooted copy is written with Biopython for display.
"""
from __future__ import annotations

import argparse
import random
import re
import sys
import time
from pathlib import Path
from statistics import median

import pandas as pd
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import get_logger, load_config, run_tool, tool_version, write_step_manifest  # noqa: E402
from lib.tree_helpers import (StepPaths, read_fasta, read_tsv, rel, seq_digest, tree_base, truthy,  # noqa: E402
                              unique_leaf_ids, write_fasta)

STEP = "08_msa_tree"
log = get_logger(STEP)
cfg = load_config()
TCFG = cfg["tree"]
TRIM = cfg.get("tree_trim", {"enabled": False})
TREES = list(cfg["funnel"]["trees"])
QC_LONG_BRANCH_IQR = 3.0     # terminal branch > Q3 + 3 x IQR of all terminal branches -> 'long_branch'
QC_MIN_CORE_OCCUPANCY = 0.5  # < 50% of the trimmed (core) columns occupied by residues -> 'low_core_occupancy'


def subsample(ts: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    """TEST: keep reference-structure and taxonomy-conflict leaves, fill up to n with a seeded random sample."""
    flag = pd.Series(False, index=ts.index)
    for c in ("is_reference", "taxonomy_conflict"):
        if c in ts.columns:
            flag |= ts[c].map(truthy)
    keep = ts[flag]
    rest = ts.drop(keep.index)
    idx = sorted(random.Random(seed).sample(list(rest.index), max(0, min(n - len(keep), len(rest)))))
    return pd.concat([keep, rest.loc[idx]]).sort_index()


def trim_alignment(aln: dict[str, str], max_gap: float) -> tuple[dict[str, str], dict]:
    names = list(aln)
    L = len(aln[names[0]])
    n = len(names)
    gaps = [0] * L
    for s in aln.values():
        if len(s) != L:
            raise RuntimeError("alignment rows differ in length")
        for i, ch in enumerate(s):
            if ch == "-":
                gaps[i] += 1
    keep = [i for i in range(L) if gaps[i] / n <= max_gap]
    out = {k: "".join(s[i] for i in keep) for k, s in aln.items()}
    empty = [k for k, s in out.items() if not s.replace("-", "")]
    return out, {"columns_before": L, "columns_after": len(keep), "columns_removed": L - len(keep),
                 "max_gap_fraction": max_gap, "rows_all_gap_after_trim": empty}


def parse_fasttree(stderr: str, logfile: Path) -> dict:
    text = stderr + "\n" + (logfile.read_text(encoding="utf-8", errors="replace") if logfile.exists() else "")
    res = {}
    m = re.findall(r"Gamma\(20\) LogLk = (-?[\d.]+) alpha = ([\d.]+) rescaling lengths by ([\d.]+)", text)
    if m:
        res.update({"gamma20_loglk": float(m[-1][0]), "gamma_alpha": float(m[-1][1]),
                    "gamma_length_rescale": float(m[-1][2])})
    for key, rx in (("model_line", r"^(.*(?:Jones-Taylor-Thorton|Le-Gascuel|LG|WAG).*)$"),
                    ("cat_line", r"^(.*CAT.*categories.*)$"),
                    ("support_line", r"^(.*(?:SH-like|resampled|support).*)$"),
                    ("total_time", r"Total time:\s*([\d.]+) seconds")):
        mm = re.search(rx, text, re.M)
        if mm:
            res[key] = mm.group(1).strip()
    ll = re.findall(r"ML-NNI round \d+: LogLk = (-?[\d.]+)", text)
    if ll:
        res["last_ml_nni_loglk_cat"] = float(ll[-1])
    return res


def support_summary(tree) -> dict:
    sup = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
    if not sup:
        return {"n_internal_with_support": 0}
    return {"n_internal_with_support": len(sup), "median": round(median(sup), 3),
            "fraction_ge_0.9": round(sum(s >= 0.9 for s in sup) / len(sup), 3),
            "fraction_ge_0.7": round(sum(s >= 0.7 for s in sup) / len(sup), 3),
            "type": "FastTree SH-like local support (0-1), 1,000 resamples"}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tree", required=True, choices=TREES, help="which tree set (config funnel.trees)")
    ap.add_argument("--test-dir", default=None, help="TEST: read/write below this folder")
    ap.add_argument("--subsample", type=int, default=0, help="TEST: random subset of N leaves (references and taxonomy conflicts kept)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=int(cfg.get("tree_threads", 8)))
    ap.add_argument("--muscle-mode", choices=["auto", "align", "super5"], default="auto",
                    help="auto = -align if n <= tree.muscle_align_max_n else -super5 (default); others force a mode")
    args = ap.parse_args()
    paths = StepPaths.make(args.test_dir)
    paths.mkdirs()
    if args.subsample and not paths.test:
        sys.exit("--subsample is for test runs; give --test-dir")
    t_start = time.time()
    BASE = tree_base(args.tree)
    step = f"{STEP}_{args.tree}"
    ts_path, fa_path = paths.interim / f"tree_set_{args.tree}.tsv", paths.interim / f"tree_set_{args.tree}.fasta"
    ts = read_tsv(ts_path)
    seqs = read_fasta(fa_path)
    missing = [a for a in ts["protein_acc"] if a not in seqs]
    if missing:
        sys.exit(f"{len(missing)} tree_set accessions have no sequence in {rel(fa_path)}: {missing[:5]}")
    n_tree_set = len(ts)
    if args.subsample:
        ts = subsample(ts, args.subsample, args.seed)
        log.info("TEST subsample: %d of %d leaves (seed %d; reference and taxonomy-conflict leaves kept)", len(ts), n_tree_set, args.seed)

    # Leaf IDs and identical-sequence collapse.
    ts = ts.reset_index(drop=True)
    ts["leaf_id"] = unique_leaf_ids(ts["protein_acc"].tolist())
    dedup_rows = []
    if TCFG.get("dedupe_identical", True):
        first: dict[str, str] = {}
        drop = []
        for i, (leaf, acc) in enumerate(zip(ts["leaf_id"], ts["protein_acc"])):
            d = seq_digest(seqs[acc])
            if d in first:
                dedup_rows.append({"kept_leaf_id": first[d], "dropped_leaf_id": leaf, "dropped_protein_acc": acc})
                drop.append(i)
            else:
                first[d] = leaf
        ts = ts.drop(index=drop).reset_index(drop=True)
    dedup = pd.DataFrame(dedup_rows, columns=["kept_leaf_id", "dropped_leaf_id", "dropped_protein_acc"])
    ident = dedup.groupby("kept_leaf_id")["dropped_protein_acc"].apply(";".join).to_dict()
    n = len(ts)
    if n < 3:
        sys.exit("fewer than 3 leaves")
    exp = cfg["funnel"]["trees"][args.tree].get("expected_n_leaves")
    if exp is not None and not args.subsample and n != int(exp):  # USER 2026-11-24 "the tree should have 6943 leaves"
        sys.exit(f"{n} leaves after the identical-sequence collapse; config funnel.trees.{args.tree}.expected_n_leaves "
                 f"= {exp}")

    T = paths.tree / args.tree
    T.mkdir(parents=True, exist_ok=True)
    leaf_cols = ["leaf_id", "protein_acc", "cluster_id", "cluster_n_members", "organism", "length_aa", "is_reference",
                 "ref_labels", "force_included", "id_source"]
    leaf_map = ts[[c for c in leaf_cols if c in ts.columns]].copy()
    leaf_map["identical_sequences_collapsed"] = leaf_map["leaf_id"].map(ident).fillna("")
    leaf_map.to_csv(T / "leaf_map.tsv", sep="\t", index=False)
    dedup.to_csv(T / "dedup_map.tsv", sep="\t", index=False)
    fasta = T / f"{BASE}.fasta"
    write_fasta(fasta, [(lf, seqs[a]) for lf, a in zip(ts["leaf_id"], ts["protein_acc"])])
    lengths = [len(seqs[a]) for a in ts["protein_acc"]]
    log.info("%d leaves (%d identical collapsed); length %d-%d aa (median %d)", n, len(dedup), min(lengths),
             max(lengths), median(lengths))

    # MUSCLE.
    afa = T / f"{BASE}.afa"
    if args.muscle_mode == "auto":
        mode = "-align" if n <= int(TCFG["muscle_align_max_n"]) else "-super5"
    else:
        mode = f"-{args.muscle_mode}"
        log.warning("MUSCLE mode forced to %s (--muscle-mode)", mode)
    t0 = time.time()
    proc = run_tool("muscle", [mode, fasta.name, "-output", afa.name, "-threads", args.threads],
                    step=step, cwd=T, logger=log)
    muscle_s = round(time.time() - t0, 1)
    (T / f"{BASE}.muscle.stderr.txt").write_text(proc.stderr, encoding="utf-8")
    aln = read_fasta(afa)
    if set(aln) != set(ts["leaf_id"]):
        sys.exit("MUSCLE output does not contain exactly the input leaves")
    log.info("MUSCLE %s: %d sequences, %d columns, %.0fs", mode, len(aln), len(next(iter(aln.values()))), muscle_s)

    # Trimming.
    tree_input = afa
    trim_info = {"enabled": bool(TRIM.get("enabled", False))}
    trimmed = T / f"{BASE}.trimmed.afa"
    if TRIM.get("enabled", False):
        taln, ti = trim_alignment(aln, float(TRIM["max_gap_fraction"]))
        trim_info.update(ti)
        write_fasta(trimmed, [(k, taln[k]) for k in aln])
        tree_input = trimmed
        log.info("trimming: %d -> %d columns (removed columns with > %.0f%% gaps)", ti["columns_before"],
                 ti["columns_after"], 100 * ti["max_gap_fraction"])
        if ti["rows_all_gap_after_trim"]:
            log.warning("rows with no residues after trimming: %s", ti["rows_all_gap_after_trim"][:10])
    else:
        trimmed.unlink(missing_ok=True)

    # FastTree.
    nwk = T / f"{BASE}.nwk"
    ft_log = T / f"{BASE}.fasttree.log"
    ft_args = [str(a) for a in TCFG["fasttree_args"]]
    t0 = time.time()
    proc = run_tool("fasttree", [*ft_args, "-log", ft_log.name, "-out", nwk.name, tree_input.name],
                    step=step, cwd=T, logger=log)
    fasttree_s = round(time.time() - t0, 1)
    (T / f"{BASE}.fasttree.stderr.txt").write_text(proc.stderr, encoding="utf-8")
    ft = parse_fasttree(proc.stderr, ft_log)
    tree = Phylo.read(nwk, "newick")
    leaves = {c.name for c in tree.get_terminals()}
    if leaves != set(ts["leaf_id"]):
        sys.exit(f"tree leaves differ from leaf_map: {len(leaves ^ set(ts['leaf_id']))} differences")
    if exp is not None and not args.subsample and len(leaves) != int(exp):
        sys.exit(f"the tree has {len(leaves)} leaves, expected_n_leaves = {exp}")
    sup = support_summary(tree)
    log.info("FastTree %s: %.0fs; %s; supports %s", " ".join(ft_args), fasttree_s,
             {k: ft[k] for k in ("gamma20_loglk", "gamma_alpha") if k in ft}, sup)

    # Midpoint-rooted copy (display only).
    mid = T / f"{BASE}.midpoint.nwk"
    tree_mid = Phylo.read(nwk, "newick")
    tree_mid.root_at_midpoint()
    Phylo.write(tree_mid, mid, "newick", format_branch_length="%1.8f", format_confidence="%1.3f")
    mid_leaves = {c.name for c in Phylo.read(mid, "newick").get_terminals()}
    if mid_leaves != leaves:
        sys.exit("midpoint tree lost leaves")

    # Leaf QC: long terminal branches and poorly aligned sequences (core occupancy).
    core = taln if TRIM.get("enabled", False) else aln
    term = {c.name: (c.branch_length or 0.0) for c in tree.get_terminals()}
    tl = pd.Series(term)
    q1, q3 = tl.quantile(0.25), tl.quantile(0.75)
    cut = q3 + QC_LONG_BRANCH_IQR * (q3 - q1)
    root_tip = {c.name: tree_mid.distance(c) for c in tree_mid.get_terminals()}
    qc = leaf_map[["leaf_id", "protein_acc"] + [c for c in ("ref_labels", "force_included")
                                                if c in leaf_map.columns]].copy()
    qc["length_aa"] = [len(seqs[a]) for a in qc["protein_acc"]]
    qc["terminal_branch_length"] = qc["leaf_id"].map(term).round(5)
    qc["midpoint_root_to_tip"] = qc["leaf_id"].map(root_tip).round(5)
    qc["core_occupancy"] = [round(1 - core[lf].count("-") / max(1, len(core[lf])), 3) for lf in qc["leaf_id"]]
    qc["qc_flags"] = [";".join(f for f, on in (("long_branch", b > cut),
                                                ("low_core_occupancy", o < QC_MIN_CORE_OCCUPANCY)) if on)
                      for b, o in zip(qc["terminal_branch_length"], qc["core_occupancy"])]
    qc.sort_values(["qc_flags", "terminal_branch_length"], ascending=[False, False]).to_csv(
        T / "leaf_qc.tsv", sep="	", index=False)
    flagged = qc[qc["qc_flags"] != ""]
    leaf_qc = {"long_branch_cutoff": round(float(cut), 4), "terminal_branch_median": round(float(tl.median()), 4),
               "n_long_branch": int(qc["qc_flags"].str.contains("long_branch").sum()),
               "n_low_core_occupancy": int(qc["qc_flags"].str.contains("low_core_occupancy").sum()),
               "flagged_top": flagged.sort_values("terminal_branch_length", ascending=False).head(25)[
                   ["leaf_id", "length_aa", "terminal_branch_length", "core_occupancy", "qc_flags"]].to_dict("records")}
    log.info("leaf QC: %d long terminal branches (> %.3f), %d with core occupancy < %.0f%%",
             leaf_qc["n_long_branch"], cut, leaf_qc["n_low_core_occupancy"], 100 * QC_MIN_CORE_OCCUPANCY)

    stats = {
        "tree": args.tree, "leaf_qc": leaf_qc,
        "n_tree_set": n_tree_set, "subsample": args.subsample or None, "n_leaves": n,
        "expected_n_leaves": cfg["funnel"]["trees"][args.tree].get("expected_n_leaves"),
        "n_identical_collapsed": len(dedup), "length_min_median_max": [min(lengths), median(lengths), max(lengths)],
        "muscle_mode": mode, "muscle_threads": args.threads, "muscle_seconds": muscle_s,
        "alignment_columns": len(next(iter(aln.values()))), "trimming": trim_info,
        "fasttree_seconds": fasttree_s, "fasttree": ft, "supports": sup,
        "total_seconds": round(time.time() - t_start, 1),
        "primary_tree": f"{rel(nwk)} (UNROOTED as inferred by FastTree)",
        "midpoint_tree": f"{rel(mid)} (midpoint-rooted copy for display; Biopython root_at_midpoint)",
    }
    write_step_manifest(
        step if not paths.test else f"{step}_test",
        params={"muscle": tool_version("muscle"), "muscle_align_max_n": TCFG["muscle_align_max_n"],
                "muscle_mode_option": args.muscle_mode,
                "muscle_command": f"muscle {mode} {fasta.name} -output {afa.name} -threads {args.threads}",
                "trim": TRIM, "fasttree": tool_version("fasttree"), "fasttree_args": ft_args,
                "fasttree_command": f"FastTree {' '.join(ft_args)} -log {ft_log.name} -out {nwk.name} {tree_input.name}",
                "support": "FastTree SH-like local supports (default, 1,000 resamples)",
                "dedupe_identical": TCFG.get("dedupe_identical", True),
                "leaf_id_rule": "protein_acc with characters outside [A-Za-z0-9_.-] replaced by '_' (unique)",
                "tree": args.tree, "test_dir": args.test_dir, "seed": args.seed if args.subsample else None,
                "leaf_qc": f"long_branch: terminal branch > Q3 + {QC_LONG_BRANCH_IQR} x IQR; low_core_occupancy: "
                           f"< {QC_MIN_CORE_OCCUPANCY:.0%} of trimmed columns are residues"},
        inputs=[ts_path, fa_path],
        outputs=[fasta, afa] + ([trimmed] if TRIM.get("enabled") else []) +
                [nwk, mid, T / "leaf_map.tsv", T / "dedup_map.tsv", T / "leaf_qc.tsv", ft_log],
        stats=stats,
        notes=["The primary tree (.nwk) is unrooted; the midpoint-rooted copy is for display. After midpoint "
               "rooting, the support value of the branch that is split by the root applies to both new root "
               "branches (Biopython keeps node labels on clades), so read supports from the unrooted tree.",
               "Supports are SH-like local supports, not bootstrap proportions."],
    )
    log.info("done: %d leaves; MUSCLE %s %.0fs; FastTree %.0fs; total %.0fs", n, mode, muscle_s, fasttree_s,
             time.time() - t_start)


if __name__ == "__main__":
    main()
