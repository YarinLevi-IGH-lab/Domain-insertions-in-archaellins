"""Step 17: hits that carry the base helix twice or more (candidate fused tandem archaellins), and the multi-copy list.

Production step (USER 2026-11-15, standalone rebase on the Alignment.aln seed): it runs after steps 05/06 and
09 --tandem-only and before step 07. Its list of hits with >= 2 counted helix copies
(data/interim/fused_tandem_archaellins/multi_copy_hits.tsv) is read by step 07's funnel stage exclude_multi_copy_helix
(the rule that replaced the curated list of the old run; the stage checks this step's manifest: same hits.tsv). The
review tables (candidates, copies, review page) are for the reader. Question (user, 2026-11-15): are some long
"archaellins" misannotated gene fusions, i.e. two or more tandem archaellins read as one protein? Such a protein carries
the base helix (class III signal peptide + conserved N-terminal alpha1 helix, the PSI-BLAST query region) twice, with a
head domain between the copies.

Scan set: the PSI-BLAST hits of data/interim/hits.tsv minus the hits that are left out of the annotation side
(lib.common.all_trees_excluded: the sequence-quality filter), sequences from hits_full.fasta. Steps 07 and 11 run after
this step, so no funnel, tree or motility-list output is read (tree membership is not reported here).

Detector A (profile): psiblast -in_pssm with the final PSSM of the single search (the PSSM saved after the last
  iteration of step 03b, data/raw/psiblast_local/<seed>/<seed>.pssm.<N>, highest N; seed = config psiblast.seed.name)
  against a BLAST database of the scan set; all HSPs per subject (no -max_hsps), -max_target_seqs above the set size,
  -comp_based_stats 1 (as the search), -dbsize = residues of the searched database (data/raw/psiblast_local/
  search_db.json), so the E-values are on the scale of the search (inclusion was E <= 1e-4). HSPs up to A_REPORT_EVALUE
  are kept. The query coverage of a profile HSP is relative to the PSSM's master (67 aa for the PI seed).
Detector B (self-repeat): each hit's own first NTERM aa (query; NTERM = the seed's master length, 67, from
  lib.common.nterm_region_length) against its own downstream sequence (NTERM+1..end, subject),
  in one blastp batch against a database of all tails; only pairs with query == subject are kept. A hit whose first
  profile copy (A, E <= A_COUNT_EVALUE) starts after residue 20 (N-terminal extension) gets a second pair anchored at
  that copy (NTERM aa from the copy start against the sequence after it). The E-value is relative to the database of all
  tails, i.e. it is about the expected number of chance self-matches of that score over the whole scan.
Merging: HSP intervals (protein coordinates) of either detector that overlap by >= 50% of the shorter interval are
  merged (single linkage) into helix-copy segments, each with its best E-value per detector. HSPs passing the
  counting thresholds make the copies; sub-threshold HSPs that do not overlap a copy make "sub-threshold segments"
  (reported, never counted). The first copy is the most N-terminal one; it need not start at residue 1.
Copy anchor: the residue aligned to the first mature position (+1) of the profile master; -1 = the first master position
  (2..25) with G + A >= 80% (weighted observed percentages of the final PSSM) after a position with R + K + D + E >= 50%
  (class III signal-peptide processing site). From the best A HSP (extrapolated without gaps if the HSP starts after
  +1), else through the B alignment from copy 1's anchor, else the segment start (anchor_method says which).

Per copy: segment, anchor, detectors, best E-values (A at search scale; B vs the tails database), coverage of the
query (the PSSM master for A, the NTERM window for B), the 12 residues upstream of the anchor | first 12 of the copy,
-1 residue, cleavage-site-like flag,
nearest Met within 20 residues upstream (start codon of a second gene), max Kyte-Doolittle mean of a 15-aa window
within the first 25 residues from the anchor, spacing to the previous copy (anchor to anchor), unit range and length,
percent identity to copy 1 (NTERM-aa windows -12..+(NTERM-13) around the anchors, i.e. -12..+54 for 67: the 12
residues before the mature start (UPSTREAM, the signal-peptide length of the solved structures) and the rest of a window
as long as the query region; until 2026-11-16 -12..+52 for 65; global alignment, BLOSUM62, gap -10/-0.5, free
end gaps; identities / shorter length, the step-02 convention).
Split and match (candidates only): the protein is cut into units at each internal copy (unit k = segment start of copy
  k to the residue before copy k+1; unit 1 starts at residue 1), and every unit is searched against the scan set with
  MMseqs2 easy-search (identity >= 90%, partner coverage >= 80% (--cov-mode 1); same identity cut-off and sensitivity as
  the step-07 redundancy reduction). A partner qualifies when it is another protein, >= MIN_SPACING aa long, from the
  same species or genus (hits_meta.tsv; same family with no genus assigned to one of the two also counts, for RefSeq
  multispecies records and family-level MAGs). Partner pairs of the two units at a junction are tested for being tandem
  neighbours in their own genome (data/interim/tandem_archaellins.tsv, <= 2 genes apart; accessions mapped to hits via
  data/interim/blastdb_archaea/identical_groups.tsv.gz).

Thresholds: the constants below (A_/B_ COUNT and REPORT E-values, STRONG_EVALUE, FULL_COVERAGE, HIGH_IDENTITY, SPLIT_*);
the spacing threshold is computed (5th percentile of the length of single-copy archaellin-class hits). Tiers: TIERS and
the tier rules in main() / definitions(); all are written to the manifest.

Positive control: every archaellin-archaellin tandem pair of tandem_archaellins.tsv whose two accessions are hit
annotation accessions is joined into a synthetic fusion (a) with both signal peptides and (b) with the second protein
from its mature start; both detectors are run on them exactly as on the scan set (same thresholds, same E-value
scales). Negative controls: the reference structures (data/interim/reference_structures.tsv; hits with the identical
sequence) and the PI's Alignment.aln entries (hits containing the ungapped segment exactly).

Inputs (read only): data/interim/hits.tsv, hits_meta.tsv, hits_full.fasta, annotation_input.tsv, tandem_archaellins.tsv
  (09 --tandem-only), reference_structures.tsv, blastdb_archaea/identical_groups.tsv.gz; data/raw/psiblast_local/<seed>/
  <seed>.pssm.<N> and .pssm.txt.<N>, search_db.json; results/annotation/genomic_context.tsv, ecology.tsv;
  results/psiblast/psiblast_hits_long.tsv (E-value check); input/Alignment.aln; config/config.yaml.
Outputs: data/interim/fused_tandem_archaellins/multi_copy_hits.tsv (funnel stage exclude_multi_copy_helix),
  results/tables/fused_tandem_candidates.csv (one row per candidate protein) and fused_tandem_copies.csv (one row per
  helix copy or sub-threshold segment of a candidate): result tables, one CSV each (UTF-8 with BOM, lib.common.write_csv;
  USER 2026-11-24: no .tsv / .xlsx copies); column definitions are in docs/RESULT_TABLES.md, the terms and thresholds
  in the manifest; results/tables/fused_tandem_candidates.fasta / .html (review page),
  results/manifests/17_fused_tandem_archaellins.json, logs/17_fused_tandem_archaellins_<time>.log; work files
  (regenerated) in data/interim/fused_tandem_archaellins/.
"""
from __future__ import annotations

import argparse
import glob
import gzip
import json
import os
import shutil
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, RAW, RESULTS, ROOT, all_trees_excluded, annotation_exclusion_files,  # noqa: E402
                        get_logger, load_config, nterm_region_length, run_tool, tool_version, write_csv,
                        write_step_manifest)

STEP = "17_fused_tandem_archaellins"
log = get_logger(STEP)

HITS_TSV = INTERIM / "hits.tsv"
HITS_META = INTERIM / "hits_meta.tsv"
HITS_FASTA = INTERIM / "hits_full.fasta"
ANNOT_INPUT = INTERIM / "annotation_input.tsv"
TANDEM_TSV = INTERIM / "tandem_archaellins.tsv"
REF_TSV = INTERIM / "reference_structures.tsv"
DB_GROUPS = INTERIM / "blastdb_archaea" / "identical_groups.tsv.gz"
PSSM_DIR = RAW / "psiblast_local"
SEARCH_DB_JSON = PSSM_DIR / "search_db.json"
CONTEXT_TSV = RESULTS / "annotation" / "genomic_context.tsv"
ECOLOGY_TSV = RESULTS / "annotation" / "ecology.tsv"
OUT_DIR = RESULTS / "tables"
OUT_CAND = OUT_DIR / "fused_tandem_candidates.csv"
OUT_FASTA = OUT_DIR / "fused_tandem_candidates.fasta"
OUT_HTML = OUT_DIR / "fused_tandem_candidates.html"
OUT_COPIES = OUT_DIR / "fused_tandem_copies.csv"
WORK = INTERIM / "fused_tandem_archaellins"
BLASTDB = WORK / "blastdb"
MULTI_COPY = WORK / "multi_copy_hits.tsv"   # read by step 07 (funnel stage exclude_multi_copy_helix)

NTERM = nterm_region_length(load_config())   # detector B window, identity window: the seed's master length (67)
THREADS = 8
SEED = 17
# Detector thresholds (see the docstring and ANALYSIS_LOG section 17 for the reasoning)
A_REPORT_EVALUE = 1000.0    # profile HSPs kept (search-scale E); ~0.8 chance HSPs per profile in the whole scan set
A_COUNT_EVALUE = 1.0        # a profile HSP makes a helix copy (search scale; ~0.001 chance HSPs per profile in the scan)
B_REPORT_EVALUE = 10.0      # self HSPs kept
B_COUNT_EVALUE = 0.01       # a self HSP makes a helix copy (~0.01 chance self-matches expected over the whole scan)
STRONG_EVALUE = 1e-4        # strong copy: E <= the PSI-BLAST inclusion threshold (A) or the same value for B
FULL_COVERAGE = 0.5         # full copy: best HSP covers >= 50% of its query (profile master / NTERM-aa B window; = funnel helix_coverage)
MERGE_OVERLAP = 0.5         # HSP intervals overlapping by >= 50% of the shorter one are one copy
HIGH_IDENTITY = 0.5         # copy 1 / copy k identity counted as "high" (typical archaellin-to-archaellin level)
SPLIT_MIN_ID = 0.9          # split-and-match: identity (MMseqs2 fident) ...
SPLIT_MIN_COV = 0.8         # ... and coverage of the partner protein
KD_WINDOW, KD_SPAN = 15, 25
UPSTREAM = 12
IDENT_DOWN = NTERM - UPSTREAM - 1   # identity window: anchor-12 .. anchor+IDENT_DOWN, NTERM residues in all
MET_SEARCH = 20
LENGTH_BINS = [(0, 149, "< 150"), (150, 279, "150-279"), (280, 499, "280-499"), (500, 999, "500-999"),
               (1000, 10 ** 6, ">= 1000")]
TIERS = ["1 likely fusion", "2 possible fusion", "3 internal helix-like segment only",
         "4 sub-threshold internal segment only (not counted)"]
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8,
          P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
AA20 = "ARNDCQEGHILKMFPSTWYV"


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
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


def rel(p: Path, base: Path = BLASTDB) -> str:
    """BLAST+ 2.17 on Windows refuses absolute DB paths: tools run in the DB folder with relative paths."""
    return os.path.relpath(Path(p).resolve(), base.resolve())


def write_fasta(path: Path, items) -> None:
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        for k, s in items:
            fh.write(f">{k}\n{s}\n")


def short(s: str, n: int) -> str:
    return s if len(s) <= n else s[:n - 1] + "…"


def fmt_e(x) -> str:
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.2g}"


def kd_max(seq: str, start: int) -> float | None:
    """Max mean Kyte-Doolittle value of a KD_WINDOW-aa window inside the KD_SPAN residues from `start` (1-based)."""
    s = seq[start - 1: start - 1 + KD_SPAN]
    if len(s) < KD_WINDOW:
        return None
    v = [KD.get(c, 0.0) for c in s]
    return round(max(sum(v[i:i + KD_WINDOW]) / KD_WINDOW for i in range(len(v) - KD_WINDOW + 1)), 2)


_ALIGNER = Align.PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                 open_gap_score=-10, extend_gap_score=-0.5,
                                 open_end_gap_score=0, extend_end_gap_score=0)


def pct_identity(a: str, b: str) -> float | None:
    """Identical aligned positions / length of the shorter sequence (step 02 convention)."""
    if not a or not b:
        return None
    aln = _ALIGNER.align(a.replace("X", "A"), b.replace("X", "A"))[0]
    ident = sum(1 for (s1, e1), (s2, e2) in zip(*aln.aligned)
                for i, j in zip(range(s1, e1), range(s2, e2)) if a[i] == b[j])
    return ident / min(len(a), len(b))


def map_position(qseq: str, sseq: str, qstart: int, sstart: int, qend: int, send: int, target: int) -> tuple[int, str]:
    """Subject position aligned to query position `target` (1-based); extrapolated without gaps outside the HSP."""
    if target < qstart:
        return sstart - (qstart - target), "extrapolated"
    if target > qend:
        return send + (target - qend), "extrapolated"
    qp, sp = qstart - 1, sstart - 1
    for qc, sc in zip(qseq, sseq):
        if qc != "-":
            qp += 1
        if sc != "-":
            sp += 1
        if qc != "-" and qp == target:
            return (sp, "aligned") if sc != "-" else (sp + 1, "aligned (gap)")
    return sstart, "extrapolated"


# --------------------------------------------------------------------------- #
# 1. Profiles: final PSSM of each subset and the processing site of its master
# --------------------------------------------------------------------------- #
def final_pssm(subset: str) -> tuple[Path, Path, int]:
    files = glob.glob(str(PSSM_DIR / subset / f"{subset}.pssm.[0-9]*"))
    n = max(int(f.rsplit(".", 1)[1]) for f in files)
    return PSSM_DIR / subset / f"{subset}.pssm.{n}", PSSM_DIR / subset / f"{subset}.pssm.txt.{n}", n


def profile_info(subset: str) -> dict:
    pssm, txt, n = final_pssm(subset)
    rows = []
    for ln in txt.read_text(encoding="utf-8").splitlines()[3:]:
        p = ln.split()
        if len(p) < 44 or not p[0].isdigit():
            break
        rows.append((int(p[0]), p[1], dict(zip(AA20, map(int, p[22:42])))))
    master = "".join(r[1] for r in rows)   # the PSSM's master (PI seed: UPI00049A3B6C, 67 aa)
    minus1 = next((i for i in range(2, 26) if rows[i - 1][2]["G"] + rows[i - 1][2]["A"] >= 80
                   and sum(rows[i - 2][2][c] for c in "RKDE") >= 50), None)
    assert minus1, f"{subset}: no processing site found in the profile"
    return {"subset": subset, "pssm": pssm, "pssm_ascii": txt, "iteration": n, "master": master, "qlen": len(master),
            "minus1": minus1, "mature_start": minus1 + 1,
            "site": f"{master[max(0, minus1 - 8):minus1]}|{master[minus1:minus1 + 10]}",
            "minus1_G_pct": rows[minus1 - 1][2]["G"], "minus1_A_pct": rows[minus1 - 1][2]["A"]}


# --------------------------------------------------------------------------- #
# 2. Detectors
# --------------------------------------------------------------------------- #
PROFILE_FIELDS = "sseqid evalue bitscore pident length nident qstart qend sstart send slen qseq sseq"
SELF_FIELDS = "qseqid sseqid evalue bitscore pident length nident qstart qend sstart send qlen slen qseq sseq"


def make_db(fasta: Path, name: str) -> None:
    BLASTDB.mkdir(parents=True, exist_ok=True)
    for old in BLASTDB.glob(f"{name}.*"):
        old.unlink()
    run_tool("makeblastdb", ["-in", rel(fasta), "-dbtype", "prot", "-out", name, "-title", name],
             step=STEP, cwd=BLASTDB, logger=log)


def detector_a(profiles: dict, db: str, n_db: int, dbsize: int, tag: str) -> pd.DataFrame:
    """psiblast -in_pssm <final PSSM of each subset> against `db`, all HSPs, search-scale E-values."""
    frames = []
    for s, p in profiles.items():
        out = WORK / f"{tag}_profile_{s}.tsv"
        out.unlink(missing_ok=True)
        run_tool("psiblast", ["-in_pssm", rel(p["pssm"]), "-db", db, "-dbsize", dbsize,
                              "-comp_based_stats", 1, "-evalue", A_REPORT_EVALUE, "-max_target_seqs", n_db + 1000,
                              "-num_threads", THREADS, "-outfmt", f"6 {PROFILE_FIELDS}", "-out", rel(out)],
                 step=STEP, cwd=BLASTDB, logger=log)
        df = pd.read_csv(out, sep="\t", header=None, names=PROFILE_FIELDS.split(), dtype={"sseqid": str})
        out.unlink()
        df["subset"] = s
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def detector_b(seqs: dict[str, str], first_copy: dict[str, int], tag: str, dbsize: int | None = None,
               chunk: int | None = None) -> tuple[pd.DataFrame, dict]:
    """Own N-terminal NTERM aa against own downstream sequence, one blastp batch, self pairs only.

    `chunk` (synthetic control only): run in batches of this many pairs, each against a database of its own tails, with
    -dbsize = `dbsize` (the residues of the scan's tails database) so that E-values are on the scale of the scan. The
    synthetic tails all contain a complete archaellin, so one batch would report ~n^2 cross pairs."""
    if chunk:
        items = list(seqs.items())
        parts, infos = [], []
        for i in range(0, len(items), chunk):
            d, inf = detector_b(dict(items[i:i + chunk]), first_copy, f"{tag}{i // chunk:03d}", dbsize)
            parts.append(d)
            infos.append(inf)
            for f in BLASTDB.glob(f"{tag}{i // chunk:03d}_tails.*"):
                f.unlink()
            for f in WORK.glob(f"{tag}{i // chunk:03d}_self_*.fasta"):
                f.unlink()
        info = {k: sum(x[k] for x in infos) for k in ("n_query_tail_pairs", "n_pairs_anchored_at_first_copy",
                                                      "tails_db_residues", "n_hsps_all_pairs", "n_hsps_self_pairs",
                                                      "blastp_seconds")}
        info.update(dbsize_used=dbsize, n_batches=len(infos), batch_size=chunk)
        return pd.concat(parts, ignore_index=True), info
    q_fa, t_fa = WORK / f"{tag}_self_nterm.fasta", WORK / f"{tag}_self_tails.fasta"
    offsets, qs, ts = {}, [], []
    for sid, seq in seqs.items():
        starts = [1] + ([first_copy[sid]] if first_copy.get(sid, 1) > 20 else [])
        for st in starts:
            q, tail = seq[st - 1: st - 1 + NTERM], seq[st - 1 + NTERM:]
            if len(q) < NTERM or len(tail) < 20:
                continue
            pid = f"{sid}_{st}"
            qs.append((pid, q))
            ts.append((pid, tail))
            offsets[pid] = (sid, st)
    write_fasta(q_fa, qs)
    write_fasta(t_fa, ts)
    make_db(t_fa, f"{tag}_tails")
    tails_res = sum(len(t) for _, t in ts)
    out = WORK / f"{tag}_self_all_pairs.tsv"
    out.unlink(missing_ok=True)
    t0 = time.time()
    run_tool("blastp", ["-query", rel(q_fa), "-db", f"{tag}_tails", "-comp_based_stats", 1, "-seg", "no",
                        "-evalue", B_REPORT_EVALUE, "-max_target_seqs", len(ts) + 1000, "-num_threads", THREADS,
                        *(["-dbsize", dbsize] if dbsize else []),
                        "-outfmt", f"6 {SELF_FIELDS}", "-out", rel(out)], step=STEP, cwd=BLASTDB, logger=log)
    rows, n_all = [], 0
    with open(out, encoding="ascii") as fh:     # large (cross pairs between proteins): stream, keep self pairs only
        for ln in fh:
            n_all += 1
            q, s, _ = ln.split("\t", 2)
            if q == s:
                rows.append(ln.rstrip("\n").split("\t"))
    out.unlink()
    df = pd.DataFrame(rows, columns=SELF_FIELDS.split())
    for c in ("evalue", "bitscore", "pident"):
        df[c] = df[c].astype(float)
    for c in ("length", "nident", "qstart", "qend", "sstart", "send", "qlen", "slen"):
        df[c] = df[c].astype(int)
    df["sid"] = [offsets[x][0] for x in df["qseqid"]]
    df["window_start"] = [offsets[x][1] for x in df["qseqid"]]
    df["p_qstart"] = df["window_start"] + df["qstart"] - 1           # protein coordinates
    df["p_qend"] = df["window_start"] + df["qend"] - 1
    df["p_sstart"] = df["window_start"] + NTERM + df["sstart"] - 1
    df["p_send"] = df["window_start"] + NTERM + df["send"] - 1
    info = {"n_query_tail_pairs": len(ts), "n_pairs_anchored_at_first_copy": sum(1 for v in offsets.values() if v[1] > 1),
            "tails_db_residues": tails_res, "dbsize_used": dbsize or tails_res, "n_hsps_all_pairs": n_all,
            "n_hsps_self_pairs": len(df), "blastp_seconds": round(time.time() - t0, 1)}
    return df, info


# --------------------------------------------------------------------------- #
# 3. Merge HSPs into helix copies and characterise them
# --------------------------------------------------------------------------- #
def merge(intervals: list[dict]) -> list[list[dict]]:
    """Single-linkage merge of intervals overlapping by >= MERGE_OVERLAP of the shorter one."""
    groups: list[list[dict]] = []
    for iv in sorted(intervals, key=lambda d: (d["start"], d["end"])):
        hit = [g for g in groups if any(min(iv["end"], o["end"]) - max(iv["start"], o["start"]) + 1
                                        >= MERGE_OVERLAP * min(iv["end"] - iv["start"] + 1, o["end"] - o["start"] + 1)
                                        for o in g)]
        if not hit:
            groups.append([iv])
            continue
        keep = hit[0]
        keep.append(iv)
        for g in hit[1:]:
            keep.extend(g)
            groups.remove(g)
    return sorted(groups, key=lambda g: min(d["start"] for d in g))


def a_intervals(a: pd.DataFrame, profiles: dict) -> dict[str, list[dict]]:
    out = defaultdict(list)
    for r in a.itertuples():
        anc, how = map_position(r.qseq, r.sseq, r.qstart, r.sstart, r.qend, r.send,
                                profiles[r.subset]["mature_start"])
        out[r.sseqid].append({"det": "A", "start": int(r.sstart), "end": int(r.send), "evalue": float(r.evalue),
                              "bits": float(r.bitscore), "subset": r.subset,
                              "cov": (r.qend - r.qstart + 1) / profiles[r.subset]["qlen"],
                              "qrange": f"{r.qstart}-{r.qend}", "anchor": anc, "anchor_method": how,
                              "counted": r.evalue <= A_COUNT_EVALUE, "strong": r.evalue <= STRONG_EVALUE})
    return out


def b_intervals(b: pd.DataFrame) -> dict[str, list[dict]]:
    out = defaultdict(list)
    for r in b.itertuples():
        out[r.sid].append({"det": "B", "start": int(r.p_sstart), "end": int(r.p_send), "evalue": float(r.evalue),
                           "bits": float(r.bitscore), "cov": (r.qend - r.qstart + 1) / NTERM,
                           "qrange": f"{r.p_qstart}-{r.p_qend}", "q_from": int(r.p_qstart), "q_to": int(r.p_qend),
                           "pident": float(r.pident), "qseq": r.qseq, "sseq": r.sseq,
                           "counted": r.evalue <= B_COUNT_EVALUE, "strong": r.evalue <= STRONG_EVALUE})
    return out


def copies_of(seq: str, ivs: list[dict]) -> tuple[list[dict], list[dict]]:
    """Counted copies and sub-threshold segments of one sequence (protein coordinates)."""
    counted = merge([d for d in ivs if d["counted"]])
    copies = [summarise(g) for g in counted]
    sub = merge([d for d in ivs if not d["counted"]
                 and not any(min(d["end"], c["end"]) - max(d["start"], c["start"]) + 1 > 0 for c in copies)])
    # anchors of B-only copies through the alignment from copy 1
    if copies:
        c1 = copies[0]
        for c in copies[1:]:
            if c["anchor"] is None and c1["anchor"] is not None:
                b = c["best_B_hsp"]
                if b and b["q_from"] <= c1["anchor"] <= b["q_to"]:
                    c["anchor"], c["anchor_method"] = map_position(b["qseq"], b["sseq"], b["q_from"], b["start"],
                                                                   b["q_to"], b["end"], c1["anchor"])
                    c["anchor_method"] = "via self alignment to copy 1 (" + c["anchor_method"] + ")"
                elif b and c1["start"] <= b["q_to"] and b["q_from"] <= c1["end"]:
                    c["anchor"] = b["start"] - (b["q_from"] - c1["anchor"])
                    c["anchor_method"] = "via self alignment to copy 1 (extrapolated)"
        for c in copies:
            if c["anchor"] is None:
                c["anchor"], c["anchor_method"] = c["start"], "segment start (no anchor)"
            c["anchor"] = max(1, min(len(seq), c["anchor"]))
    return copies, [summarise(g) for g in sub]


def summarise(g: list[dict]) -> dict:
    a = [d for d in g if d["det"] == "A"]
    b = [d for d in g if d["det"] == "B"]
    ba = min(a, key=lambda d: d["evalue"]) if a else None
    bb = min(b, key=lambda d: d["evalue"]) if b else None
    return {"start": min(d["start"] for d in g), "end": max(d["end"] for d in g),
            "detectors": "+".join(x for x, y in (("A", a), ("B", b)) if y),
            "best_A_evalue": ba["evalue"] if ba else None, "best_A_subset": ba["subset"] if ba else "",
            "best_A_bits": ba["bits"] if ba else None, "best_A_query_range": ba["qrange"] if ba else "",
            "best_A_cov": max(d["cov"] for d in a) if a else None,
            "A_subsets": ";".join(sorted({d["subset"] for d in a})),
            "best_B_evalue": bb["evalue"] if bb else None, "best_B_bits": bb["bits"] if bb else None,
            "best_B_cov": max(d["cov"] for d in b) if b else None, "best_B_pident": bb["pident"] if bb else None,
            "B_source_range": bb["qrange"] if bb else "", "best_B_hsp": bb,
            "anchor": ba["anchor"] if ba else None, "anchor_method": ba["anchor_method"] if ba else "",
            "strong": any(d["strong"] for d in g), "coverage": max(d["cov"] for d in g)}


def characterise(seq: str, copies: list[dict], min_spacing: int) -> None:
    """Fill per-copy fields in place (positions are 1-based)."""
    for k, c in enumerate(copies, 1):
        anc = c["anchor"]
        c["copy_index"] = k
        up = seq[max(0, anc - 1 - UPSTREAM): anc - 1]
        c["upstream12"] = up
        c["site"] = f"{up}|{seq[anc - 1: anc - 1 + 12]}"
        c["minus1"] = seq[anc - 2] if anc >= 2 else ""
        c["cleavage_site_like"] = cleavage_like(seq, anc)
        mets = [i for i in range(max(1, anc - MET_SEARCH), anc) if seq[i - 1] == "M"]
        c["met_upstream_dist"] = (anc - mets[-1]) if mets else None
        c["kd_max15"] = kd_max(seq, anc)
        c["full"] = c["coverage"] >= FULL_COVERAGE
        c["spacing"] = (anc - copies[k - 2]["anchor"]) if k > 1 else None
        c["unit_start"] = 1 if k == 1 else c["start"]
    for k, c in enumerate(copies):
        c["unit_end"] = copies[k + 1]["start"] - 1 if k + 1 < len(copies) else len(seq)
        c["unit_len"] = c["unit_end"] - c["unit_start"] + 1
        c["window"] = seq[max(0, c["anchor"] - UPSTREAM - 1): c["anchor"] + IDENT_DOWN]
    for c in copies:
        c["identity_to_copy1"] = pct_identity(copies[0]["window"], c["window"]) if c["copy_index"] > 1 else None
        c["plausible_spacing"] = c["spacing"] is not None and c["spacing"] >= min_spacing
        # helix-related: profile-detected, or a self match whose source region overlaps copy 1
        b = c["best_B_hsp"]
        c["helix_related"] = ("A" in c["detectors"]) or bool(
            b and copies[0]["start"] <= b["q_to"] and b["q_from"] <= copies[0]["end"])
        c["fusion_like"] = (c["copy_index"] > 1 and c["strong"] and c["full"] and c["plausible_spacing"]
                            and c["helix_related"])


def cleavage_like(seq: str, anc: int) -> bool:
    """G or A at -1 and at least one K/R/D/E at -4..-2 (charged stretch before the processing site)."""
    if anc < 5:
        return False
    return seq[anc - 2] in "GA" and any(ch in "KRDE" for ch in seq[anc - 5: anc - 2])


# --------------------------------------------------------------------------- #
# 4. Split and match, tandem partners
# --------------------------------------------------------------------------- #
def split_and_match(units: list[tuple[str, str]], scan_fa: Path) -> pd.DataFrame:
    cols = ["query", "target", "fident", "alnlen", "qstart", "qend", "qlen", "tstart", "tend", "tlen", "evalue", "bits",
            "qcov", "tcov"]
    if not units:
        return pd.DataFrame(columns=cols)
    mdir = WORK / "split_match"
    shutil.rmtree(mdir, ignore_errors=True)
    mdir.mkdir(parents=True)
    write_fasta(mdir / "units.fasta", units)
    shutil.copyfile(scan_fa, mdir / "scan_set.fasta")
    rc = load_config()["funnel"]["redundancy"]
    run_tool("mmseqs", ["easy-search", "units.fasta", "scan_set.fasta", "units_vs_scan.m8", "tmp",
                        "--min-seq-id", SPLIT_MIN_ID, "-c", SPLIT_MIN_COV, "--cov-mode", 1,
                        "-s", rc["mmseqs_sensitivity"], "--max-seqs", 20000, "--threads", THREADS,
                        "--format-output", ",".join(cols), "-v", 1], step=STEP, cwd=mdir, logger=log)
    out = mdir / "units_vs_scan.m8"
    shutil.rmtree(mdir / "tmp", ignore_errors=True)
    (mdir / "scan_set.fasta").unlink()
    if not out.exists() or out.stat().st_size == 0:
        return pd.DataFrame(columns=cols)
    return pd.read_csv(out, sep="\t", header=None, names=cols, dtype={"query": str, "target": str})


COMPATIBLE = "same family, genus unassigned in one"
QUALIFYING_RELATIONS = ["same taxid", "same species", "same genus", COMPATIBLE]


def taxon_relation(m1: pd.Series, m2: pd.Series) -> str:
    """Closest shared rank. A RefSeq multispecies record (WP_) carries the common-ancestor taxon of the genomes that
    encode it, and many MAGs are classified only to family, so a pair in the same family with no genus assigned to one
    of them is genus-compatible (COMPATIBLE) rather than evidence of different genera."""
    if m1["taxid"] and m1["taxid"] == m2["taxid"]:
        return "same taxid"
    for rank in ("species", "genus"):
        if m1[rank] and m1[rank] == m2[rank]:
            return f"same {rank}"
    if m1["family"] and m1["family"] == m2["family"] and not (m1["genus"] and m2["genus"]):
        return COMPATIBLE
    for rank in ("family", "order", "class", "phylum"):
        if m1[rank] and m1[rank] == m2[rank]:
            return f"same {rank}"
    return "different phylum" if m1["phylum"] and m2["phylum"] else "unknown"


def accession_to_hit(needed: set[str], hit_ids: set[str]) -> dict[str, str]:
    """Map NCBI/UniParc accessions to the hit (database representative) with the identical sequence."""
    found = {a: a for a in needed if a in hit_ids}
    rest = needed - set(found)
    if not rest:
        return found
    t0 = time.time()
    with gzip.open(DB_GROUPS, "rt", encoding="utf-8") as fh:
        next(fh)
        for ln in fh:
            rep, _, members, _ = ln.split("\t", 3)
            if rep in hit_ids:
                hit = rest.intersection(members.split(";"))
                for a in hit:
                    found[a] = rep
    log.info("identical groups scanned in %.0f s (%d of %d accessions mapped to hits)", time.time() - t0,
             len(found), len(needed))
    return found


# --------------------------------------------------------------------------- #
# 5. Context
# --------------------------------------------------------------------------- #
class Context:
    """Annotation of the candidates from the outputs of steps 04-06 and 09 --tandem-only of the current run. USER
    2026-11-15: this step runs before step 07, so no funnel or tree output is read (no tree columns)."""
    def __init__(self, cfg: dict, hits: pd.DataFrame):
        self.trees: list[str] = []
        self.meta = pd.read_csv(HITS_META, sep="\t", dtype=str, keep_default_na=False).set_index("protein_acc")
        ai = pd.read_csv(ANNOT_INPUT, sep="\t", dtype=str, keep_default_na=False)
        self.annot_of = dict(zip(ai["hit_id"], ai["protein_acc"]))
        self.hit_of_annot = dict(zip(ai["protein_acc"], ai["hit_id"]))
        gc = pd.read_csv(CONTEXT_TSV, sep="\t", dtype=str, keep_default_na=False,
                         usecols=["protein_acc", "query_product", "archaellum_locus_call", "flaH_dist_bp",
                                  "nuc_acc", "start", "stop", "strand"])
        self.gc = gc.set_index("protein_acc")
        eco = pd.read_csv(ECOLOGY_TSV, sep="\t", dtype=str, keep_default_na=False,
                          usecols=["protein_acc", "niche_category", "genome_source", "assembly"])
        self.eco = eco.set_index("protein_acc")
        tan = pd.read_csv(TANDEM_TSV, sep="\t", dtype=str, keep_default_na=False)
        self.tandem = tan.set_index("protein_acc")
        self.members = {}

    def tree_status(self, acc: str, t: str) -> str:
        m = self.members[t].get(acc)
        if m is None:
            return "not in tree"
        return f"leaf ({m[0]})" if m[2] else f"member of leaf {m[1]} ({m[0]})"

    def tandem_call(self, acc: str) -> tuple[str, str]:
        an = self.annot_of.get(acc)
        if an is None:
            return "not determined (no NCBI record)", ""
        if an not in self.tandem.index:
            return "not determined", ""
        r = self.tandem.loc[an]
        return ("yes" if int(r["n_adjacent_archaellins"] or 0) > 0 else "no"), r["adjacent_archaellins"]

    def row(self, h: pd.Series, long_cut: int) -> dict:
        acc = h["protein_acc"]
        m = self.meta.loc[acc]
        an = self.annot_of.get(acc, "")
        gc = self.gc.loc[an] if an in self.gc.index else None
        eco = self.eco.loc[an] if an in self.eco.index else None
        product = gc["query_product"] if gc is not None else ""
        title = h["stitle"]
        genome_source = eco["genome_source"] if eco is not None else ""
        mag = ("yes (MAG: title prefix)" if title.startswith("MAG:") or product.startswith("MAG:") else
               "yes (genome source MAG)" if genome_source == "MAG" else "no" if eco is not None else "unknown")
        locus = gc["archaellum_locus_call"] if gc is not None else ""
        tcall, tadj = self.tandem_call(acc)
        d = {"protein_acc": acc, "length": int(h["length"]), f"ge_{long_cut}_aa": int(h["length"]) >= long_cut,
             "best_ref_class": h["best_ref_class"], "annotation_class": h["annotation_class"],
             "id_source": h["id_source"], "upi": h["upi"], "ncbi_acc_for_annotation": an, "is_MAG": mag,
             "genome_source": genome_source, "db_title": title, "ncbi_product": product,
             "partial_in_name": "yes" if "partial" in (title + " " + product).lower() else "no",
             "organism": h["organism"], "phylum": m["phylum"], "class": m["class"], "order": m["order"],
             "family": m["family"], "genus": m["genus"], "species": m["species"],
             "niche": eco["niche_category"] if eco is not None else "",
             "assembly": eco["assembly"] if eco is not None else "",
             "genome_location": (f"{gc['nuc_acc']}:{gc['start']}-{gc['stop']}({gc['strand']})"
                                 if gc is not None and gc["nuc_acc"] else ""),
             "archaellum_locus_call": locus, "has_FlaH_locus": locus in ("complete_core", "partial_with_H"),
             "tandem_archaellin": tcall, "adjacent_archaellins": tadj,
             "found_by_subsets": h["found_by_subsets"], "search_best_evalue": h["best_evalue"],
             "helix_coverage_funnel": h["helix_coverage"]}
        for t in self.trees:
            d[f"tree_{t}"] = self.tree_status(acc, t)
        return d


# --------------------------------------------------------------------------- #
# 6. Main
# --------------------------------------------------------------------------- #
def scan(hits: pd.DataFrame, profiles: dict, tag: str, dbsize_a: int, dbsize_b: int | None, min_spacing: int | None,
         chunk: int | None = None):
    """Run both detectors on hits (columns sid, seq); returns per-sid copies, sub-threshold segments and run info."""
    fa = WORK / f"{tag}_set.fasta"
    write_fasta(fa, zip(hits["sid"], hits["seq"]))
    make_db(fa, f"{tag}_set")
    a = detector_a(profiles, f"{tag}_set", len(hits), dbsize_a, tag)
    a_iv = a_intervals(a, profiles)
    first = {sid: min(d["start"] for d in v if d["counted"]) for sid, v in a_iv.items() if any(d["counted"] for d in v)}
    b, b_info = detector_b(dict(zip(hits["sid"], hits["seq"])), first, tag, dbsize_b, chunk)
    b_iv = b_intervals(b)
    res = {}
    for sid, seq in zip(hits["sid"], hits["seq"]):
        copies, sub = copies_of(seq, a_iv.get(sid, []) + b_iv.get(sid, []))
        if min_spacing is not None:
            characterise(seq, copies, min_spacing)
        res[sid] = (copies, sub)
    return res, a, b, b_info, fa


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--png", help="also write a static PNG of the review page to this path (development check)")
    args = ap.parse_args()
    cfg = load_config()
    long_cut = int(cfg["hits"]["long_length_flag_aa"])
    t0 = time.time()
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)
    profiles = {s: profile_info(s) for s in [cfg["psiblast"]["seed"]["name"]]}   # USER 2026-11-15: the single PI seed
    for s, p in profiles.items():
        log.info("profile %s: PSSM iteration %d, master %s, processing site %s (-1 = master position %d, G %d%%, A %d%%)",
                 s, p["iteration"], p["master"], p["site"], p["minus1"], p["minus1_G_pct"], p["minus1_A_pct"])
    search_db = json.loads(SEARCH_DB_JSON.read_text(encoding="utf-8"))["sizes"]["combined"]

    hits = pd.read_csv(HITS_TSV, sep="\t", dtype=str, keep_default_na=False)
    excl = all_trees_excluded(hits, cfg)
    hits = hits[~hits["protein_acc"].isin(excl)].reset_index(drop=True)
    seqs = read_fasta(HITS_FASTA)
    hits["seq"] = hits["protein_acc"].map(seqs)
    assert hits["seq"].notna().all() and (hits["seq"].str.len() == hits["length"].astype(int)).all()
    hits["sid"] = [f"h{i:05d}" for i in range(1, len(hits) + 1)]
    log.info("scan set: %d hits (%d annotation-excluded hits left out: lib.common.all_trees_excluded)", len(hits), len(excl))

    # ---- detectors on the scan set (anchors and spacing need the single-copy length distribution first)
    res, a_raw, b_raw, b_info, scan_fa = scan(hits, profiles, "scan", search_db["residues"], None, None)
    hits["n_copies"] = [len(res[s][0]) for s in hits["sid"]]
    hits["n_sub"] = [len(res[s][1]) for s in hits["sid"]]
    single = hits[(hits["n_copies"] == 1) & (hits["best_ref_class"] == "archaellin")]
    min_spacing = int(np.floor(np.percentile(single["length"].astype(int), 5)))
    log.info("spacing threshold: 5th percentile of the length of %d single-copy archaellin-class hits = %d aa",
             len(single), min_spacing)
    for sid, seq in zip(hits["sid"], hits["seq"]):
        characterise(seq, res[sid][0], min_spacing)
    tails_res = b_info["tails_db_residues"]
    a_raw.to_csv(WORK / "profile_hsps.tsv", sep="\t", index=False)
    b_raw.to_csv(WORK / "self_hsps.tsv", sep="\t", index=False)
    log.info("detector A: %d HSPs on %d sequences; detector B: %s", len(a_raw), a_raw["sseqid"].nunique(), b_info)

    # ---- per-hit summary (all hits; work file)
    by_sid = hits.set_index("sid")
    summ = []
    for sid in hits["sid"]:
        copies, sub = res[sid]
        h = by_sid.loc[sid]
        summ.append({"protein_acc": h["protein_acc"], "length": int(h["length"]), "best_ref_class": h["best_ref_class"],
                     "n_copies": len(copies), "copy_segments": ";".join(f"{c['start']}-{c['end']}" for c in copies),
                     "copy_anchors": ";".join(str(c["anchor"]) for c in copies),
                     "copy_best_evalue_A": ";".join(fmt_e(c["best_A_evalue"]) for c in copies),
                     "copy_best_evalue_B": ";".join(fmt_e(c["best_B_evalue"]) for c in copies),
                     "first_copy_start": copies[0]["start"] if copies else "",
                     "first_copy_anchor": copies[0]["anchor"] if copies else "",
                     "first_copy_site": copies[0]["site"] if copies else "",
                     "first_copy_cleavage_like": copies[0]["cleavage_site_like"] if copies else "",
                     "first_copy_kd_max15": copies[0]["kd_max15"] if copies else "",
                     "n_subthreshold_segments": len(sub),
                     "subthreshold_segments": ";".join(f"{s['start']}-{s['end']}" for s in sub),
                     "subthreshold_best_evalue_A": ";".join(fmt_e(s["best_A_evalue"]) for s in sub),
                     "subthreshold_best_evalue_B": ";".join(fmt_e(s["best_B_evalue"]) for s in sub)})
    summ = pd.DataFrame(summ)
    summ.to_csv(WORK / "copy_summary_all_hits.tsv", sep="\t", index=False)

    # ---- candidates: >= 2 counted copies, plus 1-copy sequences with a sub-threshold internal segment (tier 4)
    cand_sids = [s for s in hits["sid"] if len(res[s][0]) >= 2]
    near_sids = [s for s in hits["sid"] if len(res[s][0]) == 1 and res[s][1]]
    log.info("sequences with >= 2 copies: %d; 1 copy + a sub-threshold segment elsewhere: %d", len(cand_sids),
             len(near_sids))

    # ---- split and match
    units = [(f"{sid}_u{c['copy_index']}", by_sid.loc[sid, "seq"][c["unit_start"] - 1: c["unit_end"]])
             for sid in cand_sids for c in res[sid][0]]
    sm = split_and_match(units, scan_fa)
    sm["sid"] = sm["query"].str.split("_u").str[0]
    sm = sm[sm["target"] != sm["sid"]].copy()
    meta = pd.read_csv(HITS_META, sep="\t", dtype=str, keep_default_na=False).set_index("protein_acc")
    acc_of = dict(zip(hits["sid"], hits["protein_acc"]))
    sm["partner"] = sm["target"].map(acc_of)
    sm["relation"] = [taxon_relation(meta.loc[acc_of[s]], meta.loc[p]) for s, p in zip(sm["sid"], sm["partner"])]
    sm["qualifies"] = (sm["relation"].isin(QUALIFYING_RELATIONS)
                       & (sm["tlen"] >= min_spacing))
    sm.to_csv(WORK / "split_match_hits.tsv", sep="\t", index=False)

    # ---- tandem neighbours among partners
    ctx = Context(cfg, hits)
    hit_ids = set(hits["protein_acc"])
    need = set()
    for p in set(sm.loc[sm["qualifies"], "partner"]):
        _, adj = ctx.tandem_call(p)
        need |= set(filter(None, adj.split(";")))
    adj_map = accession_to_hit(need, hit_ids) if need else {}

    def adjacent_hits(p: str) -> set[str]:
        _, adj = ctx.tandem_call(p)
        return {adj_map[x] for x in filter(None, adj.split(";")) if x in adj_map}

    # ---- assemble candidate rows and copy rows
    cand_rows, copy_rows = [], []
    for sid in cand_sids + near_sids:
        h = by_sid.loc[sid]
        seq = h["seq"]
        copies, sub = res[sid]
        acc = h["protein_acc"]
        unit_partners = {}
        for c in copies:
            q = sm[(sm["query"] == f"{sid}_u{c['copy_index']}")].sort_values(["bits"], ascending=False)
            qual = q[q["qualifies"]]
            c["n_partners_any_taxon"] = len(q)
            c["n_partners_qualifying"] = len(qual)
            c["best_partner"] = (f"{q.iloc[0]['partner']} ({meta.loc[q.iloc[0]['partner'], 'organism']}; "
                                 f"{q.iloc[0]['relation']}; {q.iloc[0]['fident']:.1%} id; partner cov "
                                 f"{q.iloc[0]['tcov']:.0%}, unit cov {q.iloc[0]['qcov']:.0%}; {q.iloc[0]['tlen']} aa)"
                                 if len(q) else "")
            c["qualifying_partners"] = ";".join(qual["partner"].head(10))
            unit_partners[c["copy_index"]] = list(qual["partner"])
        junctions = []
        for c in copies[1:]:
            k = c["copy_index"]
            left, right = unit_partners.get(k - 1, []), unit_partners.get(k, [])
            tandem_pairs = [(p, q) for p in left for q in right if q in adjacent_hits(p) or p in adjacent_hits(q)]
            c["split_match_both_units"] = bool(left and right)
            c["split_match_units"] = ("both units" if left and right else f"unit {k - 1} only" if left else
                                      f"unit {k} only" if right else "neither unit")
            c["tandem_partner_pairs"] = ";".join(f"{p}+{q}" for p, q in tandem_pairs[:5])
            c["motif_or_identity"] = c["cleavage_site_like"] or (c["identity_to_copy1"] or 0) >= HIGH_IDENTITY
            junctions.append(c)
        fusion_like = [c for c in junctions if c["fusion_like"]]
        if not copies or len(copies) < 2:
            tier = TIERS[3]
        elif any(c["motif_or_identity"] and c["split_match_both_units"] for c in fusion_like):
            tier = TIERS[0]
        elif fusion_like:
            tier = TIERS[1]
        else:
            tier = TIERS[2]
        best_j = (sorted(fusion_like or junctions, key=lambda c: (-c["split_match_both_units"],
                                                                  -(c["identity_to_copy1"] or 0)))[0]
                  if junctions else None)
        row = {"tier": tier, **ctx.row(h, long_cut), "n_copies": len(copies),
               "copy_segments": ";".join(f"{c['start']}-{c['end']}" for c in copies),
               "copy_anchors": ";".join(str(c["anchor"]) for c in copies),
               "spacings": ";".join(str(c["spacing"]) for c in copies[1:]),
               "unit_lengths": ";".join(str(c["unit_len"]) for c in copies),
               "copy_detectors": ";".join(c["detectors"] for c in copies),
               "copy_best_evalue_A": ";".join(fmt_e(c["best_A_evalue"]) for c in copies),
               "copy_best_evalue_B": ";".join(fmt_e(c["best_B_evalue"]) for c in copies),
               "copy_query_coverage": ";".join(f"{c['coverage']:.2f}" for c in copies),
               "internal_sites": " ; ".join(c["site"] for c in copies[1:]),
               "internal_minus1": ";".join(c["minus1"] for c in copies[1:]),
               "internal_cleavage_site_like": ";".join("yes" if c["cleavage_site_like"] else "no" for c in copies[1:]),
               "internal_met_upstream_dist": ";".join(str(c["met_upstream_dist"] or "") for c in copies[1:]),
               "copy_kd_max15": ";".join(str(c["kd_max15"]) for c in copies),
               "identity_copy1_vs_copy2": (f"{copies[1]['identity_to_copy1']:.2f}"
                                           if len(copies) > 1 and copies[1]["identity_to_copy1"] is not None else ""),
               "n_fusion_like_internal_copies": len(fusion_like),
               "units_with_partner": f"{sum(1 for c in copies if c['n_partners_qualifying'])} of {len(copies)}",
               "split_match_best_partners": " | ".join(f"u{c['copy_index']}: {c['best_partner'] or 'none'}"
                                                       for c in copies),
               "split_match_qualifying_partners": " | ".join(f"u{c['copy_index']}: {c['qualifying_partners'] or 'none'}"
                                                             for c in copies),
               "tandem_partner_pairs": ";".join(c["tandem_partner_pairs"] for c in junctions if c["tandem_partner_pairs"]),
               "subthreshold_segments": ";".join(f"{s['start']}-{s['end']} (A {fmt_e(s['best_A_evalue']) or '-'}, "
                                                 f"B {fmt_e(s['best_B_evalue']) or '-'})" for s in sub),
               "tier_reason": tier_reason(tier, copies, junctions, fusion_like, min_spacing),
               "_sort": (TIERS.index(tier), -len(fusion_like),
                         -(best_j["split_match_both_units"] if best_j else 0),
                         min([c["best_A_evalue"] or 1e9 for c in copies[1:]] + [1e9])),
               "_sid": sid, "_seq": seq, "_copies": copies, "_sub": sub}
        cand_rows.append(row)
        for c in copies + [dict(s, copy_index=f"sub{i}") for i, s in enumerate(sub, 1)]:
            copy_rows.append(copy_row(acc, tier, seq, c))
    cand_rows.sort(key=lambda r: r["_sort"])
    # ---- the multi-copy list for step 07 (USER 2026-11-15: every hit with >= 2 counted copies is removed)
    tier_of = {r["protein_acc"]: r["tier"] for r in cand_rows}
    mc = summ[summ["n_copies"] >= 2][["protein_acc", "n_copies", "copy_segments", "best_ref_class", "length"]].copy()
    mc["tier"] = mc["protein_acc"].map(tier_of)
    mc["rule"] = ">= 2 counted copies of the base helix (funnel stage exclude_multi_copy_helix)"
    mc.to_csv(MULTI_COPY, sep="\t", index=False)
    log.info("multi-copy list: %d hits with >= 2 counted copies -> %s", len(mc), MULTI_COPY)

    # ---- controls
    controls = run_controls(hits, res, by_sid, cfg, profiles, search_db["residues"], tails_res, min_spacing, ctx)

    # ---- outputs
    stats, fig = write_outputs(cand_rows, copy_rows, hits, res, summ, profiles, min_spacing, long_cut, ctx, controls,
                               b_info, a_raw, search_db, excl, sm, adj_map, t0)
    if args.png:   # static check of the review page (not a pipeline output; written where the caller asks)
        fig.write_image(args.png, width=1400, height=fig.layout.height, scale=1)
        log.info("PNG preview written to %s", args.png)
    log.info("SUMMARY %s", json.dumps(stats["summary"], default=str))
    log.info("done in %.0f s", time.time() - t0)


def tier_reason(tier, copies, junctions, fusion_like, min_spacing) -> str:
    if tier == TIERS[3]:
        return "only one counted copy; another segment of the protein is below the counting thresholds"
    if tier in (TIERS[0], TIERS[1]):
        best = [c for c in fusion_like if c["motif_or_identity"] and c["split_match_both_units"]]
        c = (best or fusion_like)[0]
        parts = [f"copy {c['copy_index']} strong, full, spacing {c['spacing']} aa (>= {min_spacing})"]
        parts.append("cleavage-site-like" if c["cleavage_site_like"] else "no cleavage-site motif")
        if c["identity_to_copy1"] is not None:
            parts.append(f"identity to copy 1 {c['identity_to_copy1']:.0%}")
        parts.append(f"split and match: qualifying partners for {c['split_match_units']}")
        if c["tandem_partner_pairs"]:
            parts.append("partners are tandem neighbours")
        return "; ".join(parts)
    why = []
    for c in junctions:
        w = []
        if not c["strong"]:
            w.append("weak")
        if not c["full"]:
            w.append(f"short ({c['coverage']:.0%} of the query)")
        if not c["plausible_spacing"]:
            w.append(f"spacing {c['spacing']} aa < {min_spacing}")
        if not c["helix_related"]:
            w.append("self match outside the first helix copy (not a helix)")
        why.append(f"copy {c['copy_index']}: " + ", ".join(w))
    return "; ".join(why)


def copy_row(acc: str, tier: str, seq: str, c: dict) -> dict:
    sub = str(c["copy_index"]).startswith("sub")
    return {"protein_acc": acc, "tier": tier, "copy": c["copy_index"],
            "status": "sub-threshold segment (not counted)" if sub else "counted copy",
            "segment_start": c["start"], "segment_end": c["end"], "segment_seq": seq[c["start"] - 1: c["end"]],
            "anchor": c.get("anchor") or "", "anchor_method": c.get("anchor_method", ""), "detectors": c["detectors"],
            "best_evalue_A_search_scale": fmt_e(c["best_A_evalue"]), "best_A_subset": c["best_A_subset"],
            "best_A_bits": c["best_A_bits"] or "", "best_A_query_range": c["best_A_query_range"],
            "A_subsets": c["A_subsets"], "best_evalue_B_self": fmt_e(c["best_B_evalue"]),
            "best_B_bits": c["best_B_bits"] or "", "best_B_pident": c["best_B_pident"] or "",
            "B_source_range": c["B_source_range"], "query_coverage": f"{c['coverage']:.2f}",
            "strong": c["strong"], "full": c.get("full", ""), "site_upstream12|first12": c.get("site", ""),
            "minus1": c.get("minus1", ""), "cleavage_site_like": c.get("cleavage_site_like", ""),
            "met_upstream_dist": c.get("met_upstream_dist") or "", "kd_max15": c.get("kd_max15", ""),
            "spacing_from_previous": c.get("spacing") or "", "plausible_spacing": c.get("plausible_spacing", ""),
            "helix_related": c.get("helix_related", ""), "fusion_like": c.get("fusion_like", ""),
            "identity_to_copy1": f"{c['identity_to_copy1']:.2f}" if c.get("identity_to_copy1") is not None else "",
            "unit_start": c.get("unit_start", ""), "unit_end": c.get("unit_end", ""), "unit_length": c.get("unit_len", ""),
            "unit_partners_any_taxon": c.get("n_partners_any_taxon", ""),
            "unit_partners_qualifying": c.get("n_partners_qualifying", ""),
            "unit_best_partner": c.get("best_partner", ""), "unit_qualifying_partners": c.get("qualifying_partners", ""),
            "split_match_both_units": c.get("split_match_both_units", ""),
            "tandem_partner_pairs": c.get("tandem_partner_pairs", "")}


def read_clustal_segments(path: Path) -> dict[str, str]:
    """CLUSTAL alignment -> {name: ungapped segment} (the PI's N-terminal segments; negative control)."""
    rows: dict[str, list[str]] = {}
    for i, ln in enumerate(path.read_text(encoding="utf-8").splitlines()):
        if i == 0 or not ln.strip() or ln[0].isspace() or ln.lstrip()[0] in "*:.":
            continue
        name, seq = ln.split()[:2]
        rows.setdefault(name, []).append(seq)
    return {k: "".join(v).replace("-", "").upper() for k, v in rows.items()}


def run_controls(hits, res, by_sid, cfg, profiles, dbsize_a, tails_res, min_spacing, ctx) -> dict:
    """Negative controls (known single archaellins) and the synthetic-fusion positive control."""
    out = {}
    sid_of = dict(zip(hits["protein_acc"], hits["sid"]))
    # reference structures: scan-set hits with the identical full-length sequence (step 01 --references-only)
    refs = pd.read_csv(REF_TSV, sep="\t", dtype=str, keep_default_na=False)
    acc_of_seq: dict[str, list[str]] = defaultdict(list)
    for a, s in zip(hits["protein_acc"], hits["seq"]):
        acc_of_seq[s].append(a)
    out["reference_structures"] = {}
    for r in refs.itertuples():
        accs = sorted(acc_of_seq.get(r.sequence, []))
        out["reference_structures"][r.ref_label] = (
            {"hit": accs[0], "length": int(by_sid.loc[sid_of[accs[0]], "length"]),
             "n_copies": len(res[sid_of[accs[0]]][0]),
             "copy_segments": ";".join(f"{c['start']}-{c['end']}" for c in res[sid_of[accs[0]]][0]),
             "n_subthreshold": len(res[sid_of[accs[0]]][1])} if accs else {"hit": "", "match": "not in the scan set"})
    # the PI's alignment entries: scan-set hits that contain the ungapped segment exactly (input/Alignment.aln)
    out["pi_alignment_entries"] = {}
    for name, seg in read_clustal_segments(ROOT / cfg["psiblast"]["seed"]["alignment"]).items():
        accs = sorted(a for a, s in zip(hits["protein_acc"], hits["seq"]) if seg in s)
        d = {"hit": ";".join(accs[:5]), "match": f"segment in {len(accs)} scan-set hit(s)" if accs
             else "segment in no scan-set hit"}
        if accs:
            d.update(n_copies=len(res[sid_of[accs[0]]][0]), n_subthreshold=len(res[sid_of[accs[0]]][1]),
                     length=int(by_sid.loc[sid_of[accs[0]], "length"]))
        out["pi_alignment_entries"][name] = d
    n_ref2 = [k for k, v in out["reference_structures"].items() if v.get("n_copies", 1) != 1]
    n_pi2 = [k for k, v in out["pi_alignment_entries"].items() if v.get("n_copies", 1) != 1]
    out["reference_structures_not_1_copy"] = n_ref2
    out["pi_entries_not_1_copy"] = n_pi2

    # positive control: synthetic fusions of archaellin-archaellin tandem neighbours
    tan = ctx.tandem
    pairs = set()
    cls = dict(zip(hits["protein_acc"], hits["best_ref_class"]))
    for an, r in tan.iterrows():
        p = ctx.hit_of_annot.get(an)
        for y in filter(None, r["adjacent_archaellins"].split(";")):
            q = ctx.hit_of_annot.get(y)
            if p in sid_of and q in sid_of and p != q and cls[p] == cls[q] == "archaellin":
                pairs.add(tuple(sorted((p, q))))
    pairs = sorted(pairs)
    syn = []
    for i, (p, q) in enumerate(pairs, 1):
        sp, sq = by_sid.loc[sid_of[p], "seq"], by_sid.loc[sid_of[q], "seq"]
        cq = res[sid_of[q]][0]
        syn.append({"sid": f"s{i:05d}a", "seq": sp + sq, "p": p, "q": q, "variant": "both signal peptides",
                    "junction": len(sp) + 1})
        if cq:
            mature = sq[cq[0]["anchor"] - 1:]
            syn.append({"sid": f"s{i:05d}b", "seq": sp + mature, "p": p, "q": q,
                        "variant": "second protein from its mature start", "junction": len(sp) + 1})
    syn = pd.DataFrame(syn)
    sres, _, _, sb_info, _ = scan(syn, profiles, "synthetic", dbsize_a, tails_res, min_spacing, chunk=200)
    rows = []
    for r in syn.itertuples():
        copies, _ = sres[r.sid]
        lenp = len(by_sid.loc[sid_of[r.p], "seq"])
        c1 = res[sid_of[r.p]][0]
        second = [c for c in copies if c["start"] >= r.junction - 25]
        first = [c for c in copies if c["end"] < r.junction]
        c2 = second[0] if second else None
        rows.append({"sid": r.sid, "p": r.p, "q": r.q, "variant": r.variant, "n_copies": len(copies),
                     "p_alone_copies": len(c1), "q_alone_copies": len(res[sid_of[r.q]][0]),
                     "copy_in_first_protein": bool(first), "copy_at_junction": c2 is not None,
                     "second_copy_strong_full": bool(c2 and c2["strong"] and c2["full"]),
                     "second_copy_fusion_like": bool(c2 and c2["fusion_like"]),
                     "second_copy_cleavage_like": bool(c2 and c2["cleavage_site_like"]),
                     "second_copy_identity_ge_high": bool(c2 and (c2["identity_to_copy1"] or 0) >= HIGH_IDENTITY),
                     "second_copy_detectors": c2["detectors"] if c2 else "", "len_p": lenp})
    pc = pd.DataFrame(rows)
    pc.to_csv(WORK / "positive_control_synthetic_fusions.tsv", sep="\t", index=False)
    summary = {}
    for v, g in pc.groupby("variant"):
        ok = g[(g["p_alone_copies"] == 1) & (g["q_alone_copies"] == 1)]   # both parts single-copy on their own
        summary[v] = {"n_fusions": len(g), "n_both_parts_single_copy": len(ok),
                      "frac_two_or_more_copies": round(float((ok["n_copies"] >= 2).mean()), 4),
                      "frac_copy_at_junction": round(float(ok["copy_at_junction"].mean()), 4),
                      "frac_second_copy_strong_full": round(float(ok["second_copy_strong_full"].mean()), 4),
                      "frac_second_copy_fusion_like": round(float(ok["second_copy_fusion_like"].mean()), 4),
                      "frac_second_copy_cleavage_like": round(float(ok["second_copy_cleavage_like"].mean()), 4),
                      "frac_second_copy_identity_ge_0.5": round(float(ok["second_copy_identity_ge_high"].mean()), 4),
                      "frac_motif_or_identity": round(float((ok["second_copy_cleavage_like"]
                                                             | ok["second_copy_identity_ge_high"]).mean()), 4),
                      "second_copy_detectors": dict(Counter(ok["second_copy_detectors"]))}
    out["positive_control"] = {"n_tandem_pairs": len(pairs), "detector_B": sb_info, "by_variant": summary}
    log.info("controls: references not 1 copy %s; PI entries not 1 copy %s; positive control %s", n_ref2, n_pi2,
             json.dumps(summary))
    return out


# --------------------------------------------------------------------------- #
# 7. Outputs
# --------------------------------------------------------------------------- #
COPY_COLS = list(copy_row("", "", "", {"copy_index": 1, "start": 1, "end": 1, "detectors": "", "best_A_evalue": None,
                                       "best_A_subset": "", "best_A_bits": None, "best_A_query_range": "",
                                       "A_subsets": "", "best_B_evalue": None, "best_B_bits": None,
                                       "best_B_pident": None, "B_source_range": "", "coverage": 0.0,
                                       "strong": False}))


def cand_columns(long_cut: int, trees: list[str]) -> list[str]:
    return ["tier", "tier_reason", "protein_acc", "organism", "length", f"ge_{long_cut}_aa", "best_ref_class",
            "n_copies", "copy_segments", "copy_anchors", "spacings", "unit_lengths", "copy_detectors",
            "copy_best_evalue_A", "copy_best_evalue_B", "copy_query_coverage", "internal_sites", "internal_minus1",
            "internal_cleavage_site_like", "internal_met_upstream_dist", "copy_kd_max15", "identity_copy1_vs_copy2",
            "n_fusion_like_internal_copies", "units_with_partner", "split_match_best_partners",
            "split_match_qualifying_partners", "tandem_partner_pairs", "subthreshold_segments",
            "annotation_class", "id_source", "upi", "ncbi_acc_for_annotation", "is_MAG", "genome_source", "db_title",
            "ncbi_product", "partial_in_name", "phylum", "class", "order", "family", "genus", "species", "niche",
            "assembly", "genome_location", "archaellum_locus_call", "has_FlaH_locus", "tandem_archaellin",
            "adjacent_archaellins", "found_by_subsets", "search_best_evalue", "helix_coverage_funnel",
            *[f"tree_{t}" for t in trees]]


def definitions(min_spacing: int, long_cut: int, profiles: dict, dbsize: int, tails_res: int,
                scan_res: int) -> pd.DataFrame:
    sites = "; ".join(f"{s} {p['site']} (master position {p['minus1']})" for s, p in profiles.items())
    prof_txt = "; ".join(f"{s}: PSSM of iteration {p['iteration']}, master {p['qlen']} aa" for s, p in profiles.items())
    rows = [
        ("scan set", "the PSI-BLAST hits of data/interim/hits.tsv minus the hits left out of the annotation side "
                     "(lib.common.all_trees_excluded: the sequence-quality filter)"),
        ("base helix copy", "a segment matching the search query region (class III signal peptide + "
                            "alpha1 helix) by detector A or B at or below the counting threshold; overlapping HSPs "
                            f"(>= {MERGE_OVERLAP:.0%} of the shorter) are one copy; copy 1 = the most N-terminal copy"),
        ("detector A (profile)", "psiblast -in_pssm with the final PSSM of the search seeded with the PI's alignment "
                                 f"({prof_txt}) against the scan set, all HSPs, -comp_based_stats 1, -dbsize {dbsize:,} "
                                 "(the searched database), so E-values are on the scale of the search"),
        ("detector B (self-repeat)", f"blastp of each hit's own first {NTERM} aa against its own sequence after residue {NTERM} "
                                     f"(and, for hits whose first profile copy starts after residue 20, {NTERM} aa from that "
                                     "copy against the sequence after it); one batch against a database of all "
                                     f"tails ({tails_res:,} residues), self pairs only, -comp_based_stats 1, -seg no"),
        ("counting thresholds", f"A: E <= {A_COUNT_EVALUE:g} (search scale; about {A_COUNT_EVALUE * scan_res / dbsize:.0e} "
                                f"chance HSPs per profile in the whole scan set); B: E <= {B_COUNT_EVALUE:g} (about "
                                f"{B_COUNT_EVALUE:g} chance self-matches expected over the whole scan)"),
        ("reported, not counted", f"A HSPs with {A_COUNT_EVALUE:g} < E <= {A_REPORT_EVALUE:g} and B HSPs with "
                                  f"{B_COUNT_EVALUE:g} < E <= {B_REPORT_EVALUE:g} that do not overlap a copy "
                                  "(sub-threshold segments)"),
        ("strong copy", f"best E <= {STRONG_EVALUE:g} by A (the PSI-BLAST inclusion threshold) or B"),
        ("full copy", f"best HSP covers >= {FULL_COVERAGE:.0%} of its query (the PSSM master for A, the {NTERM}-aa window "
                      "for B; the funnel's helix-coverage rule)"),
        ("anchor", "residue aligned to the first mature position (+1) of the profile master; processing sites of the "
                   f"masters: {sites}"),
        ("site_upstream12|first12", "the 12 residues before the anchor | the first 12 of the copy"),
        ("cleavage_site_like", "G or A at -1 and at least one K/R/D/E at -4..-2 (the class III signal-peptide "
                               "processing site as seen in the profiles: G 55-56% / A 36-37% at -1 in the archaellin "
                               "profiles, charged residues before it)"),
        ("met_upstream_dist", f"distance from the nearest Met within {MET_SEARCH} residues upstream of the anchor to the "
                              "anchor (a possible start codon of a second gene)"),
        ("kd_max15", f"maximum mean Kyte-Doolittle hydropathy of a {KD_WINDOW}-aa window within the first {KD_SPAN} "
                     "residues from the anchor"),
        ("spacing", "anchor of copy k minus anchor of copy k-1 (aa)"),
        ("plausible spacing", f"spacing >= {min_spacing} aa = 5th percentile of the length of archaellin-class hits "
                              "with exactly one copy (95% of single archaellins are at least this long)"),
        ("identity to copy 1", f"{NTERM}-aa windows (-{UPSTREAM}..+{IDENT_DOWN} around the anchors), global alignment BLOSUM62, gap -10/-0.5, "
                               "free end gaps; identical positions / length of the shorter window"),
        ("unit", "the protein cut at each internal copy: unit 1 = residue 1 to the residue before copy 2; unit k = "
                 "segment start of copy k to the residue before copy k+1 (or the end)"),
        ("split and match", f"each unit vs the scan set with MMseqs2 {tool_version('mmseqs')} easy-search, identity >= "
                            f"{SPLIT_MIN_ID:.0%} (fident), coverage of the partner >= {SPLIT_MIN_COV:.0%} (--cov-mode 1); "
                            f"a partner qualifies if it is another hit, >= {min_spacing} aa, of the same taxid, species "
                            "or genus, or of the same family with no genus assigned to one of the two (RefSeq "
                            "multispecies records carry the common-ancestor taxon; many MAGs are classified only to "
                            "family) (hits_meta.tsv); unit coverage is reported"),
        ("tandem_partner_pairs", "qualifying partners of the two units at a junction that are tandem neighbours in "
                                 "their own genome (tandem_archaellins.tsv, same gene cluster, <= 2 genes apart)"),
        ("fusion-like internal copy", "strong AND full AND plausible spacing AND helix-related (found by the profiles, "
                                      "or a self match whose source region overlaps copy 1)"),
        (TIERS[0], "a fusion-like internal copy that is cleavage-site-like or >= "
                   f"{HIGH_IDENTITY:.0%} identical to copy 1, AND split and match finds qualifying partners for both "
                   "units at that junction"),
        (TIERS[1], "a fusion-like internal copy, without the split-and-match (or motif/identity) support of tier 1"),
        (TIERS[2], ">= 2 counted copies, but no internal copy is fusion-like (weak, short, too close, or a self "
                   "match outside the helix)"),
        (TIERS[3], "one counted copy plus a sub-threshold segment elsewhere; listed so thresholds can be relaxed; "
                   "not counted as a second copy"),
        (f"ge_{long_cut}_aa", f"length >= {long_cut} aa (config hits.long_length_flag_aa, the PI's extra-domain cut-off)"),
        ("is_MAG", "'MAG:' prefix in the database title or NCBI product, or genome source MAG (step 06)"),
        ("multi_copy_hits.tsv", ">= 2 counted copies: removed from every tree by step 07 (stage exclude_multi_copy_helix, "
                                "USER 2026-11-15); the genes keep their genomic context"),
        ("archaellum_locus_call / has_FlaH_locus", "step 05 locus call; FlaH locus = complete_core or partial_with_H"),
        ("tandem_archaellin", "step 05/09 tandem call (data/interim/tandem_archaellins.tsv)"),
    ]
    return pd.DataFrame(rows, columns=["term", "definition"])


def write_outputs(cand_rows, copy_rows, hits, res, summ, profiles, min_spacing, long_cut, ctx, controls,
                  b_info, a_raw, search_db, excl, sm, adj_map, t0):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cols = cand_columns(long_cut, ctx.trees)
    cand = pd.DataFrame([{k: r[k] for k in cols} for r in cand_rows], columns=cols)
    write_csv(cand, OUT_CAND)
    copies = pd.DataFrame(copy_rows, columns=COPY_COLS)
    write_csv(copies, OUT_COPIES)
    defs = definitions(min_spacing, long_cut, profiles, search_db["residues"], b_info["tails_db_residues"],
                       int(hits["length"].astype(int).sum()))   # terms and thresholds: manifest params (tiers)
    with open(OUT_FASTA, "w", encoding="ascii", newline="\n") as fh:
        for r in cand_rows:
            subs = ",".join(f"{s['start']}-{s['end']}" for s in r["_sub"])
            fh.write(f">{r['protein_acc']} tier={r['tier'].split()[0]} length={r['length']} "
                     f"copies={r['copy_segments'].replace(';', ',')} anchors={r['copy_anchors'].replace(';', ',')}"
                     + (f" subthreshold={subs}" if subs else "")
                     + f" organism={r['organism'].replace(' ', '_')}\n{r['_seq']}\n")
    log.info("wrote %s (%d rows), %s (%d rows), %s", OUT_CAND, len(cand), OUT_COPIES, len(copies), OUT_FASTA)
    fig = build_html(cand_rows, len(hits), min_spacing, long_cut, controls)
    stats = collect_stats(cand_rows, hits, summ, profiles, min_spacing, long_cut, ctx, controls, b_info, a_raw,
                          search_db, excl, sm, adj_map)
    stats["runtime_s"] = round(time.time() - t0, 1)
    params = {
        "scan_set": "hits.tsv minus lib.common.all_trees_excluded (step-07 all-trees stages)",
        "query_region_aa": {"detector_A_master": {s: p["qlen"] for s, p in profiles.items()},
                            "detector_B_window": NTERM},
        "detector_A": {"program": "psiblast -in_pssm (BLAST+ 2.17.0)", "pssm": {s: str(p["pssm"].relative_to(RAW.parent.parent))
                                                                                   for s, p in profiles.items()},
                       "pssm_iteration": {s: p["iteration"] for s, p in profiles.items()},
                       "dbsize": search_db["residues"], "comp_based_stats": 1, "max_hsps": "unlimited (default)",
                       "max_target_seqs": len(hits) + 1000, "report_evalue": A_REPORT_EVALUE,
                       "count_evalue": A_COUNT_EVALUE},
        "detector_B": {"program": "blastp (BLAST+ 2.17.0)", "query": f"own residues 1-{NTERM} (+ {NTERM} aa from the first profile "
                       "copy when it starts after residue 20)", "subject": "own downstream sequence",
                       "database": "all tails, one batch, self pairs kept", "comp_based_stats": 1, "seg": "no",
                       "report_evalue": B_REPORT_EVALUE, "count_evalue": B_COUNT_EVALUE},
        "strong_evalue": STRONG_EVALUE, "full_coverage": FULL_COVERAGE, "merge_overlap": MERGE_OVERLAP,
        "processing_site_rule": "-1 = first master position 2..25 with G+A >= 80% after a position with R+K+D+E >= 50% "
                                "(final PSSM, weighted observed percentages)",
        "processing_sites": {s: {"site": p["site"], "minus1": p["minus1"], "G_pct": p["minus1_G_pct"],
                                 "A_pct": p["minus1_A_pct"]} for s, p in profiles.items()},
        "cleavage_site_like": "G or A at -1 and >= 1 K/R/D/E at -4..-2",
        "kd": {"window": KD_WINDOW, "span_from_anchor": KD_SPAN, "scale": "Kyte-Doolittle 1982"},
        "met_search_upstream": MET_SEARCH,
        "identity": f"{NTERM}-aa windows -{UPSTREAM}..+{IDENT_DOWN} around anchors; global BLOSUM62, gap -10/-0.5, free end gaps; ident/shorter",
        "high_identity": HIGH_IDENTITY,
        "spacing_threshold_aa": min_spacing,
        "spacing_threshold_rule": "floor of the 5th percentile of the length of archaellin-class hits with exactly 1 copy",
        "split_and_match": {"program": f"MMseqs2 {tool_version('mmseqs')} easy-search", "min_seq_id": SPLIT_MIN_ID,
                            "coverage": SPLIT_MIN_COV, "cov_mode": "1 (target = partner)",
                            "sensitivity": load_config()["funnel"]["redundancy"]["mmseqs_sensitivity"],
                            "max_seqs": 20000, "partner_min_length": min_spacing,
                            "taxon": "same taxid, species or genus, or same family with no genus assigned to one "
                                     "of the two (hits_meta.tsv)"},
        "tiers": dict(defs[defs["term"].isin(TIERS)].values.tolist()),
        "long_length_flag_aa": long_cut,
    }
    notes = ["Production step (USER 2026-11-15): multi_copy_hits.tsv is read by step 07 (stage exclude_multi_copy_helix); "
             "the review tables are for the reader. Runs before step 07, so no funnel, tree or motility-list output is "
             "read (no tree columns).",
             "Work files (regenerated at every run): data/interim/fused_tandem_archaellins/ (scan_set.fasta, BLAST "
             "databases, profile_hsps.tsv, self_hsps.tsv, copy_summary_all_hits.tsv, split_match_hits.tsv, "
             "positive_control_synthetic_fusions.tsv).",
             "Detector B cross pairs between different proteins (the bulk of the blastp output) are discarded while "
             "reading; only self pairs are kept.",
             "Synthetic positive control: detector B in batches of 200 pairs with -dbsize = residues of the scan's tails "
             "database (E-values on the scan scale; the number of sequences in the length adjustment differs slightly)."]
    inputs = [HITS_TSV, HITS_META, HITS_FASTA, ANNOT_INPUT, TANDEM_TSV, REF_TSV, DB_GROUPS,
              SEARCH_DB_JSON, CONTEXT_TSV, ECOLOGY_TSV, PSIBLAST_LONG,
              ROOT / load_config()["psiblast"]["seed"]["alignment"], *annotation_exclusion_files(load_config()),
              *[p["pssm"] for p in profiles.values()], *[p["pssm_ascii"] for p in profiles.values()]]
    outputs = [MULTI_COPY, OUT_CAND, OUT_COPIES, OUT_FASTA, OUT_HTML, WORK / "copy_summary_all_hits.tsv",
               WORK / "profile_hsps.tsv", WORK / "self_hsps.tsv", WORK / "split_match_hits.tsv",
               WORK / "positive_control_synthetic_fusions.tsv"]
    write_step_manifest(STEP, params=params, inputs=inputs, outputs=outputs, stats=stats, notes=notes)
    return stats, fig


def crosstab(df: pd.DataFrame, by: str) -> dict:
    t = pd.crosstab(df[by], df["copies_bin"]).reindex(columns=["0", "1", "2", ">=3"], fill_value=0)
    return {str(k): {c: int(v) for c, v in row.items()} for k, row in t.iterrows()}


def collect_stats(cand_rows, hits, summ, profiles, min_spacing, long_cut, ctx, controls, b_info, a_raw, search_db,
                  excl, sm, adj_map) -> dict:
    s = summ.copy()
    s["copies_bin"] = s["n_copies"].map(lambda n: ">=3" if n >= 3 else str(n))
    s["length_bin"] = s["length"].map(lambda L: next(lab for lo, hi, lab in LENGTH_BINS if lo <= L <= hi))
    s["long"] = s["length"] >= long_cut
    multi = s[s["n_copies"] >= 2]
    arch_long = set(s.loc[(s["best_ref_class"] == "archaellin") & s["long"], "protein_acc"])
    tiers = {}
    for t in TIERS:
        rows = [r for r in cand_rows if r["tier"] == t]
        tiers[t] = {"n": len(rows), "proteins": [r["protein_acc"] for r in rows],
                    f"n_ge_{long_cut}_aa": sum(r[f"ge_{long_cut}_aa"] for r in rows),
                    f"archaellin_class_ge_{long_cut}_aa": sum(r["protein_acc"] in arch_long for r in rows)}
    # first copy of each hit
    fc = s[s["n_copies"] >= 1]
    first_start = fc["first_copy_start"].astype(int)
    arch1 = fc[fc["best_ref_class"] == "archaellin"]
    minus1 = arch1["first_copy_site"].str.split("|").str[0].str[-1:]
    cleav = {}
    for cls, g in fc.groupby("best_ref_class"):
        m1 = g["first_copy_site"].str.split("|").str[0].str[-1:]
        cleav[cls] = {"n": len(g), "cleavage_site_like": round(float(g["first_copy_cleavage_like"].astype(bool).mean()), 3),
                      "G_at_minus1": round(float((m1 == "G").mean()), 3),
                      "A_at_minus1": round(float((m1 == "A").mean()), 3),
                      "kd_max15_median": float(pd.to_numeric(g["first_copy_kd_max15"], errors="coerce").median())}
    # E-value scale check: best detector-A HSP per hit and subset vs the search's final iteration
    calib = evalue_calibration(a_raw, hits)
    stats = {
        "scan_set_residues": int(s["length"].sum()),
        "expected_chance_A_hsps_per_profile_in_scan_at_count_threshold": round(A_COUNT_EVALUE * int(s["length"].sum())
                                                                               / search_db["residues"], 5),
        "summary": {"n_scanned": len(s), "copies": dict(Counter(s["copies_bin"])),
                    "n_with_ge2_copies": int((s["n_copies"] >= 2).sum()),
                    "tiers": {t: v["n"] for t, v in tiers.items()},
                    "spacing_threshold_aa": min_spacing},
        "n_hits_tsv": len(s) + len(excl), "excluded_all_trees": sorted(excl),
        "copies_overall": {c: int(n) for c, n in s["copies_bin"].value_counts().items()},
        "copies_by_best_ref_class": crosstab(s, "best_ref_class"),
        "copies_by_length_bin": crosstab(s, "length_bin"),
        f"copies_by_ge_{long_cut}_aa": crosstab(s.assign(long=s["long"].map({True: f">= {long_cut}", False: f"< {long_cut}"})), "long"),
        "ge2_copies": {"n": len(multi), f"n_ge_{long_cut}_aa": int(multi["long"].sum()),
                       "proteins": multi["protein_acc"].tolist(),
                       f"archaellin_class_ge_{long_cut}_aa_hits": len(arch_long),
                       f"ge2_among_archaellin_class_ge_{long_cut}_aa": int(multi["protein_acc"].isin(arch_long).sum())},
        "tiers": tiers,
        "zero_copy_hits_by_class": {k: int(v) for k, v in s.loc[s["n_copies"] == 0, "best_ref_class"].value_counts().items()},
        "first_copy_start": {"1-20": int((first_start <= 20).sum()), "21-100": int(((first_start > 20) & (first_start <= 100)).sum()),
                             ">100": int((first_start > 100).sum())},
        "first_copy_processing_site_by_class": cleav,
        "subthreshold_segments": {"n_hits_with_any": int((s["n_subthreshold_segments"] > 0).sum()),
                                  "n_hits_1_copy_plus_subthreshold": int(((s["n_copies"] == 1) & (s["n_subthreshold_segments"] > 0)).sum())},
        "detector_A": {"n_hsps": len(a_raw), "n_sequences": int(a_raw["sseqid"].nunique()),
                       "n_hsps_counted": int((a_raw["evalue"] <= A_COUNT_EVALUE).sum()),
                       "n_sequences_counted": int(a_raw.loc[a_raw["evalue"] <= A_COUNT_EVALUE, "sseqid"].nunique()),
                       "n_sequences_with_2plus_hsps_same_profile": int((a_raw.groupby(["sseqid", "subset"]).size() > 1)
                                                                       .groupby(level=0).any().sum()),
                       "evalue_vs_search_final_iteration": calib},
        "detector_B": b_info,
        "split_and_match": {"n_units": int(sm["query"].nunique()) if len(sm) else 0, "n_rows": len(sm),
                            "n_qualifying_rows": int(sm["qualifies"].sum()) if len(sm) else 0,
                            "n_adjacent_accessions_mapped_to_hits": len(adj_map)},
        "controls": controls,
        "processing_sites": {k: v["site"] for k, v in profiles.items()},
    }
    return stats


PSIBLAST_LONG = RESULTS / "psiblast" / "psiblast_hits_long.tsv"


def evalue_calibration(a_raw: pd.DataFrame, hits: pd.DataFrame) -> dict:
    """log10(E detector A / E search) for the best HSP per hit in each subset's final search iteration."""
    long_ = pd.read_csv(PSIBLAST_LONG, sep="\t", dtype={"sacc": str},
                        usecols=["subset", "iteration", "sacc", "evalue", "final_iteration"])
    long_ = long_[long_["final_iteration"]]
    best_s = long_.groupby(["subset", "sacc"])["evalue"].min()
    sid_acc = dict(zip(hits["sid"], hits["protein_acc"]))
    a = a_raw.assign(acc=a_raw["sseqid"].map(sid_acc)).groupby(["subset", "acc"])["evalue"].min()
    j = pd.concat([a.rename("a"), best_s.rename("s")], axis=1, join="inner")
    j = j[(j["a"] > 0) & (j["s"] > 0)]
    r = np.log10(j["a"] / j["s"])
    return {sub: {"n": int(len(g)), "median_log10_ratio": round(float(g.median()), 3),
                  "q05_q95": [round(float(g.quantile(0.05)), 3), round(float(g.quantile(0.95)), 3)]}
            for sub, g in r.groupby(level=0)}


# --------------------------------------------------------------------------- #
# 8. Interactive review page (Plotly; style and dark-mode handling as step 13 and the retired step 12)
# --------------------------------------------------------------------------- #
# Categorical slots 1-4 of the dataviz reference palette in their fixed order (validator: adjacent pairs pass light and
# dark; the tier number is also printed at every bar end and in the table view). Muted grey = hatch of sub-threshold segments.
TIER_COLOURS = {TIERS[0]: ("#2a78d6", "#3987e5"), TIERS[1]: ("#eb6834", "#d95926"),
                TIERS[2]: ("#1baf7a", "#199e70"), TIERS[3]: ("#eda100", "#c98500")}
# text, secondary ink, grid/line, surface, unit track
INK = {"light": ("#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb", "#c3c2b7"),
       "dark": ("#f0efec", "#c3c2b7", "#2c2c2a", "#1a1a19", "#52514e")}
MUTED = "#898781"
ROW_PX = 40
BASE_PX = 240        # title, legend and x axis


def build_html(cand_rows: list[dict], n_scan: int, min_spacing: int, long_cut: int, controls: dict):
    import plotly.graph_objects as go
    text, sub_ink, grid, surface, track = INK["light"]
    fig = go.Figure()
    labels = {r["protein_acc"]: f"{r['protein_acc']} · {short(r['organism'], 34)} · {r['length']} aa" for r in cand_rows}
    tiers_present = [t for t in TIERS if any(r["tier"] == t for r in cand_rows)]
    trace_tier = []

    def add(trace, tier):
        fig.add_trace(trace)
        trace_tier.append(tier)

    for t in tiers_present:
        rows = [r for r in cand_rows if r["tier"] == t]
        col = TIER_COLOURS[t][0]
        ux, ub, uy, uh = [], [], [], []
        cx, cb, cy, ch = [], [], [], []
        sx, sb, sy, sh = [], [], [], []
        lx, ly, lt = [], [], []
        for r in rows:
            y = labels[r["protein_acc"]]
            head = f"<b>{r['protein_acc']}</b> · {r['organism']}<br>{r['length']} aa · {r['best_ref_class']} · tier {t}"
            for c in r["_copies"]:
                ux.append(c["unit_len"])
                ub.append(c["unit_start"] - 1)
                uy.append(y)
                uh.append(f"{head}<br><b>unit {c['copy_index']}</b>: {c['unit_start']}-{c['unit_end']} "
                          f"({c['unit_len']} aa)<br>split and match: {c['n_partners_qualifying']} qualifying partner(s)"
                          f"<br>best partner: {c['best_partner'] or 'none (>= 90% id, >= 80% partner coverage)'}")
                cx.append(c["end"] - c["start"] + 1)
                cb.append(c["start"] - 1)
                cy.append(y)
                ch.append(f"{head}<br><b>copy {c['copy_index']}</b>: {c['start']}-{c['end']} (anchor {c['anchor']})"
                          f"<br>detectors {c['detectors']} · E(A) {fmt_e(c['best_A_evalue']) or '–'}"
                          f" · E(B) {fmt_e(c['best_B_evalue']) or '–'} · query coverage {c['coverage']:.0%}"
                          f"<br>site {c['site']} · cleavage-site-like {'yes' if c['cleavage_site_like'] else 'no'}"
                          f" · KD max {c['kd_max15']}"
                          + (f"<br>spacing {c['spacing']} aa · identity to copy 1 "
                             f"{(c['identity_to_copy1'] or 0):.0%}" if c["copy_index"] > 1 else ""))
            for s in r["_sub"]:
                sx.append(s["end"] - s["start"] + 1)
                sb.append(s["start"] - 1)
                sy.append(y)
                sh.append(f"{head}<br><b>sub-threshold segment</b> {s['start']}-{s['end']} (not counted)<br>"
                          f"E(A) {fmt_e(s['best_A_evalue']) or '–'} · E(B) {fmt_e(s['best_B_evalue']) or '–'}")
            lx.append(r["length"])
            ly.append(y)
            lt.append(f"  tier {t.split()[0]} · {r['n_copies']} cop{'y' if r['n_copies'] == 1 else 'ies'} at "
                      f"{', '.join(str(c['start']) for c in r['_copies'])}")
        add(go.Bar(x=ux, base=ub, y=uy, orientation="h", width=0.3, hovertext=uh, hoverinfo="text",
                   marker=dict(color=track, line=dict(color=surface, width=2), cornerradius=3),
                   name="unit", legendgroup="unit", showlegend=False, meta="unit"), t)
        add(go.Bar(x=cx, base=cb, y=cy, orientation="h", width=0.6, hovertext=ch, hoverinfo="text",
                   marker=dict(color=col, line=dict(color=surface, width=2), cornerradius=3),
                   name=f"helix copy, tier {t}", legendgroup=t, legendrank=TIERS.index(t) + 1,
                   meta=f"copy{TIERS.index(t)}"), t)
        if sx:
            add(go.Bar(x=sx, base=sb, y=sy, orientation="h", width=0.6, hovertext=sh, hoverinfo="text",
                       marker=dict(color="rgba(0,0,0,0)", line=dict(color=MUTED, width=1), cornerradius=3,
                                   pattern=dict(shape="/", fgcolor=MUTED, bgcolor="rgba(0,0,0,0)", size=6)),
                       name="sub-threshold segment", legendgroup="sub", showlegend=False, meta="sub"), t)
        add(go.Scatter(x=lx, y=ly, mode="text", text=lt, textposition="middle right", hoverinfo="skip",
                       textfont=dict(color=sub_ink, size=12), showlegend=False, meta="label"), t)

    # legend-only entries that stay visible under every tier filter
    add(go.Bar(x=[None], y=[None], orientation="h", marker=dict(color=track), name="unit (protein cut at each "
               "internal copy)", legendgroup="unit", legendrank=10, meta="unit"), "legend")
    if any(r["_sub"] for r in cand_rows):
        add(go.Bar(x=[None], y=[None], orientation="h", name="sub-threshold segment (not counted)",
                   marker=dict(color="rgba(0,0,0,0)", line=dict(color=MUTED, width=1),
                               pattern=dict(shape="/", fgcolor=MUTED, bgcolor="rgba(0,0,0,0)", size=6)),
                   legendgroup="sub", legendrank=11, meta="sub"), "legend")
    order = [labels[r["protein_acc"]] for r in cand_rows]
    xmax = max([r["length"] for r in cand_rows] + [100])
    n = len(cand_rows)
    pc = controls["positive_control"]["by_variant"]
    pcs = "; ".join(f"{v['frac_two_or_more_copies']:.1%} of {v['n_both_parts_single_copy']:,} ({k})" for k, v in pc.items())
    fig.update_layout(
        title=dict(text=(f"Hits with two or more base-helix copies: candidate fused tandem archaellins"
                         f"<br><sup>{sum(r['n_copies'] >= 2 for r in cand_rows)} of {n_scan:,} PSI-BLAST hits have ≥ 2 "
                         f"copies; bars to scale in residues. Filled block = helix copy (colour = review tier); thin "
                         f"track = units cut at each internal copy (split and match); hatched = sub-threshold segment."
                         f"<br>Positive control, synthetic fusions of tandem neighbours detected as ≥ 2 copies: {pcs}."
                         f"</sup>"), x=0.01, y=1, yref="container", yanchor="top", pad=dict(t=14)),
        barmode="overlay", bargap=0,
        xaxis=dict(title="Residue", range=[0, xmax * 1.28], showgrid=True, gridcolor=grid, zeroline=False,
                   linecolor=track, ticks="outside", tickcolor=track),
        yaxis=dict(categoryorder="array", categoryarray=order, autorange="reversed", automargin=True,
                   showgrid=False, ticks=""),
        legend=dict(orientation="h", x=0, xanchor="left", y=1.0, yanchor="bottom", traceorder="normal",
                    itemclick=False, itemdoubleclick=False),
        font=dict(family="Inter, Segoe UI, Arial, sans-serif", size=13, color=text),
        paper_bgcolor=surface, plot_bgcolor=surface, autosize=True, height=BASE_PX + ROW_PX * n,
        margin=dict(l=20, r=20, t=160, b=60), hoverlabel=dict(bgcolor=surface, bordercolor=grid, font=dict(color=text)))

    rows_by_tier = {t: [labels[r["protein_acc"]] for r in cand_rows if r["tier"] == t] for t in tiers_present}
    views = {"all": {"label": f"All ({n})", "visible": [True] * len(trace_tier), "rows": order}}
    for t in tiers_present:
        views[t] = {"label": f"{t} ({len(rows_by_tier[t])})", "visible": [x in (t, "legend") for x in trace_tier],
                    "rows": rows_by_tier[t]}
    table = [{"tier": r["tier"], "acc": r["protein_acc"], "organism": r["organism"], "length": r["length"],
              "class": r["best_ref_class"], "copies": r["copy_segments"].replace(";", ", "),
              "eA": ", ".join(e or "–" for e in r["copy_best_evalue_A"].split(";")),
              "eB": ", ".join(e or "–" for e in r["copy_best_evalue_B"].split(";")),
              "sites": r["internal_sites"], "ident": r["identity_copy1_vs_copy2"],
              "partners": r["split_match_best_partners"], "reason": r["tier_reason"]} for r in cand_rows]
    dark_tiers = {f"copy{TIERS.index(t)}": [TIER_COLOURS[t][0], TIER_COLOURS[t][1]] for t in TIERS}
    t_d, s_d, g_d, b_d, k_d = INK["dark"]
    post_js = f"""
    (function(){{ var gd=document.getElementsByClassName('plotly-graph-div')[0], views={json.dumps(views)},
        table={json.dumps(table)}, tiers={json.dumps(dark_tiers)}, ROW={ROW_PX}, BASE={BASE_PX};
      var css=document.createElement('style');
      css.textContent=":root{{--ink:{text};--sub:{sub_ink};--line:{grid};--surface:{surface}}}"
        +"@media (prefers-color-scheme: dark){{:root{{--ink:{t_d};--sub:{s_d};--line:{g_d};--surface:{b_d}}}}}"
        +"body{{background:var(--surface);color:var(--ink);margin:0;font:13px Inter,'Segoe UI',Arial,sans-serif}}"
        +".views{{display:flex;flex-wrap:wrap;gap:6px;margin:10px 16px 0}}"
        +".views button{{font:inherit;color:var(--sub);background:var(--surface);border:1px solid var(--line);"
        +"border-radius:6px;padding:5px 12px;cursor:pointer}}"
        +".views button[aria-pressed=true]{{color:var(--surface);background:var(--ink);border-color:var(--ink)}}"
        +".tbl{{margin:8px 16px 24px;overflow-x:auto}} .tbl table{{border-collapse:collapse;font-variant-numeric:tabular-nums}}"
        +".tbl th,.tbl td{{text-align:left;vertical-align:top;padding:4px 8px;border-bottom:1px solid var(--line)}}"
        +".tbl th{{color:var(--sub);font-weight:600}} .tbl caption{{text-align:left;color:var(--sub);padding:4px 0}}";
      document.head.appendChild(css);
      var bar=document.createElement('div'); bar.className='views'; bar.setAttribute('role','group');
      bar.setAttribute('aria-label','Review tier');
      var box=document.createElement('div'); box.className='tbl';
      function esc(s){{ return String(s).replace(/[&<>]/g,function(c){{return {{'&':'&amp;','<':'&lt;','>':'&gt;'}}[c];}}); }}
      function render(k){{ var rows=table.filter(function(r){{ return k==='all' || r.tier===k; }});
        var h='<table><caption>Table view ('+rows.length+' rows; all columns in fused_tandem_candidates.csv)</caption>'
          +'<tr><th>Tier</th><th>Protein</th><th>Organism</th><th>Length</th><th>Class</th><th>Copies</th>'
          +'<th>E (A, search scale)</th><th>E (B, self)</th><th>Internal site(s)</th><th>Id. copy 1/2</th>'
          +'<th>Split and match</th><th>Why this tier</th></tr>';
        rows.forEach(function(r){{ h+='<tr><td>'+esc(r.tier)+'</td><td>'+esc(r.acc)+'</td><td>'+esc(r.organism)+'</td><td>'
          +r.length+'</td><td>'+esc(r['class'])+'</td><td>'+esc(r.copies)+'</td><td>'+esc(r.eA)+'</td><td>'+esc(r.eB)
          +'</td><td><code>'+esc(r.sites)+'</code></td><td>'+esc(r.ident)+'</td><td>'+esc(r.partners)+'</td><td>'
          +esc(r.reason)+'</td></tr>'; }});
        box.innerHTML=h+'</table>'; }}
      Object.keys(views).forEach(function(k,i){{ var b=document.createElement('button'); b.type='button';
        b.textContent=views[k].label; b.setAttribute('aria-pressed', i===0?'true':'false');
        b.onclick=function(){{ Plotly.update(gd,{{visible:views[k].visible}},
            {{'yaxis.categoryarray':views[k].rows,height:BASE+ROW*views[k].rows.length}});
          render(k);
          bar.querySelectorAll('button').forEach(function(x){{x.setAttribute('aria-pressed', x===b?'true':'false');}}); }};
        bar.appendChild(b); }});
      gd.parentNode.insertBefore(bar, gd); gd.parentNode.appendChild(box); render('all');
      function idx(m){{ var o=[]; gd.data.forEach(function(t,i){{ if(t.meta===m) o.push(i); }}); return o; }}
      function apply(){{ var d=window.matchMedia('(prefers-color-scheme: dark)').matches;
        var t=d?'{t_d}':'{text}', s=d?'{s_d}':'{sub_ink}', g=d?'{g_d}':'{grid}', b=d?'{b_d}':'{surface}', k=d?'{k_d}':'{track}';
        Plotly.restyle(gd,{{'marker.color':k,'marker.line.color':b}},idx('unit'));
        Object.keys(tiers).forEach(function(m){{ var ix=idx(m); if(ix.length) Plotly.restyle(gd,
          {{'marker.color':tiers[m][d?1:0],'marker.line.color':b}},ix); }});
        Plotly.restyle(gd,{{'textfont.color':s}},idx('label'));
        Plotly.relayout(gd,{{paper_bgcolor:b,plot_bgcolor:b,'font.color':t,'xaxis.gridcolor':g,'xaxis.linecolor':k,
          'xaxis.tickcolor':k,'hoverlabel.bgcolor':b,'hoverlabel.bordercolor':g,'hoverlabel.font.color':t}}); }}
      apply(); window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change',apply); }})();
    """
    fig.write_html(OUT_HTML, include_plotlyjs=True, full_html=True, default_width="100%",
                   config={"responsive": True, "displaylogo": False,
                           "toImageButtonOptions": {"format": "svg", "filename": "fused_tandem_candidates"}},
                   post_script=post_js)
    log.info("wrote %s (%d rows)", OUT_HTML, n)
    return fig


if __name__ == "__main__":
    main()
