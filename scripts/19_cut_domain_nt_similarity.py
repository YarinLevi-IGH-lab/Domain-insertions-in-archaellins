"""Step 19: nucleotide similarity of the cut archaellin insertion domains within and between structural clusters.

Question
--------
The lab cut the extra (insertion) domain out of each AlphaFold archaellin model by hand and clustered the cut domains
structurally with Foldseek. Step 18 retrieved the verified CDS nucleotide sequence of each domain (the
gap-inclusive span from the first to the last modelled residue). This step asks:
  * are domains of the same structural cluster more similar at the nucleotide level than domains of different
    clusters,
  * is that explained only by the host organisms being closely related (taxonomically stratified control), and
  * how recently did same-cluster domains diverge (synonymous divergence, dS)?

Inputs (read-only)
  2026-11-30 re-run on the new cut-domain models: step-18 tables are CSV; the cluster file is config
  inputs.structure_clusters (USER 2026-12-02: input/archellins_280plus_table_filtered.xlsx, one row per protein, read
  with the shared loader lib.cluster_list.load_cluster_list; until 2026-12-02 input/clusters_with_ids_updated.xlsx,
  before that input/stracture_clusters/clusters_with_ids_updated0911.csv). It has no Dali / solved-structure columns, so the
  cluster summary carries none (they are carried over only if a future cluster table has them).
  results/tables/cut_domain_nucleotides.csv        step 18, one row per cut domain; status == 'ok' are used
  results/cut_domain_nt/cut_domains_span_nt.fasta  step 18, nucleotide span of each ok domain
  results/cut_domain_nt/cut_domains_span_aa.fasta  step 18, its translation (NCBI genetic code 11)
  results/tables/cut_domain_clusters.csv           step 18, per-cluster info
  results/manifests/18_cut_domain_nucleotides.json step 18 provenance (checksummed only)
  config inputs.structure_clusters                 cluster member order (checked against the step-18 table)

Method (all numbers are computed here; see docs/cut_domain_nucleotides_METHODS.md)
  A. All pairs of the ok domains (i < j in figure order), Biopython PairwiseAligner in "overlap" (semi-global) mode:
     global alignment whose end gaps score 0 (domain boundaries were cut by hand).
       1. protein: BLOSUM62, gap open -10, extend -0.5 (EMBOSS needle defaults; a gap of length L scores -10-0.5(L-1)).
          Overlap region = from the first to the last alignment column in which both sequences have a residue;
          identity = identical columns / overlap columns (internal gap columns count in the denominator, end overhangs
          do not; X never counts as identical). Coverage of a sequence = its residues inside the overlap / its length;
          aa_coverage_shorter uses the shorter sequence (equal lengths: the smaller of the two coverages).
       2. codon-guided nt identity (PRIMARY): each sequence's codons threaded onto the protein alignment (1 aa column =
          3 nt columns); same overlap definition; a gap codon = 3 non-identical columns; only A/C/G/T count as identical.
       3. direct nt identity (secondary): nt spans aligned directly in overlap mode, match 5, mismatch -4, open -10,
          extend -0.5 (EDNAFULL-like needle defaults); N scores -4 against everything (also N); same overlap definition.
       4. Nei-Gojobori (1986) pS, pN and Jukes-Cantor dS, dN on the codon-guided alignment inside the overlap; codon
          columns with a gap or a non-ACGT base in either sequence are dropped. Implemented here with lookup tables that
          reproduce Biopython 1.88 Bio.codonalign.codonseq NG86 exactly (k = 1; a change to a stop codon counts as a
          non-synonymous site; codons differing at 2-3 positions: all mutational pathways weighted equally); validated
          against Bio.codonalign.codonseq.cal_dn_ds on all 61 x 61 sense-codon pairs (per-codon tables) and end to end
          on 50 domain pairs. pS >= 0.75 (pN >= 0.75): JC correction undefined -> dS (dN) = NaN and a saturation flag.
       5. taxonomic relation of the pair: the deepest rank (species, genus, family, order, class, phylum) at which both
          members have the same, known taxon. Empty ranks are unknown; NCBI placeholder species names ("<taxon>
          archaeon", "<genus> sp." without a strain/isolate designation, "archaeon") are treated as unknown species.
          No shared rank: different_phylum if both phyla are known, else unresolved.
       6. same_cluster: both domains in the same Foldseek cluster (singletons only form between-cluster pairs).
       7. 2026-11-30: a pair whose optimal alignment has no overlap at all (no column with residues in both) has
          undefined identities (empty / NaN; was an assertion error). Such pairs are counted in the manifest and left
          out of every identity mean, median and nearest-neighbour choice (statistics use finite values only).
  B. Permutation tests (seed 20261115, 10,000 permutations of the cluster labels over the ok domains, which preserves
     the cluster sizes; one-sided, p = (k+1)/(N+1), k = permutations with a statistic >= the observed one):
       global (mean within - mean between) for nt_identity_codon, aa_identity, nt_identity_direct; stratified by
       taxonomic relation (strata with >= 10 within-cluster pairs) and by "rank known and different" pools; the same
       on pairs whose overlap covers >= 50% of the shorter domain (sensitivity); nearest neighbour (is the most
       nt-similar other domain in the same cluster; ties: hit if any tied neighbour is); per cluster (observed median
       within-cluster nt_identity_codon vs 10,000 random same-size sets of domains, Benjamini-Hochberg across clusters;
       2026-11-30: the same random sets also give the test of the median within-cluster aa_identity, columns aa_*,
       and the summary carries the between-cluster background medians of both measures).
  C. Per-cluster MUSCLE protein MSAs (clusters with >= 2 ok members), back-translated to codon alignments.

Outputs
  2026-11-30: result tables are ONE CSV each (lib.common.write_csv; were TSV, the pairs table .tsv.gz); figures are
  SVG + PNG only (USER 2026-11-24 "png and svg is sufficient"; were also PDF), saved and checked with lib.figure_kit.
  results/tables/cut_domain_nt_pairs.csv, cut_domain_nt_cluster_summary.csv, cut_domain_nt_nearest_neighbours.csv,
  cut_domain_nt_tests.csv
  results/cut_domain_nt/matrices/*.tsv           square matrices in figure order
  results/cut_domain_nt/cluster_msa/cluster_NNN_aa.fasta, cluster_NNN_codon.fasta
  results/figures/cut_domain_nt/*.{png,svg}       + figure_legends.txt (Fig1, Fig1b, Fig2, Fig4, Fig5; Fig3
                                                   nt-vs-aa removed 2026-12-10, superseded by step 19b)
  results/manifests/19_cut_domain_nt_similarity.json
Scratch: data/interim/cut_domain_nt/dev19/ (MUSCLE working files).
No network access. Deterministic (fixed seeds, ordered parallel map, gzip mtime 0, figure metadata without dates).
"""
from __future__ import annotations

import gzip
import json
import multiprocessing as mp
import os
import re
import struct
import sys
import time
import warnings
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import Bio  # noqa: E402
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import SeqIO  # noqa: E402
from Bio.Align import PairwiseAligner, substitution_matrices  # noqa: E402
from Bio.Data import CodonTable  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, PowerNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter, MultipleLocator  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, RESULTS, ROOT, get_logger, load_config, read_csv_table, run_tool,  # noqa: E402
                        sha256_file, tool_path, tool_version, write_csv, write_step_manifest)
from lib.figure_kit import png_facts, svg_facts  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-02: one loader for the cluster list)

STEP = "19_cut_domain_nt_similarity"

# --------------------------------------------------------------------------- #
# Parameters
# --------------------------------------------------------------------------- #
SEED = 20261115
N_PERM = 10_000                     # label permutations (global, stratified, nearest-neighbour tests)
N_CLUSTER_DRAWS = 10_000            # random same-size domain sets per cluster
MIN_WITHIN_PAIRS_STRATUM = 10       # a stratum is tested only with at least this many within-cluster pairs
MIN_COVERAGE_SHORTER = 0.5          # "adequate overlap": the overlap holds >= 50% of the shorter domain's residues
BH_ALPHA = 0.05
GENETIC_CODE = 11
NG86_K = 1.0                        # transition/transversion weight of Biopython's NG86 (1 = original NG86)
AA_MATRIX, AA_OPEN, AA_EXTEND = "BLOSUM62", -10.0, -0.5
NT_MATCH, NT_MISMATCH, NT_OPEN, NT_EXTEND = 5.0, -4.0, -10.0, -0.5
END_GAP_SCORE = 0.0
N_WORKERS = max(1, min(16, (os.cpu_count() or 2) - 2))
TAX_RANKS = ["species", "genus", "family", "order", "class", "phylum"]          # deepest first
REL_CATS = [f"same_{r}" for r in TAX_RANKS] + ["different_phylum", "unresolved"]
KNOWN_DIFF_RANKS = ["genus", "family", "order", "class", "phylum"]
PLACEHOLDER_SPECIES_RE = re.compile(r"(?:^|\s)archaeon$|\ssp\.$")
AA_IDENTICAL_LETTERS = "ACDEFGHIKLMNPQRSTVWY"
NT_LETTERS = "ACGT"
FASTA_WIDTH = 60

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
# 2026-11-30 re-run on the new models: step-18 tables are CSV; cluster file from config (read_struct_clusters)
IN_TSV = RESULTS / "tables" / "cut_domain_nucleotides.csv"
IN_NT = RESULTS / "cut_domain_nt" / "cut_domains_span_nt.fasta"
IN_AA = RESULTS / "cut_domain_nt" / "cut_domains_span_aa.fasta"
IN_CLUSTERS = RESULTS / "tables" / "cut_domain_clusters.csv"
IN_MANIFEST18 = RESULTS / "manifests" / "18_cut_domain_nucleotides.json"
IN_CSV = ROOT / load_config()["inputs"]["structure_clusters"]      # was input/stracture_clusters/..._0911.csv
# 2026-11-30: ONE CSV per result table (were .tsv / .tsv.gz)
OUT_PAIRS = RESULTS / "tables" / "cut_domain_nt_pairs.csv"
OUT_CLUSTER = RESULTS / "tables" / "cut_domain_nt_cluster_summary.csv"
OUT_NN = RESULTS / "tables" / "cut_domain_nt_nearest_neighbours.csv"
OUT_TESTS = RESULTS / "tables" / "cut_domain_nt_tests.csv"
OUT_MATRIX_DIR = RESULTS / "cut_domain_nt" / "matrices"
OUT_MSA_DIR = RESULTS / "cut_domain_nt" / "cluster_msa"
OUT_FIG_DIR = RESULTS / "figures" / "cut_domain_nt"
WORK = INTERIM / "cut_domain_nt" / "dev19"
MUSCLE_WORK = WORK / "muscle_work"

# --------------------------------------------------------------------------- #
# Figure style (as scripts/12b_length_histogram_supp_figure.py)
# --------------------------------------------------------------------------- #
DPI = 600
FONT_PREFERENCE = ["Arial", "Liberation Sans", "DejaVu Sans"]
PT_TICK, PT_LABEL, PT_NOTE = 8, 9, 8
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
AXIS_PT, GRID_PT, REF_PT = 0.6, 0.5, 0.8
WITHIN, BETWEEN = "#2a78d6", "#8a8a85"
WITHIN_DARK, BETWEEN_DARK = "#184f95", "#52514e"
MASK_GRAY = "#dcdbd4"
HEATMAP_GAMMA = 2.0                 # heatmap colour = (identity/100)^2: spreads the 30-100% range
HEATMAP_TICKS = [0, 30, 40, 50, 60, 70, 80, 90, 100]
SEQ_BLUE = ["#fcfcfb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
SEQ_GRAY = ["#e8e7e2", "#c3c2b7", "#a3a29a", "#8a8a85", "#6b6a66", "#52514e", "#2f2e2c"]

GAP = ord("-")


# =========================================================================== #
# Alignment helpers (used by the worker processes; no logging here)
# =========================================================================== #
def _lookup(letters: str) -> np.ndarray:
    t = np.zeros(256, dtype=bool)
    t[np.frombuffer(letters.encode("ascii"), dtype=np.uint8)] = True
    return t


AA_VALID = _lookup(AA_IDENTICAL_LETTERS)
NT_VALID = _lookup(NT_LETTERS)


def make_aa_aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "global"
    al.substitution_matrix = substitution_matrices.load(AA_MATRIX)
    al.open_gap_score = AA_OPEN
    al.extend_gap_score = AA_EXTEND
    al.end_insertion_score = END_GAP_SCORE      # end gaps (open and extend, both ends) free -> overlap alignment
    al.end_deletion_score = END_GAP_SCORE
    _check_aligner(al, AA_OPEN, AA_EXTEND)
    return al


def nt_substitution_matrix():
    m = substitution_matrices.Array(alphabet="ACGTN", dims=2)
    m[:, :] = NT_MISMATCH
    for b in NT_LETTERS:
        m[b, b] = NT_MATCH
    return m


def make_nt_aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "global"
    al.substitution_matrix = nt_substitution_matrix()
    al.open_gap_score = NT_OPEN
    al.extend_gap_score = NT_EXTEND
    al.end_insertion_score = END_GAP_SCORE
    al.end_deletion_score = END_GAP_SCORE
    _check_aligner(al, NT_OPEN, NT_EXTEND)
    return al


def _check_aligner(al, op, ex):
    for kind in ("insertion", "deletion"):
        assert getattr(al, f"open_internal_{kind}_score") == op
        assert getattr(al, f"extend_internal_{kind}_score") == ex
        for side in ("left", "right"):
            assert getattr(al, f"open_{side}_{kind}_score") == END_GAP_SCORE
            assert getattr(al, f"extend_{side}_{kind}_score") == END_GAP_SCORE


def codon_indices(nt: str) -> np.ndarray:
    """Codon index 16*b1 + 4*b2 + b3 (A,C,G,T = 0..3) per codon; -1 if the codon has a non-ACGT base."""
    code = np.full(256, -1, dtype=np.int64)
    for k, b in enumerate(NT_LETTERS):
        code[ord(b)] = k
    c = code[np.frombuffer(nt.encode("ascii"), dtype=np.uint8)].reshape(-1, 3)
    idx = c[:, 0] * 16 + c[:, 1] * 4 + c[:, 2]
    idx[(c < 0).any(axis=1)] = -1
    return idx


def ng86_tables(code: int = GENETIC_CODE, k: float = NG86_K):
    """Per-codon synonymous / non-synonymous sites and per-codon-pair synonymous / non-synonymous differences, with the
    conventions of Biopython 1.88 (Bio.codonalign.codonseq._count_site_NG86 / _count_diff_NG86):
      sites: each of the 9 single-base neighbours of a sense codon is synonymous (same amino acid) or not (other
             amino acid or stop); transitions weigh k, transversions 1; the codon's 3 sites are split in proportion.
      differences: codons differing at d positions -> all d! orders of the single-base steps, equally weighted; a step
             is synonymous when both codons encode the same amino acid (stop codons included as 'no amino acid')."""
    table = CodonTable.unambiguous_dna_by_id[code]
    fwd, stops = table.forward_table, set(table.stop_codons)
    codons = [a + b + c for a in NT_LETTERS for b in NT_LETTERS for c in NT_LETTERS]
    aa_of = {c: fwd.get(c) for c in codons}
    purines = {"A", "G"}
    s_site = np.full(64, np.nan)
    n_site = np.full(64, np.nan)
    for ci, c in enumerate(codons):
        if c in stops:
            continue
        s = n = 0.0
        for p in range(3):
            for b in NT_LETTERS:
                if b == c[p]:
                    continue
                w = k if ((c[p] in purines) == (b in purines)) else 1.0
                m = c[:p] + b + c[p + 1:]
                if m not in stops and aa_of[m] == aa_of[c]:
                    s += w
                else:
                    n += w
        norm = (s + n) / 3.0
        s_site[ci], n_site[ci] = s / norm, n / norm
    sd = np.zeros((64, 64))
    nd = np.zeros((64, 64))
    for i1, c1 in enumerate(codons):
        for i2, c2 in enumerate(codons):
            diff = [p for p in range(3) if c1[p] != c2[p]]
            if not diff:
                continue
            paths = list(permutations(diff))
            n_syn = n_non = 0
            for path in paths:
                cur = c1
                for p in path:
                    nxt = cur[:p] + c2[p] + cur[p + 1:]
                    if aa_of[cur] == aa_of[nxt]:
                        n_syn += 1
                    else:
                        n_non += 1
                    cur = nxt
            sd[i1, i2] = n_syn / len(paths)
            nd[i1, i2] = n_non / len(paths)
    return codons, s_site, n_site, sd, nd


def jc(p: float) -> float:
    """Jukes-Cantor distance; NaN when p >= 0.75 (undefined)."""
    if not np.isfinite(p) or p >= 0.75:
        return float("nan")
    return abs(-0.75 * np.log(1.0 - 4.0 / 3.0 * p))


def overlap_stats(ra: np.ndarray, rb: np.ndarray, valid: np.ndarray):
    """(overlap columns, identical columns, residues of a in overlap, residues of b in overlap, lo, hi) of two gapped
    rows (uint8). Overlap = first..last column where both rows have a residue."""
    both = (ra != GAP) & (rb != GAP)
    idx = np.flatnonzero(both)
    if idx.size == 0:
        return 0, 0, 0, 0, -1, -1
    lo, hi = int(idx[0]), int(idx[-1]) + 1
    sa, sb = ra[lo:hi], rb[lo:hi]
    ident = int(np.count_nonzero((sa == sb) & valid[sa]))
    return hi - lo, ident, int(np.count_nonzero(sa != GAP)), int(np.count_nonzero(sb != GAP)), lo, hi


def coverage_shorter(len_a: int, len_b: int, cov_a: float, cov_b: float) -> float:
    if len_a < len_b:
        return cov_a
    if len_b < len_a:
        return cov_b
    return min(cov_a, cov_b)


def _row(s: str) -> np.ndarray:
    return np.frombuffer(s.encode("ascii"), dtype=np.uint8)


PAIR_COLUMNS = [
    "aa_score", "aa_aln_cols", "aa_overlap_cols", "aa_identical", "aa_identity", "aa_coverage_1", "aa_coverage_2",
    "aa_coverage_shorter", "nt_codon_overlap_cols", "nt_codon_identical", "nt_identity_codon",
    "ng86_n_codons", "ng86_S_sites", "ng86_N_sites", "ng86_Sd", "ng86_Nd", "ng86_pS", "ng86_pN", "ng86_dS", "ng86_dN",
    "nt_direct_score", "nt_direct_aln_cols", "nt_direct_overlap_cols", "nt_direct_identical", "nt_identity_direct",
    "nt_direct_coverage_shorter",
]

_W: dict = {}


def _init_worker(aa_list, nt_list):
    warnings.simplefilter("ignore")
    _W["aa"], _W["nt"] = aa_list, nt_list
    _W["aa_al"], _W["nt_al"] = make_aa_aligner(), make_nt_aligner()
    _, s_site, n_site, sd, nd = ng86_tables()
    _W.update(s_site=s_site, n_site=n_site, sd=sd, nd=nd)
    _W["codons"] = [_row(s).reshape(-1, 3) for s in nt_list]
    _W["cidx"] = [codon_indices(s) for s in nt_list]


def measure_pair(i: int, j: int, return_codons: bool = False):
    """All pairwise measures of domains i and j (tuple in PAIR_COLUMNS order)."""
    W = _W
    A, B = W["aa"][i], W["aa"][j]
    aln = W["aa_al"].align(A, B)[0]
    ra, rb = _row(aln[0]), _row(aln[1])
    ocols, oid, res_a, res_b, lo, hi = overlap_stats(ra, rb, AA_VALID)
    cov_a, cov_b = res_a / len(A), res_b / len(B)
    aa_ident = oid / ocols if ocols else float("nan")
    # codon threading: one aa column = 3 nt columns; a gap = '---'
    ga, gb = ra != GAP, rb != GAP
    nta = np.full((len(ra), 3), GAP, dtype=np.uint8)
    ntb = np.full((len(rb), 3), GAP, dtype=np.uint8)
    nta[ga] = W["codons"][i]
    ntb[gb] = W["codons"][j]
    if ocols:
        sa, sb = nta[lo:hi].ravel(), ntb[lo:hi].ravel()
        nt_id = int(np.count_nonzero((sa == sb) & NT_VALID[sa]))
        nt_ident = nt_id / (3 * ocols)
    else:
        nt_id, nt_ident = 0, float("nan")
    # NG86 on codon columns with residues in both sequences (inside the overlap by definition), ACGT only
    both = ga & gb
    ca = W["cidx"][i][(np.cumsum(ga) - 1)[both]]
    cb = W["cidx"][j][(np.cumsum(gb) - 1)[both]]
    keep = (ca >= 0) & (cb >= 0)
    ca, cb = ca[keep], cb[keep]
    n_cod = int(ca.size)
    if n_cod:
        s_sites = (float(W["s_site"][ca].sum()) + float(W["s_site"][cb].sum())) / 2.0
        n_sites = (float(W["n_site"][ca].sum()) + float(W["n_site"][cb].sum())) / 2.0
        s_d, n_d = float(W["sd"][ca, cb].sum()), float(W["nd"][ca, cb].sum())
        p_s = s_d / s_sites if s_sites > 0 else float("nan")
        p_n = n_d / n_sites if n_sites > 0 else float("nan")
    else:
        s_sites = n_sites = s_d = n_d = p_s = p_n = float("nan")
    d_s, d_n = jc(p_s), jc(p_n)
    # direct nucleotide alignment
    naln = W["nt_al"].align(W["nt"][i], W["nt"][j])[0]
    na, nb = _row(naln[0]), _row(naln[1])
    ncols, nid, nres_a, nres_b, _, _ = overlap_stats(na, nb, NT_VALID)
    la, lb = len(W["nt"][i]), len(W["nt"][j])
    out = (float(aln.score), len(ra), ocols, oid, aa_ident, cov_a, cov_b, coverage_shorter(len(A), len(B), cov_a, cov_b),
           3 * ocols, nt_id, nt_ident,
           n_cod, s_sites, n_sites, s_d, n_d, p_s, p_n, d_s, d_n,
           float(naln.score), len(na), ncols, nid, nid / ncols if ncols else float("nan"),
           coverage_shorter(la, lb, nres_a / la, nres_b / lb))
    if return_codons:
        cod = [c for c in (W["codons"][i], W["codons"][j])]
        sel_a = cod[0][(np.cumsum(ga) - 1)[both]][keep]
        sel_b = cod[1][(np.cumsum(gb) - 1)[both]][keep]
        return out, sel_a.tobytes().decode(), sel_b.tobytes().decode()
    return out


def identity_check_strings(i: int, j: int):
    """Independent pure-Python recomputation (string based, no numpy) of aa_identity, nt_identity_codon and
    nt_identity_direct for one pair; used to cross-check the vectorised code."""
    def ident(r0, r1, valid):
        both = [k for k in range(len(r0)) if r0[k] != "-" and r1[k] != "-"]
        lo, hi = both[0], both[-1]
        same = sum(1 for k in range(lo, hi + 1) if r0[k] == r1[k] and r0[k] in valid)
        return same / (hi - lo + 1)

    def thread(row, nt):
        out, k = [], 0
        for ch in row:
            if ch == "-":
                out.append("---")
            else:
                out.append(nt[3 * k:3 * k + 3])
                k += 1
        return "".join(out)

    aln = _W["aa_al"].align(_W["aa"][i], _W["aa"][j])[0]
    r0, r1 = aln[0], aln[1]
    c0, c1 = thread(r0, _W["nt"][i]), thread(r1, _W["nt"][j])
    naln = _W["nt_al"].align(_W["nt"][i], _W["nt"][j])[0]
    return (ident(r0, r1, set(AA_IDENTICAL_LETTERS)), ident(c0, c1, set(NT_LETTERS)),
            ident(naln[0], naln[1], set(NT_LETTERS)))


def _rows_for(i: int):
    n = len(_W["aa"])
    return [measure_pair(i, j) for j in range(i + 1, n)]


# =========================================================================== #
# Small statistics helpers
# =========================================================================== #
def rank_average(x: np.ndarray) -> np.ndarray:
    """Ranks 1..n with ties averaged (as scipy.stats.rankdata(method='average'))."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    new = np.r_[True, xs[1:] != xs[:-1]]
    grp = np.cumsum(new) - 1
    starts = np.flatnonzero(new)
    ends = np.r_[starts[1:], len(x)]
    avg = (starts + ends - 1) / 2.0 + 1.0
    r = np.empty(len(x))
    r[order] = avg[grp]
    return r


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    m = np.isfinite(x) & np.isfinite(y)
    rx, ry = rank_average(x[m]), rank_average(y[m])
    return float(np.corrcoef(rx, ry)[0, 1])


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg (1995) adjusted p-values (q), monotone, capped at 1."""
    p = np.asarray(p, dtype=float)
    m = len(p)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * m / np.arange(1, m + 1)
    q_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(m)
    q[order] = np.minimum(q_sorted, 1.0)
    return q


def describe(x) -> dict:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if not x.size:
        return {"n": 0}
    return {"n": int(x.size), "mean": float(x.mean()), "median": float(np.median(x)), "q25": float(np.percentile(x, 25)),
            "q75": float(np.percentile(x, 75)), "min": float(x.min()), "max": float(x.max())}


# =========================================================================== #
# Inputs
# =========================================================================== #
def read_fasta(path: Path):
    recs = []
    for r in SeqIO.parse(str(path), "fasta"):
        desc = r.description[len(r.id):].strip()
        recs.append((r.id, desc, str(r.seq).upper()))
    return recs


def load_inputs(log):
    t = read_csv_table(IN_TSV)      # 2026-11-30: CSV, every value text
    # 2026-11-15 rerun: no fixed row count; the table must have one row per CSV member, in CSV order (asserted below)
    log.info("step-18 table: %d rows", len(t))
    # 2026-11-30: cluster file of config inputs.structure_clusters, read and checked as steps 09 / 18
    # 2026-12-02: by the shared loader (one row per protein); order = cluster number, then file order within a cluster
    csv_order = [(c["cluster"], m) for c in load_cluster_list(IN_CSV).clusters for m in c["members"]]
    assert [m for _, m in csv_order] == t["domain_id"].tolist(), "step-18 table is not in CSV member order"
    assert [c for c, _ in csv_order] == t["cluster_id"].astype(int).tolist()
    t["csv_pos"] = np.arange(len(t))
    excluded = t[t["status"] != "ok"].copy()
    ok = t[t["status"] == "ok"].copy().reset_index(drop=True)
    ok["cluster_id"] = ok["cluster_id"].astype(int)

    nt_recs, aa_recs = read_fasta(IN_NT), read_fasta(IN_AA)
    assert [r[0] for r in nt_recs] == ok["domain_id"].tolist(), "nt FASTA order != ok rows"
    assert [r[0] for r in aa_recs] == ok["domain_id"].tolist(), "aa FASTA order != ok rows"
    nt = {r[0]: r[2] for r in nt_recs}
    aa = {r[0]: r[2] for r in aa_recs}
    desc = {r[0]: r[1] for r in nt_recs}
    checks = {"len_nt_eq_3x_aa": 0, "translation_table11_eq_aa": 0, "header_cluster_matches_table": 0}
    for _, r in ok.iterrows():
        d = r["domain_id"]
        m = re.search(r"cluster=(\d+)", desc[d])
        assert m and int(m.group(1)) == r["cluster_id"], d
        checks["header_cluster_matches_table"] += 1
        assert len(nt[d]) == 3 * len(aa[d]), d
        checks["len_nt_eq_3x_aa"] += 1
        assert str(Seq(nt[d]).translate(table=GENETIC_CODE)) == aa[d], d
        checks["translation_table11_eq_aa"] += 1
        assert "*" not in aa[d], d
    amb_nt = {d: [(p, nt[d][p // 3 * 3:p // 3 * 3 + 3], aa[d][p // 3]) for p, ch in enumerate(nt[d]) if ch not in NT_LETTERS]
              for d in nt if set(nt[d]) - set(NT_LETTERS)}
    aa_x = {d: aa[d].count("X") for d in aa if "X" in aa[d]}
    log.info("ok domains %d; excluded %d (%s)", len(ok), len(excluded), ", ".join(excluded["domain_id"]))
    log.info("non-ACGT nucleotides: %s; X in translations: %s", amb_nt, aa_x)

    # figure / analysis order: clusters with >= 2 ok members by cluster id, then singletons; members in CSV order
    size = ok["cluster_id"].map(ok["cluster_id"].value_counts())
    ok["n_ok_in_cluster"] = size.astype(int)
    ok["multi"] = ok["n_ok_in_cluster"] >= 2
    ok = ok.sort_values(["multi", "cluster_id", "csv_pos"], ascending=[False, True, True], kind="mergesort")
    ok = ok.reset_index(drop=True)
    info = {"n_table_rows": len(t),     # 2026-11-15 rerun: counted, not hard-coded
            "checks": checks, "ambiguous_nt": {d: [list(x) for x in v] for d, v in amb_nt.items()},
            "x_in_translation": aa_x,
            "figure_order_equals_csv_order": bool((np.diff(ok["csv_pos"].to_numpy()) > 0).all())}
    return ok, excluded, nt, aa, desc, info


# =========================================================================== #
# Taxonomy
# =========================================================================== #
def taxonomy_codes(ok: pd.DataFrame):
    """Integer code per domain and rank (-1 = unknown). Placeholder species names count as unknown."""
    codes, placeholder = {}, []
    for r in TAX_RANKS:
        vals = ok[r].fillna("").astype(str).str.strip().tolist()
        if r == "species":
            new = []
            for d, v in zip(ok["domain_id"], vals):
                if v and PLACEHOLDER_SPECIES_RE.search(v):
                    placeholder.append((d, v))
                    v = ""
                new.append(v)
            vals = new
        uniq = {v: k for k, v in enumerate(sorted({v for v in vals if v}))}
        codes[r] = np.array([uniq[v] if v else -1 for v in vals], dtype=np.int64)
    return codes, placeholder


def pair_relations(codes, I, J):
    n = len(I)
    rel = np.full(n, -1, dtype=np.int64)
    for k, r in enumerate(TAX_RANKS):
        c = codes[r]
        m = (rel < 0) & (c[I] >= 0) & (c[I] == c[J])
        rel[m] = k
    ph = codes["phylum"]
    rest = rel < 0
    rel[rest & (ph[I] >= 0) & (ph[J] >= 0)] = len(TAX_RANKS)          # different_phylum
    rel[rel < 0] = len(TAX_RANKS) + 1                                  # unresolved
    known_diff = {r: (codes[r][I] >= 0) & (codes[r][J] >= 0) & (codes[r][I] != codes[r][J]) for r in KNOWN_DIFF_RANKS}
    return np.array(REL_CATS, dtype=object)[rel], known_diff


# =========================================================================== #
# Permutation machinery
# =========================================================================== #
class PermStats:
    """Mean-difference statistics (within - between) over pair strata, and nearest-neighbour hit fractions, for a
    labelling of the domains. Within sums are taken over the (few) within-cluster pairs; between = total - within."""

    def __init__(self, I, J, measures: dict, strata: dict, nn_sets: dict, n_domains: int):
        self.I, self.J = I, J
        self.measures, self.n = measures, n_domains
        self.masks, self.tot_n, self.tot_sum = {}, {}, {}
        for m, x in measures.items():
            valid = np.isfinite(x)
            for s, mask in strata.items():
                mk = mask & valid
                self.masks[(m, s)] = mk
                self.tot_n[(m, s)] = int(mk.sum())
                self.tot_sum[(m, s)] = float(x[mk].sum())
        self.nn_sets = nn_sets

    def keys(self):
        return ([("mean_diff", m, s) for (m, s) in self.masks] + [("n_within", m, s) for (m, s) in self.masks]
                + [("nn", v, "") for v in self.nn_sets])

    def compute(self, lab: np.ndarray, sizes: np.ndarray, detail: bool = False):
        same = lab[self.I] == lab[self.J]
        w = np.flatnonzero(same)
        out, det = {}, {}
        for (m, s), mk in self.masks.items():
            x = self.measures[m]
            mw = mk[w]
            n_w = int(mw.sum())
            n_b = self.tot_n[(m, s)] - n_w
            out[("n_within", m, s)] = float(n_w)
            if n_w == 0 or n_b == 0:
                out[("mean_diff", m, s)] = float("nan")
                if detail:
                    det[(m, s)] = (n_w, n_b, float("nan"), float("nan"))
                continue
            sum_w = float(x[w][mw].sum())
            mean_w = sum_w / n_w
            mean_b = (self.tot_sum[(m, s)] - sum_w) / n_b
            out[("mean_diff", m, s)] = mean_w - mean_b
            if detail:
                det[(m, s)] = (n_w, n_b, mean_w, mean_b)
        multi = sizes[lab] >= 2
        for v, (d_arr, n_arr) in self.nn_sets.items():
            hit_pair = lab[d_arr] == lab[n_arr]
            hit = np.zeros(self.n, dtype=bool)
            hit[d_arr[hit_pair]] = True
            out[("nn", v, "")] = float((hit & multi).sum() / multi.sum())
            if detail:
                det[("nn", v)] = (int((hit & multi).sum()), int(multi.sum()))
        return (out, det) if detail else out


# =========================================================================== #
# FASTA / table writers (deterministic)
# =========================================================================== #
def fasta_text(records) -> str:
    lines = []
    for rid, desc, seq in records:
        lines.append(f">{rid} {desc}".rstrip())
        lines.extend(seq[k:k + FASTA_WIDTH] for k in range(0, len(seq), FASTA_WIDTH))
    return "\n".join(lines) + "\n"


def write_text(path: Path, text: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def df_to_tsv_text(df: pd.DataFrame) -> str:
    return df.to_csv(sep="\t", index=False, float_format="%.6f", na_rep="", lineterminator="\n")


def df_as_text(df: pd.DataFrame) -> pd.DataFrame:
    """2026-11-30: every value as text for a result CSV, as the former TSV writer formatted it: floats with 6 decimals
    (%.6f), missing values (NaN, None, <NA>) empty, booleans True/False, integers as integers."""
    out = {}
    for c in df.columns:
        s = df[c]
        if pd.api.types.is_float_dtype(s):
            out[c] = [("" if not np.isfinite(v) else f"{v:.6f}") for v in s.to_numpy(dtype=float)]
        else:
            out[c] = ["" if (v is None or (isinstance(v, float) and not np.isfinite(v)) or v is pd.NA) else
                      (f"{v:.6f}" if isinstance(v, float) else str(v)) for v in s.tolist()]
    return pd.DataFrame(out, columns=list(df.columns), dtype=str)


def write_table(path: Path, df: pd.DataFrame):
    """2026-11-30: ONE CSV per result table (lib.common.write_csv: UTF-8 with BOM, CRLF, minimal quoting); was a TSV
    (the pairs table a gzip TSV). Same value formatting as before (df_as_text)."""
    write_csv(df_as_text(df), path)


def write_matrix(path: Path, ids, mat: np.ndarray):
    lines = ["domain_id\t" + "\t".join(ids)]
    for k, d in enumerate(ids):
        vals = ["" if not np.isfinite(v) else f"{v:.6f}" for v in mat[k]]
        lines.append(d + "\t" + "\t".join(vals))
    write_text(path, "\n".join(lines) + "\n")


# =========================================================================== #
# Per-cluster MSAs (MUSCLE)
# =========================================================================== #
def parse_afa(path: Path) -> dict:
    out, cur = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]
            out[cur] = []
        elif cur is not None:
            out[cur].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def cluster_msas(ok, aa, nt, desc, log):
    MUSCLE_WORK.mkdir(parents=True, exist_ok=True)
    OUT_MSA_DIR.mkdir(parents=True, exist_ok=True)
    groups = [(cid, g["domain_id"].tolist()) for cid, g in ok[ok["multi"]].groupby("cluster_id", sort=True)]

    def one(cid, members):
        fin = MUSCLE_WORK / f"cluster_{cid:03d}_in.fasta"
        fout = MUSCLE_WORK / f"cluster_{cid:03d}_muscle.afa"
        write_text(fin, fasta_text([(d, "", aa[d]) for d in members]))
        if fout.exists():
            fout.unlink()
        run_tool("muscle", ["-align", fin, "-output", fout, "-threads", 1], step=STEP)
        aln = parse_afa(fout)
        assert set(aln) == set(members), (cid, set(aln) ^ set(members))
        width = {len(v) for v in aln.values()}
        assert len(width) == 1, (cid, width)
        aa_recs, cod_recs = [], []
        for d in members:
            row = aln[d]
            assert row.replace("-", "") == aa[d], (cid, d, "MUSCLE changed the sequence")
            codons = [nt[d][k:k + 3] for k in range(0, len(nt[d]), 3)]
            it = iter(codons)
            cod = "".join("---" if ch == "-" else next(it) for ch in row)
            assert next(it, None) is None
            assert cod.replace("-", "") == nt[d], (cid, d, "back-translation does not give back the input nt")
            assert len(cod) == 3 * len(row)
            aa_recs.append((d, desc[d], row))
            cod_recs.append((d, desc[d], cod))
        p_aa = OUT_MSA_DIR / f"cluster_{cid:03d}_aa.fasta"
        p_cod = OUT_MSA_DIR / f"cluster_{cid:03d}_codon.fasta"
        write_text(p_aa, fasta_text(aa_recs))
        write_text(p_cod, fasta_text(cod_recs))
        return {"cluster_id": cid, "n_seqs": len(members), "aa_columns": width.pop(), "aa": p_aa, "codon": p_cod}

    with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
        res = list(ex.map(lambda g: one(*g), groups))
    log.info("MUSCLE: %d cluster alignments written (back-translation verified for every sequence)", len(res))
    return res


# =========================================================================== #
# Figures
# =========================================================================== #
def pick_font(log):
    for fam in FONT_PREFERENCE:
        try:
            return fam, fm.findfont(fm.FontProperties(family=fam), fallback_to_default=False)
        except ValueError:
            log.warning("font %s not available", fam)
    raise RuntimeError(f"none of {FONT_PREFERENCE} available")


def mm_axes(fig, W, H, left, bottom, width, height):
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


def style_axes(ax, grid_axis="y"):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(AXIS_PT)
        ax.spines[side].set_color(INK2)
    ax.tick_params(axis="both", which="major", direction="out", length=3.0, width=AXIS_PT, color=INK2,
                   labelsize=PT_TICK, labelcolor=INK, pad=2.5)
    ax.tick_params(axis="both", which="minor", direction="out", length=1.8, width=AXIS_PT, color=INK2)
    if grid_axis:
        ax.set_axisbelow(True)
        ax.grid(True, axis=grid_axis, color=GRID, linewidth=GRID_PT, zorder=0)


PCT = FuncFormatter(lambda v, _: f"{v:.0f}")


def read_pdf_facts(path):
    raw = path.read_bytes()
    mb = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", raw)
    return {"pdf_width_pt": float(mb.group(1)), "pdf_height_pt": float(mb.group(2)),
            "pdf_type3_fonts": len(re.findall(rb"/Type3\b", raw)),
            "pdf_truetype_fontfile2": len(re.findall(rb"/FontFile2\b", raw)),
            "pdf_basefonts": sorted({b.decode() for b in re.findall(rb"/BaseFont\s*/([A-Za-z0-9+_-]+)", raw)})}


def read_png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    return struct.unpack(">II", head[16:24])


def save_figure(fig, base: str, w_mm: float, h_mm: float) -> dict:
    """2026-11-30: SVG (live text) + PNG (600 dpi) only, as lib.figure_kit.save_outputs (USER 2026-11-24: no PDF);
    checked with lib.figure_kit.svg_facts / png_facts (page size, pixel size, dpi, live text)."""
    out = {ext: OUT_FIG_DIR / f"{base}.{ext}" for ext in ("png", "svg")}
    stale = OUT_FIG_DIR / f"{base}.pdf"
    if stale.exists():
        stale.unlink()
    fig.savefig(out["svg"], format="svg", dpi=DPI, metadata={"Date": None, "Title": base})
    px_w, px_h = round(w_mm / 25.4 * DPI), round(h_mm / 25.4 * DPI)
    fig.set_size_inches((px_w + 0.01) / DPI, (px_h + 0.01) / DPI)
    fig.savefig(out["png"], format="png", dpi=DPI)
    plt.close(fig)
    svg, png = svg_facts(out["svg"]), png_facts(out["png"])
    svg_text = out["svg"].read_text(encoding="utf-8")
    W, H = w_mm / 25.4 * 72, h_mm / 25.4 * 72
    ver = {**svg, **png, "svg_text_elements": svg_text.count("<text"),
           "expected_page_size_pt": [round(W, 1), round(H, 1)], "expected_png_size_px": [px_w, px_h]}
    assert abs(svg["svg_width_pt"] - W) < 0.1 and abs(svg["svg_height_pt"] - H) < 0.1, ver
    assert png["png_width_px"] == px_w and png["png_height_px"] == px_h and png["png_dpi"] == DPI, ver
    assert ver["svg_text_elements"] > 0, ver
    return {"files": out, "verification": ver}


def seq_cmap(colors, name):
    return LinearSegmentedColormap.from_list(name, colors, N=256)


def fig_heatmap(mat, cov, ok, blocks, label_blocks, singleton_span, base, cbar_label, W):
    """Square heatmap of an identity matrix (fractions) in figure order."""
    n = len(ok)
    S, L, B, T = 150.0, 26.0, 20.0, 6.0
    H = B + S + T
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, B, S, S)
    show = mat * 100.0
    masked = ~np.isfinite(show) | (cov < MIN_COVERAGE_SHORTER)
    img = np.ma.array(np.where(np.isfinite(show), show, 0.0), mask=masked)
    cmap = seq_cmap(SEQ_BLUE, "seq_blue").with_extremes(bad=MASK_GRAY)
    im = ax.imshow(img, cmap=cmap, norm=PowerNorm(gamma=HEATMAP_GAMMA, vmin=0, vmax=100), interpolation="nearest",
                   aspect="equal", origin="upper", extent=(-0.5, n - 0.5, n - 0.5, -0.5))
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_linewidth(AXIS_PT)
        ax.spines[s].set_color(INK2)
    ax.set_xticks([])
    ax.set_yticks([])
    # cluster boundaries (multi-member clusters) and the start of the singleton block
    edges = sorted({p for (_, s, e) in blocks for p in (s, e) if 0 < p < n})
    for pos in edges:
        ax.axhline(pos - 0.5, color=INK2, linewidth=0.2, zorder=3)
        ax.axvline(pos - 0.5, color=INK2, linewidth=0.2, zorder=3)
    # staggered labels of clusters with >= 5 members (two tiers so neighbouring small clusters do not collide)
    trx = blended_transform_factory(ax.transData, ax.transAxes)
    try_ = blended_transform_factory(ax.transAxes, ax.transData)
    line = dict(arrowstyle="-", color=INK2, lw=0.4, shrinkA=0, shrinkB=0)
    for k, (lab, s, e) in enumerate(label_blocks):
        c = (s + e - 1) / 2.0
        off = 3.0 if k % 2 == 0 else 13.0
        ax.annotate(lab, xy=(c, 0), xycoords=trx, xytext=(0, -off), textcoords="offset points", ha="center",
                    va="top", fontsize=PT_TICK, color=INK, annotation_clip=False, arrowprops=line)
        ax.annotate(lab, xy=(0, c), xycoords=try_, xytext=(-off, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=PT_TICK, color=INK, annotation_clip=False, arrowprops=line)
    s0, e0 = singleton_span
    if e0 > s0:
        c = (s0 + e0 - 1) / 2.0
        ax.annotate("singletons", xy=(c, 0), xycoords=trx, xytext=(0, -3.0), textcoords="offset points", ha="center",
                    va="top", fontsize=PT_TICK, color=INK, annotation_clip=False)
        ax.annotate("singletons", xy=(0, c), xycoords=try_, xytext=(-3.0, 0), textcoords="offset points", ha="right",
                    va="center", rotation=90, fontsize=PT_TICK, color=INK, annotation_clip=False)
    fig.text((L + S / 2) / W, 4.0 / H, "Domains ordered by structural cluster", ha="center", va="center",
             fontsize=PT_LABEL, color=INK)
    fig.text(6.0 / W, (B + S / 2) / H, "Domains ordered by structural cluster", ha="center", va="center",
             rotation=90, fontsize=PT_LABEL, color=INK)
    # colour bar and the 'not shown' key
    cx = L + S + 5.0
    cax = mm_axes(fig, W, H, cx, B + S - 90.0, 3.5, 90.0)
    cb = fig.colorbar(im, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.set_ticks(HEATMAP_TICKS)
    cb.ax.minorticks_off()
    cb.ax.yaxis.set_major_formatter(PCT)
    cb.ax.tick_params(labelsize=PT_TICK, width=AXIS_PT, length=2.5, color=INK2, labelcolor=INK)
    cb.set_label(cbar_label, fontsize=PT_LABEL, color=INK, labelpad=4)
    kax = mm_axes(fig, W, H, cx, B + S - 118.0, 3.5, 3.5)
    kax.add_patch(plt.Rectangle((0, 0), 1, 1, facecolor=MASK_GRAY, edgecolor=INK2, linewidth=AXIS_PT * 0.6))
    kax.set_xlim(0, 1)
    kax.set_ylim(0, 1)
    kax.axis("off")
    fig.text((cx + 5.0) / W, (B + S - 116.25) / H,
             f"not shown:\nself, or overlap\n< {MIN_COVERAGE_SHORTER:.0%} of the\nshorter domain",
             ha="left", va="center", fontsize=PT_NOTE, color=INK2, linespacing=1.15)
    return fig, H


def fig_relation_boxes(pairs, rel_rows, base, W):
    """Within vs between distributions of nt_identity_codon per taxonomic relation category."""
    H = 93.0
    L, R, Bm, Tm = 20.0, 4.0, 14.0, 10.0
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, Bm, W - L - R, H - Bm - Tm)
    style_axes(ax, "y")
    cats = [c for c in REL_CATS if (pairs["tax_relation"] == c).any()]
    y = pairs["nt_identity_codon"].to_numpy() * 100.0
    rel = pairs["tax_relation"].to_numpy()
    same = pairs["same_cluster"].to_numpy()
    rng = np.random.default_rng(SEED)
    dx, bw = 0.2, 0.32
    trx = blended_transform_factory(ax.transData, ax.transAxes)
    for k, c in enumerate(cats):
        for side, msk, col, dark in ((-1, same, WITHIN, WITHIN_DARK), (1, ~same, BETWEEN, BETWEEN_DARK)):
            sel = (rel == c) & msk & np.isfinite(y)
            vals = y[sel]
            x0 = k + side * dx
            if vals.size:
                jit = rng.uniform(-bw * 0.42, bw * 0.42, vals.size)
                if side < 0:
                    ax.scatter(x0 + jit, vals, s=1.6, color=col, alpha=0.55, linewidths=0, zorder=2, rasterized=True)
                else:
                    ax.scatter(x0 + jit, vals, s=0.6, color=col, alpha=0.2, linewidths=0, zorder=2, rasterized=True)
                bp = ax.boxplot([vals], positions=[x0], widths=bw, showfliers=False, patch_artist=True,
                                whis=1.5, manage_ticks=False, zorder=3)
                for b in bp["boxes"]:
                    b.set(facecolor="none", edgecolor=dark, linewidth=0.8)
                for part in ("whiskers", "caps"):
                    for ln in bp[part]:
                        ln.set(color=dark, linewidth=0.7)
                for ln in bp["medians"]:
                    ln.set(color=INK, linewidth=1.1)
            ax.text(x0, -0.035, f"{vals.size:,}", transform=trx, ha="center", va="top", fontsize=PT_NOTE - 1,
                    color=INK2)
        row = rel_rows.get(c)
        if row is not None and row["tested"]:
            ptxt = f"p = {row['p_value']:.2g}"
        else:
            ptxt = "not tested"
        ax.text(k, 104.0, ptxt, ha="center", va="bottom", fontsize=PT_NOTE, color=INK2)
    ax.text(-0.012, -0.035, "n", transform=ax.transAxes, ha="right", va="top", fontsize=PT_NOTE - 1, color=INK2)
    ax.set_xlim(-0.6, len(cats) - 0.4)
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.yaxis.set_major_formatter(PCT)
    ax.spines["left"].set_bounds(0, 100)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([c.replace("_", " ") for c in cats], fontsize=PT_TICK)
    ax.tick_params(axis="x", length=0, pad=14)
    ax.set_ylabel("Codon-guided nucleotide identity (%)", fontsize=PT_LABEL, color=INK, labelpad=4)
    ax.set_xlabel("Taxonomic relation of the two host organisms (deepest shared known rank)", fontsize=PT_LABEL,
                  color=INK, labelpad=4)
    handles = [Patch(facecolor="none", edgecolor=WITHIN_DARK, linewidth=0.8, label="Within cluster"),
               Patch(facecolor="none", edgecolor=BETWEEN_DARK, linewidth=0.8, label="Between clusters")]
    leg = fig.legend(handles=handles, loc="upper right", bbox_to_anchor=((W - R) / W, (H - 1.5) / H), ncol=2,
                     frameon=False, fontsize=PT_NOTE, handlelength=1.2, columnspacing=1.5)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


def fig_nt_vs_aa(pairs, base, W):
    H = 128.0
    S, L, Bm = 105.0, 22.0, 17.0
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, Bm, S, S)
    style_axes(ax, None)
    same = pairs["same_cluster"].to_numpy()
    x = pairs["aa_identity"].to_numpy() * 100
    y = pairs["nt_identity_codon"].to_numpy() * 100
    ok = np.isfinite(x) & np.isfinite(y)
    xb, yb = x[ok & ~same], y[ok & ~same]
    xw, yw = x[ok & same], y[ok & same]
    hb = ax.hexbin(xb, yb, gridsize=60, extent=(0, 100, 0, 100), mincnt=1, norm=LogNorm(),
                   cmap=seq_cmap(SEQ_GRAY, "seq_gray"), linewidths=0, zorder=1, rasterized=True)
    ax.plot([0, 100], [0, 100], color=INK2, linewidth=REF_PT, linestyle=(0, (4, 2.5)), zorder=2)
    ax.scatter(xw, yw, s=5, color=WITHIN, alpha=0.75, edgecolors="white", linewidths=0.2, zorder=3)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(MultipleLocator(20))
        a.set_minor_locator(MultipleLocator(10))
        a.set_major_formatter(PCT)
    ax.set_xlabel("Amino-acid identity (%)", fontsize=PT_LABEL, color=INK, labelpad=3)
    ax.set_ylabel("Codon-guided nucleotide identity (%)", fontsize=PT_LABEL, color=INK, labelpad=4)
    cx = L + S + 8.0
    cax = mm_axes(fig, W, H, cx, Bm, 3.5, 50.0)
    cb = fig.colorbar(hb, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(labelsize=PT_TICK, width=AXIS_PT, length=2.5, color=INK2, labelcolor=INK, which="both")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cb.set_label("Between-cluster pairs per hexagon", fontsize=PT_LABEL, color=INK, labelpad=4)
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=3.2, markerfacecolor=WITHIN,
                      markeredgecolor="white", markeredgewidth=0.2, label=f"Within-cluster pairs (n = {xw.size:,})"),
               Patch(facecolor=SEQ_GRAY[3], edgecolor="none", label=f"Between-cluster pairs (n = {xb.size:,}),\ndensity"),
               Line2D([], [], color=INK2, linewidth=REF_PT, linestyle=(0, (4, 2.5)), label="y = x")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(cx / W, (Bm + S) / H), frameon=False,
                     fontsize=PT_NOTE, handlelength=1.6, borderaxespad=0, labelspacing=0.9)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


def fig_cluster_dots(summary, between_median, base, W):
    rows = summary.sort_values("cluster_id").reset_index(drop=True)
    n = len(rows)
    row_mm = 3.3
    L, R, Bm, Tm = 26.0, 62.0, 16.0, 4.0
    H = Bm + Tm + row_mm * (n + 0.6)
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, Bm, W - L - R, H - Bm - Tm)
    style_axes(ax, "x")
    ypos = np.arange(n)
    for k, r in rows.iterrows():
        ax.plot([r["nt_codon_min"] * 100, r["nt_codon_max"] * 100], [k, k], color=WITHIN, linewidth=1.0,
                solid_capstyle="butt", zorder=2, clip_on=False)
        sig = bool(r["significant_bh"])
        ax.plot([r["nt_codon_median"] * 100], [k], marker="o", markersize=4.2, linestyle="none", zorder=3, clip_on=False,
                markerfacecolor=WITHIN if sig else "white", markeredgecolor=WITHIN_DARK, markeredgewidth=0.8)
    ax.axvline(between_median * 100, color=INK2, linewidth=REF_PT, linestyle=(0, (4, 2.5)), zorder=1)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{int(r.cluster_id)} (n = {int(r.n_members_ok)})" for r in rows.itertuples()],
                       fontsize=PT_TICK)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, 100)
    ax.xaxis.set_major_locator(MultipleLocator(20))
    ax.xaxis.set_minor_locator(MultipleLocator(10))
    ax.xaxis.set_major_formatter(PCT)
    ax.set_xlabel("Within-cluster codon-guided nucleotide identity (%)", fontsize=PT_LABEL, color=INK, labelpad=3)
    fig.text(3.0 / W, (Bm + (H - Bm - Tm) / 2) / H, "Structural cluster (number of domains)", rotation=90,
             ha="center", va="center", fontsize=PT_LABEL, color=INK)
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=4.2, markerfacecolor=WITHIN,
                      markeredgecolor=WITHIN_DARK, markeredgewidth=0.8,
                      label=f"Median, BH q < {BH_ALPHA:g}"),
               Line2D([], [], marker="o", linestyle="none", markersize=4.2, markerfacecolor="white",
                      markeredgecolor=WITHIN_DARK, markeredgewidth=0.8, label=f"Median, BH q ≥ {BH_ALPHA:g}"),
               Line2D([], [], color=WITHIN, linewidth=1.0, label="Range (min–max)"),
               Line2D([], [], color=INK2, linewidth=REF_PT, linestyle=(0, (4, 2.5)),
                      label=f"Median of all between-\ncluster pairs ({between_median * 100:.1f}%)")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=((W - R + 4.0) / W, (H - Tm) / H),
                     frameon=False, fontsize=PT_NOTE, handlelength=1.6, borderaxespad=0, labelspacing=0.9)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


def fig_ds_hist(ds_def, n_sat, n_nocod, n_within, base, W):
    H = 92.0
    L, R, Bm, Tm = 20.0, 6.0, 15.0, 4.0
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, Bm, W - L - R, H - Bm - Tm)
    style_axes(ax, "y")
    bw = 0.05
    top = max(0.5, float(np.ceil(ds_def.max() / bw) * bw)) if ds_def.size else 1.0
    edges = np.arange(0, top + bw / 2, bw)
    counts, _ = np.histogram(ds_def, bins=edges)
    gap = (0.4 / 72 * 25.4) / (W - L - R) * (top + bw)     # 0.4-pt white gap between adjacent bars (as 12b)
    ax.bar(edges[:-1] + gap / 2, counts, width=bw - gap, align="edge", color=WITHIN, linewidth=0, zorder=2)
    med = float(np.median(ds_def)) if ds_def.size else float("nan")
    ax.axvline(med, color=INK2, linewidth=REF_PT, linestyle=(0, (1, 2)), zorder=3)
    ymax = counts.max() * 1.25 if counts.size else 1
    ax.set_ylim(0, ymax)
    ax.set_xlim(0, top + bw)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v)):,}"))
    ax.set_xlabel("Synonymous divergence dS (Nei–Gojobori, Jukes–Cantor corrected)", fontsize=PT_LABEL, color=INK,
                  labelpad=3)
    ax.set_ylabel("Within-cluster domain pairs", fontsize=PT_LABEL, color=INK, labelpad=4)
    ax.text(med + 0.01 * top, ymax * 0.97, f"median {med:.2f}", ha="left", va="top", fontsize=PT_NOTE, color=INK2)
    note = (f"Not shown: {n_sat:,} of {n_within:,} within-cluster pairs with pS ≥ 0.75\n"
            f"(dS undefined, saturated)")
    if n_nocod:
        note += f"; {n_nocod:,} pairs without a comparable codon"
    ax.text(0.99, 0.97, note, transform=ax.transAxes, ha="right", va="top", fontsize=PT_NOTE, color=INK2,
            linespacing=1.3)
    handles = [Patch(facecolor=WITHIN, edgecolor="none", label=f"Within-cluster pairs with defined dS (n = {ds_def.size:,})"),
               Line2D([], [], color=INK2, linewidth=REF_PT, linestyle=(0, (1, 2)), label="Median")]
    leg = ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.99, 0.80), frameon=False, fontsize=PT_NOTE,
                    handlelength=1.6, borderaxespad=0)
    for t in leg.get_texts():
        t.set_color(INK)
    return fig, H


# =========================================================================== #
# Main
# =========================================================================== #
def main():
    warnings.simplefilter("ignore", category=UserWarning)
    log = get_logger(STEP)
    t0 = time.time()
    cfg = load_config()
    fig_width = float(cfg["figures"]["supp_width_mm"])
    for d in (OUT_MATRIX_DIR, OUT_MSA_DIR, OUT_FIG_DIR, WORK):
        d.mkdir(parents=True, exist_ok=True)

    ok, excluded, nt_d, aa_d, desc, in_info = load_inputs(log)
    ids = ok["domain_id"].tolist()
    n = len(ids)
    aa_list = [aa_d[d] for d in ids]
    nt_list = [nt_d[d] for d in ids]
    cl = ok["cluster_id"].to_numpy()
    I, J = np.triu_indices(n, 1)
    n_pairs = len(I)
    assert n_pairs == n * (n - 1) // 2
    log.info("%d domains, %d pairs; workers %d", n, n_pairs, N_WORKERS)

    # ---------------- A. pairwise measures (parallel, ordered) ----------------
    t1 = time.time()
    rows = []
    ctx = mp.get_context("spawn")
    with ctx.Pool(N_WORKERS, initializer=_init_worker, initargs=(aa_list, nt_list)) as pool:
        for k, res in enumerate(pool.imap(_rows_for, range(n - 1), chunksize=1)):
            rows.extend(res)
            if (k + 1) % 50 == 0:
                log.info("  pairs: rows %d/%d done (%.0f s)", k + 1, n - 1, time.time() - t1)
    assert len(rows) == n_pairs
    res = pd.DataFrame(rows, columns=PAIR_COLUMNS)
    pair_seconds = round(time.time() - t1, 1)
    log.info("pairwise measures done in %.0f s", pair_seconds)

    # taxonomy and pair table
    codes, placeholder = taxonomy_codes(ok)
    rel, known_diff = pair_relations(codes, I, J)
    pairs = pd.DataFrame({
        "domain_id_1": np.array(ids, dtype=object)[I], "domain_id_2": np.array(ids, dtype=object)[J],
        "cluster_id_1": cl[I], "cluster_id_2": cl[J], "same_cluster": cl[I] == cl[J], "tax_relation": rel,
        "aa_len_1": np.array([len(s) for s in aa_list])[I], "aa_len_2": np.array([len(s) for s in aa_list])[J],
    })
    pairs = pd.concat([pairs, res], axis=1)
    pairs.insert(pairs.columns.get_loc("aa_coverage_shorter") + 1, "low_overlap",
                 pairs["aa_coverage_shorter"] < MIN_COVERAGE_SHORTER)
    pairs.insert(pairs.columns.get_loc("nt_direct_score"), "nt_len_1", 3 * pairs["aa_len_1"])
    pairs.insert(pairs.columns.get_loc("nt_direct_score"), "nt_len_2", 3 * pairs["aa_len_2"])
    pairs["ng86_dS_saturated"] = pairs["ng86_pS"] >= 0.75
    pairs["ng86_dN_saturated"] = pairs["ng86_pN"] >= 0.75
    pairs["ng86_saturated"] = pairs["ng86_dS_saturated"] | pairs["ng86_dN_saturated"]
    for r in KNOWN_DIFF_RANKS:
        pairs[f"{r}_known_different"] = known_diff[r]
    same = pairs["same_cluster"].to_numpy()
    # 2026-11-30: pairs whose optimal end-gap-free alignment has NO overlap (no column with a residue in both domains;
    # the 2026-11-15 run had none, and this was an assertion). Identity is then undefined (NaN; not 0): such pairs are
    # left out of every identity mean / median / nearest-neighbour choice (all statistics use finite values only) and
    # counted here. Checked: identity is NaN exactly when the overlap has 0 columns, for each measure.
    no_overlap = {}
    for col, ocol in (("aa_identity", "aa_overlap_cols"), ("nt_identity_codon", "aa_overlap_cols"),
                      ("nt_identity_direct", "nt_direct_overlap_cols")):
        na_ = pairs[col].isna().to_numpy()
        assert (na_ == (pairs[ocol].to_numpy() == 0)).all(), f"{col}: NaN is not the same as an empty overlap"
        no_overlap[col] = {"n_pairs": int(na_.sum()), "n_within": int((na_ & same).sum()),
                           "pairs": [f"{a}|{b}" for a, b in zip(pairs.loc[na_, "domain_id_1"],
                                                               pairs.loc[na_, "domain_id_2"])][:50]}
    log.info("pairs without any overlap (identity undefined, left out of identity statistics): %s",
             {k: (v["n_pairs"], v["n_within"]) for k, v in no_overlap.items()})

    # ---------------- NG86 validation against Biopython ----------------
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from Bio.codonalign.codonseq import CodonSeq, _count_diff_NG86, _count_site_NG86, cal_dn_ds
    codons, s_site, n_site, sd_t, nd_t = ng86_tables()
    table11 = CodonTable.unambiguous_dna_by_id[GENETIC_CODE]
    sense = [c for c in codons if c not in table11.stop_codons]
    max_site = max_diff = 0.0
    for c in sense:
        s_b, n_b = _count_site_NG86([c], codon_table=table11, k=NG86_K)
        ci = codons.index(c)
        max_site = max(max_site, abs(s_b - s_site[ci]), abs(n_b - n_site[ci]))
    for c1 in sense:
        for c2 in sense:
            s_b, n_b = _count_diff_NG86(c1, c2, codon_table=table11)
            i1, i2 = codons.index(c1), codons.index(c2)
            max_diff = max(max_diff, abs(s_b - sd_t[i1, i2]), abs(n_b - nd_t[i1, i2]))
    assert max_site < 1e-12 and max_diff < 1e-12, (max_site, max_diff)
    _init_worker(aa_list, nt_list)          # main-process copy of the worker state for re-measuring pairs
    vrng = np.random.default_rng(SEED)
    # 2026-11-30: drawn among pairs whose three identities are defined (the string check needs an overlap)
    defined = pairs[["aa_identity", "nt_identity_codon", "nt_identity_direct"]].notna().all(axis=1).to_numpy()
    pick_w = vrng.choice(np.flatnonzero(same & defined), 20, replace=False)
    pick_b30 = vrng.choice(np.flatnonzero(~same & defined & (pairs["aa_identity"].to_numpy() >= 0.30)), 20,
                           replace=False)
    pick_b = vrng.choice(np.flatnonzero(~same & defined), 10, replace=False)
    val_rows, max_err, n_val_defined, max_id_err = [], 0.0, {"dS": 0, "dN": 0}, 0.0
    for p in np.r_[pick_w, pick_b30, pick_b]:
        chk = identity_check_strings(int(I[p]), int(J[p]))
        for v, col in zip(chk, ("aa_identity", "nt_identity_codon", "nt_identity_direct")):
            max_id_err = max(max_id_err, abs(v - pairs.at[p, col]))
        out, s1, s2 = measure_pair(int(I[p]), int(J[p]), return_codons=True)
        assert out == tuple(res.iloc[p].tolist()) or np.allclose(np.array(out, float), res.iloc[p].to_numpy(float),
                                                                 equal_nan=True)
        dn_b, ds_b = cal_dn_ds(CodonSeq(s1), CodonSeq(s2), method="NG86", codon_table=table11, k=NG86_K)
        ds_m, dn_m = pairs.at[p, "ng86_dS"], pairs.at[p, "ng86_dN"]
        for name, b, m in (("dS", ds_b, ds_m), ("dN", dn_b, dn_m)):
            if b == -1:
                assert not np.isfinite(m), (p, name, b, m)
            else:
                assert np.isfinite(m), (p, name, b, m)
                max_err = max(max_err, abs(b - m))
                n_val_defined[name] += 1
        val_rows.append(int(p))
    assert max_err < 1e-9, max_err
    assert max_id_err < 1e-12, max_id_err
    ng86_validation = {"identity_recomputed_pure_python_max_abs_diff": max_id_err,"per_codon_sites_max_abs_diff": max_site, "per_codon_pair_differences_max_abs_diff": max_diff,
                       "n_sense_codons": len(sense), "n_pairs_end_to_end": len(val_rows),
                       "pairs_drawn": "20 within-cluster, 20 between-cluster with aa_identity >= 0.30, 10 between-cluster",
                       "n_defined_compared": n_val_defined, "max_abs_diff_dN_dS": max_err,
                       "saturated_agree": "Biopython returns -1 exactly where this script returns NaN (pS or pN >= 0.75)"}
    log.info("NG86 validation vs Biopython cal_dn_ds: %s", ng86_validation)

    # ---------------- summaries ----------------
    meas = {"nt_identity_codon": pairs["nt_identity_codon"].to_numpy(),
            "aa_identity": pairs["aa_identity"].to_numpy(),
            "nt_identity_direct": pairs["nt_identity_direct"].to_numpy()}
    rho_all = spearman(meas["nt_identity_direct"], meas["nt_identity_codon"])
    rho_w = spearman(meas["nt_identity_direct"][same], meas["nt_identity_codon"][same])
    rho_b = spearman(meas["nt_identity_direct"][~same], meas["nt_identity_codon"][~same])
    diff_dc = meas["nt_identity_direct"] - meas["nt_identity_codon"]
    sub_rho = {}
    for name, msk in (("aa_identity>=0.30", meas["aa_identity"] >= 0.30), ("aa_identity<0.30", meas["aa_identity"] < 0.30),
                      ("nt_identity_codon>=0.50", meas["nt_identity_codon"] >= 0.50),
                      ("aa_coverage_shorter>=0.5", pairs["aa_coverage_shorter"].to_numpy() >= MIN_COVERAGE_SHORTER)):
        sub_rho[name] = {"n_pairs": int(msk.sum()),
                         "spearman": spearman(meas["nt_identity_direct"][msk], meas["nt_identity_codon"][msk])}
    agreement = {"spearman_all_pairs": rho_all, "spearman_within": rho_w, "spearman_between": rho_b,
                 "spearman_subsets": sub_rho,
                 "nt_identity_direct_within": describe(meas["nt_identity_direct"][same]),
                 "nt_identity_direct_between": describe(meas["nt_identity_direct"][~same]),
                 "direct_minus_codon": describe(diff_dc), "direct_minus_codon_within": describe(diff_dc[same]),
                 "implementation": "numpy average ranks + Pearson (scipy not installed)"}
    log.info("direct vs codon nt identity: Spearman rho all %.4f, within %.4f, between %.4f", rho_all, rho_w, rho_b)
    low = pairs["low_overlap"].to_numpy()
    overlap_info = {"n_low_overlap_pairs": int(low.sum()), "n_low_overlap_within": int((low & same).sum()),
                    "n_low_overlap_between": int((low & ~same).sum()),
                    "aa_coverage_shorter_within": describe(pairs.loc[same, "aa_coverage_shorter"]),
                    "aa_coverage_shorter_between": describe(pairs.loc[~same, "aa_coverage_shorter"]),
                    "aa_overlap_cols_low_overlap_pairs": describe(pairs.loc[low, "aa_overlap_cols"]),
                    "nt_identity_codon_low_overlap_pairs": describe(pairs.loc[low, "nt_identity_codon"])}

    # ---------------- B. permutation tests ----------------
    labels = pd.factorize(cl, sort=True)[0]
    sizes = np.bincount(labels)
    strata = {"all": np.ones(n_pairs, dtype=bool)}
    for c in REL_CATS:
        strata[f"relation:{c}"] = rel == c
    for r in KNOWN_DIFF_RANKS:
        strata[f"{r}_known_different"] = known_diff[r]
    strata["coverage>=0.5"] = ~low
    for r in ("genus", "family", "order"):
        strata[f"coverage>=0.5&{r}_known_different"] = ~low & known_diff[r]

    # nearest-neighbour sets (ties kept); 'all' = every other domain, 'cov50' = partners with adequate overlap
    M = {k: np.full((n, n), np.nan) for k in ("nt_identity_codon", "aa_identity", "nt_identity_direct",
                                              "aa_coverage_shorter", "ng86_dS")}
    for k in M:
        v = pairs[k].to_numpy(dtype=float)
        M[k][I, J] = v
        M[k][J, I] = v
    nn_sets, nn_detail = {}, {}
    for variant in ("all", "cov50"):
        X = M["nt_identity_codon"].copy()
        X[np.isnan(X)] = -np.inf          # 2026-11-30: a partner without overlap is never a nearest neighbour
        np.fill_diagonal(X, -np.inf)
        if variant == "cov50":
            X[M["aa_coverage_shorter"] < MIN_COVERAGE_SHORTER] = -np.inf
        best = X.max(axis=1)
        d_list, n_list = [], []
        for a in range(n):
            nb = np.flatnonzero(X[a] == best[a]) if np.isfinite(best[a]) else np.array([], dtype=int)
            nn_detail[(variant, a)] = (best[a], nb)
            d_list.extend([a] * len(nb))
            n_list.extend(nb.tolist())
        nn_sets[variant] = (np.array(d_list, dtype=np.int64), np.array(n_list, dtype=np.int64))

    engine = PermStats(I, J, meas, strata, nn_sets, n)
    obs, det = engine.compute(labels, sizes, detail=True)
    keys = engine.keys()
    null = {k: np.empty(N_PERM) for k in keys}
    rng = np.random.default_rng(SEED)
    t2 = time.time()
    for b in range(N_PERM):
        lab = labels[rng.permutation(n)]
        s = engine.compute(lab, sizes)
        for k in keys:
            null[k][b] = s[k]
    perm_seconds = round(time.time() - t2, 1)
    log.info("%d permutations in %.0f s", N_PERM, perm_seconds)

    def summarize_null(k):
        v = null[k]
        fin = np.isfinite(v)
        o = obs[k]
        kk = int(np.count_nonzero(v[fin] >= o)) if np.isfinite(o) else None
        nd = int(fin.sum())
        return {"null_mean": float(v[fin].mean()) if nd else np.nan,
                "null_q025": float(np.percentile(v[fin], 2.5)) if nd else np.nan,
                "null_q975": float(np.percentile(v[fin], 97.5)) if nd else np.nan,
                "n_permutations": N_PERM, "n_permutations_defined": nd, "k_ge_observed": kk,
                "p_value": (kk + 1) / (nd + 1) if kk is not None else np.nan}

    test_rows = []
    rel_rows_fig = {}
    for (kind, m, s) in keys:
        if kind != "mean_diff":
            continue
        n_w, n_b, mean_w, mean_b = det[(m, s)]
        mk = engine.masks[(m, s)]
        x = meas[m]
        if s == "all":
            test = "global"
        elif s.startswith("relation:"):
            test = "stratified_relation"
        elif s.startswith("coverage>=0.5"):
            test = "sensitivity_adequate_overlap"
        else:
            test = "stratified_rank_known_different"
        tested = n_w >= MIN_WITHIN_PAIRS_STRATUM and n_b > 0
        wi = np.flatnonzero(mk & same)
        row = {"test": test, "measure": m, "stratum": s.replace("relation:", ""),
               "n_pairs_within": n_w, "n_pairs_between": n_b,
               "n_clusters_within": int(len(np.unique(cl[I[wi]]))),
               "n_domains_within": int(len(np.unique(np.r_[I[wi], J[wi]]))),
               "null_mean_n_pairs_within": float(null[("n_within", m, s)].mean()),
               "mean_within": mean_w, "mean_between": mean_b,
               "median_within": float(np.median(x[mk & same])) if n_w else np.nan,
               "median_between": float(np.median(x[mk & ~same])) if n_b else np.nan,
               "observed_statistic": obs[("mean_diff", m, s)], "statistic": "mean_within - mean_between",
               "tested": tested}
        if tested:
            row.update(summarize_null(("mean_diff", m, s)))
            row["note"] = ""
        else:
            row.update({"null_mean": np.nan, "null_q025": np.nan, "null_q975": np.nan, "n_permutations": N_PERM,
                        "n_permutations_defined": np.nan, "k_ge_observed": np.nan, "p_value": np.nan,
                        "note": f"not tested: fewer than {MIN_WITHIN_PAIRS_STRATUM} within-cluster pairs"})
        if test == "stratified_relation" and m == "nt_identity_codon":
            rel_rows_fig[row["stratum"]] = row
        test_rows.append(row)
    for variant in ("all", "cov50"):
        hits, n_dom = det[("nn", variant)]
        row = {"test": "nearest_neighbour", "measure": "nt_identity_codon",
               "stratum": "all partners" if variant == "all" else f"partners with aa_coverage_shorter >= {MIN_COVERAGE_SHORTER}",
               "n_domains": n_dom, "n_hits": hits, "observed_statistic": obs[("nn", variant, "")],
               "statistic": "fraction of domains (clusters with >= 2 ok members) whose nearest neighbour is in the same cluster",
               "tested": True, "note": "ties: hit if any tied neighbour is in the same cluster"}
        row.update(summarize_null(("nn", variant, "")))
        test_rows.append(row)
    tests = pd.DataFrame(test_rows)
    order_test = {"global": 0, "sensitivity_adequate_overlap": 1, "stratified_relation": 2,
                  "stratified_rank_known_different": 3, "nearest_neighbour": 4}
    order_meas = {"nt_identity_codon": 0, "aa_identity": 1, "nt_identity_direct": 2}
    strat_order = {s.replace("relation:", ""): k for k, s in enumerate(strata)}
    tests["_o"] = (tests["test"].map(order_test) * 1000 + tests["measure"].map(order_meas) * 100
                   + tests["stratum"].map(strat_order).fillna(0))
    tests = tests.sort_values("_o", kind="mergesort").drop(columns="_o").reset_index(drop=True)
    tests = tests[["test", "measure", "stratum", "statistic", "n_pairs_within", "n_pairs_between", "n_clusters_within",
                   "n_domains_within", "n_domains", "n_hits", "mean_within", "mean_between", "median_within",
                   "median_between", "observed_statistic", "null_mean", "null_q025", "null_q975",
                   "null_mean_n_pairs_within", "n_permutations", "n_permutations_defined", "k_ge_observed",
                   "p_value", "tested", "note"]]
    for col in ("n_pairs_within", "n_pairs_between", "n_clusters_within", "n_domains_within", "n_domains", "n_hits",
                "n_permutations_defined", "k_ge_observed"):
        tests[col] = tests[col].astype("Int64")

    # ---------------- nearest-neighbour table ----------------
    dom_rel = {}
    rel_mat = np.full((n, n), "", dtype=object)
    rel_mat[I, J] = rel
    rel_mat[J, I] = rel
    nn_rows = []
    for a in range(n):
        r = {"domain_id": ids[a], "cluster_id": int(cl[a]), "n_ok_in_cluster": int(sizes[labels[a]]),
             "in_test": bool(sizes[labels[a]] >= 2), "organism": ok.at[a, "organism"]}
        for variant in ("all", "cov50"):
            best, nb = nn_detail[(variant, a)]
            p = f"nn_{variant}_"
            r[p + "ids"] = ";".join(ids[b] for b in nb)
            r[p + "n_tied"] = int(len(nb))
            r[p + "clusters"] = ";".join(str(int(cl[b])) for b in nb)
            r[p + "nt_identity_codon"] = float(best) if np.isfinite(best) else np.nan
            r[p + "aa_identity"] = ";".join(f"{M['aa_identity'][a, b]:.6f}" for b in nb)
            r[p + "aa_coverage_shorter"] = ";".join(f"{M['aa_coverage_shorter'][a, b]:.6f}" for b in nb)
            r[p + "tax_relation"] = ";".join(rel_mat[a, b] for b in nb)
            r[p + "same_cluster"] = bool(any(cl[b] == cl[a] for b in nb))
        others = np.arange(n) != a
        sc = (cl == cl[a]) & others
        r["best_within_cluster_nt_identity_codon"] = float(np.nanmax(M["nt_identity_codon"][a, sc])) if sc.any() else np.nan
        r["best_between_cluster_nt_identity_codon"] = float(np.nanmax(M["nt_identity_codon"][a, (cl != cl[a])]))
        nn_rows.append(r)
    nn_df = pd.DataFrame(nn_rows)
    low_nn = np.array([bool((M["aa_coverage_shorter"][a, nn_detail[("all", a)][1]] < MIN_COVERAGE_SHORTER).any())
                       for a in range(n)])
    multi_dom = sizes[labels] >= 2
    nn_info = {"n_domains_all_partner_nn_includes_low_overlap_partner": int(low_nn.sum()),
               "of_which_in_clusters_ge2": int((low_nn & multi_dom).sum()),
               "n_domains_with_tied_nn_all": int((nn_df["nn_all_n_tied"] > 1).sum()),
               "n_domains_with_tied_nn_cov50": int((nn_df["nn_cov50_n_tied"] > 1).sum()),
               "hits_all_in_test": int(nn_df.loc[nn_df["in_test"], "nn_all_same_cluster"].sum()),
               "hits_cov50_in_test": int(nn_df.loc[nn_df["in_test"], "nn_cov50_same_cluster"].sum()),
               "nn_cov50_relation_of_hits": dict(Counter(
                   nn_df.loc[nn_df["in_test"] & nn_df["nn_cov50_same_cluster"], "nn_cov50_tax_relation"])),
               "nn_cov50_relation_of_misses": dict(Counter(
                   nn_df.loc[nn_df["in_test"] & ~nn_df["nn_cov50_same_cluster"], "nn_cov50_tax_relation"]))}
    log.info("nearest neighbours: %s", nn_info)

    # ---------------- per-cluster summary and test ----------------
    clusters_in = read_csv_table(IN_CLUSTERS)
    # 2026-11-30: the new cluster file has no Dali / solved-structure columns; carried over only when present
    carry_cols = [c for c in clusters_in.columns if c.lower().startswith("dali") or c.lower().startswith("solved")]
    assert len(carry_cols) in (0, 2), clusters_in.columns.tolist()
    cinfo = clusters_in.set_index(clusters_in["cluster_id"].astype(int))
    multi_ids = sorted(int(c) for c in np.unique(cl) if sizes[labels[cl == c][0]] >= 2)
    Mx = M["nt_identity_codon"]
    Ma = M["aa_identity"]          # 2026-11-30: per-cluster aa test on the same random sets
    # 2026-11-30: background = all between-cluster pairs (median), per measure
    bg_med = {tag: float(np.nanmedian(meas[col][~same])) for col, tag in
              (("nt_identity_codon", "nt_codon"), ("aa_identity", "aa"), ("nt_identity_direct", "nt_direct"))}
    rank_vals = {r: ok[r].fillna("").astype(str).str.strip().to_numpy() for r in TAX_RANKS}
    sum_rows = []
    excl_by_cluster = Counter(excluded["cluster_id"].astype(int))
    for cid in multi_ids:
        idx = np.flatnonzero(cl == cid)
        k = len(idx)
        iu, ju = np.triu_indices(k, 1)
        pm = same & (cl[I] == cid)
        sub = pairs.loc[pm]
        obs_med = float(np.nanmedian(Mx[idx[iu], idx[ju]]))      # 2026-11-30: nan* (pairs without overlap left out)
        crng = np.random.default_rng([SEED, cid])
        draws = np.argsort(crng.random((N_CLUSTER_DRAWS, n)), axis=1)[:, :k]
        null_med = np.nanmedian(Mx[draws[:, iu], draws[:, ju]], axis=1)
        kk = int(np.count_nonzero(null_med >= obs_med))
        # 2026-11-30: aa identity, same random sets
        obs_aa = float(np.nanmedian(Ma[idx[iu], idx[ju]]))
        null_aa = np.nanmedian(Ma[draws[:, iu], draws[:, ju]], axis=1)
        kk_aa = int(np.count_nonzero(null_aa >= obs_aa))
        row = {"cluster_id": cid, "representative": cinfo.at[cid, "representative"],
               "n_members_csv": int(cinfo.at[cid, "n_members"]), "n_members_ok": k,
               "n_excluded": int(excl_by_cluster.get(cid, 0)), "n_pairs": len(iu)}
        for col, tag in (("nt_identity_codon", "nt_codon"), ("aa_identity", "aa"), ("nt_identity_direct", "nt_direct")):
            v = sub[col].to_numpy()
            row[f"{tag}_median"], row[f"{tag}_min"], row[f"{tag}_max"] = (float(np.nanmedian(v)), float(np.nanmin(v)),
                                                                          float(np.nanmax(v)))
        dsv = sub["ng86_dS"].to_numpy()
        row["dS_median"] = float(np.median(dsv[np.isfinite(dsv)])) if np.isfinite(dsv).any() else np.nan
        row["n_pairs_dS_defined"] = int(np.isfinite(dsv).sum())
        row["n_pairs_dS_saturated"] = int(sub["ng86_dS_saturated"].sum())
        row["n_pairs_low_overlap"] = int(sub["low_overlap"].sum())
        for r in ("genus", "family", "order", "class", "phylum"):
            vals = rank_vals[r][idx]
            row[f"n_distinct_{r}"] = len({v for v in vals if v})
            row[f"n_{r}_unknown"] = int(sum(1 for v in vals if not v))
        deepest, taxon = "none", ""
        for r in TAX_RANKS:
            c = codes[r][idx]
            if (c >= 0).all() and len(set(c.tolist())) == 1:
                deepest, taxon = r, rank_vals[r][idx[0]]
                break
        row["deepest_rank_shared_by_all"] = deepest
        row["shared_taxon"] = taxon
        row["orders"] = ";".join(sorted({v for v in rank_vals["order"][idx] if v}))
        row["phyla"] = ";".join(sorted({v for v in rank_vals["phylum"][idx] if v}))
        rc = Counter(sub["tax_relation"])
        row["within_pair_tax_relations"] = ";".join(f"{c}:{rc[c]}" for c in REL_CATS if rc.get(c))
        row["null_median_mean"] = float(null_med.mean())
        row["null_median_q025"] = float(np.percentile(null_med, 2.5))
        row["null_median_q975"] = float(np.percentile(null_med, 97.5))
        row["n_random_sets"] = N_CLUSTER_DRAWS
        row["k_ge_observed"] = kk
        row["p_value"] = (kk + 1) / (N_CLUSTER_DRAWS + 1)
        # 2026-11-30: background (between-cluster medians) and the aa-identity version of the random-set test
        for tag in ("nt_codon", "aa", "nt_direct"):
            row[f"background_{tag}_median_between"] = bg_med[tag]
            row[f"{tag}_median_minus_background"] = row[f"{tag}_median"] - bg_med[tag]
        row["aa_null_median_mean"] = float(null_aa.mean())
        row["aa_null_median_q025"] = float(np.percentile(null_aa, 2.5))
        row["aa_null_median_q975"] = float(np.percentile(null_aa, 97.5))
        row["aa_k_ge_observed"] = kk_aa
        row["aa_p_value"] = (kk_aa + 1) / (N_CLUSTER_DRAWS + 1)
        for c in carry_cols:
            row[c] = cinfo.at[cid, c]
        sum_rows.append(row)
    summary = pd.DataFrame(sum_rows)
    summary.insert(summary.columns.get_loc("p_value") + 1, "q_value_bh", bh_adjust(summary["p_value"].to_numpy()))
    summary.insert(summary.columns.get_loc("q_value_bh") + 1, "significant_bh", summary["q_value_bh"] < BH_ALPHA)
    summary.insert(summary.columns.get_loc("aa_p_value") + 1, "aa_q_value_bh",
                   bh_adjust(summary["aa_p_value"].to_numpy()))
    summary.insert(summary.columns.get_loc("aa_q_value_bh") + 1, "aa_significant_bh",
                   summary["aa_q_value_bh"] < BH_ALPHA)
    log.info("per-cluster test: %d clusters, %d with BH q < %g", len(summary), int(summary["significant_bh"].sum()),
             BH_ALPHA)

    # ---------------- C. per-cluster MSAs ----------------
    proc = run_tool("muscle", ["-version"], step=STEP)
    muscle_version_run = (proc.stdout or proc.stderr).strip().splitlines()[0].strip()
    msa = cluster_msas(ok, aa_d, nt_d, desc, log)

    # ---------------- matrices ----------------
    mat_files = {}
    for k in ("aa_identity", "nt_identity_codon", "nt_identity_direct", "aa_coverage_shorter"):
        p = OUT_MATRIX_DIR / f"cut_domain_{k}_matrix.tsv"
        write_matrix(p, ids, M[k])
        mat_files[k] = p

    # ---------------- tables ----------------
    write_table(OUT_PAIRS, pairs)          # 2026-11-30: CSV tables (write_table)
    write_table(OUT_CLUSTER, summary)
    write_table(OUT_NN, nn_df)
    write_table(OUT_TESTS, tests)

    # ---------------- figures ----------------
    font, font_file = pick_font(log)
    log.info("font used: %s (%s)", font, font_file)
    plt.rcParams.update({"font.family": [font], "font.size": PT_TICK, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "svg.fonttype": "none", "svg.hashsalt": STEP, "axes.unicode_minus": True,
                         "image.composite_image": True})
    blocks, label_blocks = [], []
    for cid in multi_ids:
        pos = np.flatnonzero(cl == cid)
        blocks.append((cid, int(pos[0]), int(pos[-1]) + 1))
        if len(pos) >= 5:
            label_blocks.append((str(cid), int(pos[0]), int(pos[-1]) + 1))
    single_start = blocks[-1][2] if blocks else 0
    figs = {}
    fig, h = fig_heatmap(M["nt_identity_codon"], M["aa_coverage_shorter"], ok, blocks, label_blocks,
                         (single_start, n), "Fig1_heatmap_nt_identity_codon", "Codon-guided nucleotide identity (%)",
                         fig_width)
    figs["Fig1_heatmap_nt_identity_codon"] = save_figure(fig, "Fig1_heatmap_nt_identity_codon", fig_width, h)
    fig, h = fig_heatmap(M["aa_identity"], M["aa_coverage_shorter"], ok, blocks, label_blocks, (single_start, n),
                         "Fig1b_heatmap_aa_identity", "Amino-acid identity (%)", fig_width)
    figs["Fig1b_heatmap_aa_identity"] = save_figure(fig, "Fig1b_heatmap_aa_identity", fig_width, h)
    fig, h = fig_relation_boxes(pairs, rel_rows_fig, "Fig2_within_between_by_taxonomy", fig_width)
    figs["Fig2_within_between_by_taxonomy"] = save_figure(fig, "Fig2_within_between_by_taxonomy", fig_width, h)
    # 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py): Fig3_nt_vs_aa_identity (lab list) is no longer drawn;
    # superseded by step 19b's Fig_nt_vs_aa_by_cluster_first_seq_ge4 (MMseqs2 -> Foldseek clusters >= 4 domains).
    # fig_nt_vs_aa is kept (step 19b's reference). Figure numbers 1, 1b, 2, 4, 5 unchanged.
    between_median = float(np.nanmedian(meas["nt_identity_codon"][~same]))     # 2026-11-30: nan-safe
    fig, h = fig_cluster_dots(summary, between_median, "Fig4_per_cluster_nt_identity", fig_width)
    figs["Fig4_per_cluster_nt_identity"] = save_figure(fig, "Fig4_per_cluster_nt_identity", fig_width, h)
    wds = pairs.loc[same, "ng86_dS"].to_numpy()
    n_sat_w = int(pairs.loc[same, "ng86_dS_saturated"].sum())
    n_nocod_w = int((pairs.loc[same, "ng86_n_codons"] == 0).sum())
    fig, h = fig_ds_hist(wds[np.isfinite(wds)], n_sat_w, n_nocod_w, int(same.sum()), "Fig5_dS_within_cluster",
                         fig_width)
    figs["Fig5_dS_within_cluster"] = save_figure(fig, "Fig5_dS_within_cluster", fig_width, h)
    log.info("figures: %s", ", ".join(figs))

    # ---------------- stats for the manifest / report ----------------
    def records(df):
        return json.loads(df.to_json(orient="records"))

    def tr(test, measure, stratum):
        r = tests[(tests["test"] == test) & (tests["measure"] == measure) & (tests["stratum"] == stratum)]
        assert len(r) == 1, (test, measure, stratum)
        return records(r)[0]

    rel_counts = {c: {"within": int(((rel == c) & same).sum()), "between": int(((rel == c) & ~same).sum())}
                  for c in REL_CATS}
    ds_w, ds_b = pairs.loc[same, "ng86_dS"], pairs.loc[~same, "ng86_dS"]
    dsum = {"within": {"n_pairs": int(same.sum()), "dS_defined": int(ds_w.notna().sum()),
                       "dS_saturated": int(pairs.loc[same, "ng86_dS_saturated"].sum()),
                       "dN_saturated": int(pairs.loc[same, "ng86_dN_saturated"].sum()),
                       "no_codon_compared": n_nocod_w, "dS": describe(ds_w), "dN": describe(pairs.loc[same, "ng86_dN"]),
                       "dS_lt_0.1": int((ds_w < 0.1).sum()), "dS_lt_0.5": int((ds_w < 0.5).sum()),
                       "dS_lt_1": int((ds_w < 1.0).sum())},
            "between": {"n_pairs": int((~same).sum()), "dS_defined": int(ds_b.notna().sum()),
                        "dS_saturated": int(pairs.loc[~same, "ng86_dS_saturated"].sum()), "dS": describe(ds_b)},
            "n_codons_compared_all_pairs": describe(pairs["ng86_n_codons"])}
    # candidate horizontal transfers: within-cluster pairs whose orders (or classes / phyla) are known and different
    cross = pairs[same & (pairs["order_known_different"] | pairs["class_known_different"]
                          | pairs["phylum_known_different"])].copy()
    cross = cross.sort_values(["nt_identity_codon", "domain_id_1", "domain_id_2"], ascending=[False, True, True],
                              kind="mergesort")
    pos = {d: k for k, d in enumerate(ids)}

    def tx(d, r):
        return ok.at[pos[d], r]

    cross_list = []
    for _, r in cross.head(20).iterrows():
        cross_list.append({"domain_1": r["domain_id_1"], "domain_2": r["domain_id_2"], "cluster": int(r["cluster_id_1"]),
                           "nt_identity_codon": round(float(r["nt_identity_codon"]), 4),
                           "aa_identity": round(float(r["aa_identity"]), 4),
                           "dS": None if not np.isfinite(r["ng86_dS"]) else round(float(r["ng86_dS"]), 4),
                           "organism_1": tx(r["domain_id_1"], "organism"), "organism_2": tx(r["domain_id_2"], "organism"),
                           "order_1": tx(r["domain_id_1"], "order"), "order_2": tx(r["domain_id_2"], "order"),
                           "class_1": tx(r["domain_id_1"], "class"), "class_2": tx(r["domain_id_2"], "class"),
                           "phylum_1": tx(r["domain_id_1"], "phylum"), "phylum_2": tx(r["domain_id_2"], "phylum")})
    # between-cluster pairs with high identity over an adequate overlap (domains of different structural clusters
    # that are close in sequence)
    hib = pairs[~same & ~low & (pairs["nt_identity_codon"] >= 0.70)]
    hib_groups = (hib.groupby(["cluster_id_1", "cluster_id_2"], sort=True)
                  .agg(n_pairs=("nt_identity_codon", "size"), max_nt_identity_codon=("nt_identity_codon", "max"),
                       max_aa_identity=("aa_identity", "max"))
                  .reset_index().sort_values(["max_nt_identity_codon", "cluster_id_1", "cluster_id_2"],
                                             ascending=[False, True, True], kind="mergesort"))
    size_of = {int(c): int(sizes[labels[np.flatnonzero(cl == c)[0]]]) for c in np.unique(cl)}
    hib_groups["cluster_size_1"] = hib_groups["cluster_id_1"].map(size_of)
    hib_groups["cluster_size_2"] = hib_groups["cluster_id_2"].map(size_of)
    between_high = {"definition": f"between-cluster pairs with aa_coverage_shorter >= {MIN_COVERAGE_SHORTER} and "
                                  "nt_identity_codon >= 0.70, grouped by cluster pair",
                    "n_pairs_ge_0.70": int(len(hib)),
                    "n_pairs_ge_0.90": int((hib["nt_identity_codon"] >= 0.90).sum()),
                    "n_cluster_pairs": int(len(hib_groups)),
                    "cluster_pairs": records(hib_groups)}
    hgt = {"definition": "within-cluster pairs whose orders, classes or phyla are both known and different",
           "n_pairs": int(len(cross)),
           "n_ge_0.90": int((cross["nt_identity_codon"] >= 0.90).sum()),
           "n_ge_0.80": int((cross["nt_identity_codon"] >= 0.80).sum()),
           "n_ge_0.70": int((cross["nt_identity_codon"] >= 0.70).sum()),
           "top20_by_nt_identity_codon": cross_list}
    smed = summary.sort_values(["nt_codon_median", "cluster_id"], kind="mergesort")
    ncols = ["cluster_id", "n_members_ok", "nt_codon_median", "nt_codon_min", "nt_codon_max", "aa_median",
             "dS_median", "n_pairs_dS_saturated", "deepest_rank_shared_by_all", "shared_taxon", "orders", "p_value",
             "q_value_bh"]
    notable = {"highest_median": records(smed.tail(5)[ncols])[::-1], "lowest_median": records(smed.head(5)[ncols])}
    msa_stats = {"n_alignments": len(msa), "n_sequences": int(sum(m["n_seqs"] for m in msa)),
                 "aa_columns": describe([m["aa_columns"] for m in msa]),
                 "back_translation_verified": "every sequence: codon row without gaps == input nt span; aa row without "
                                              "gaps == input aa span"}
    tax_info = {"placeholder_species_treated_as_unknown": {"n_domains": len(placeholder),
                                                           "names": dict(Counter(v for _, v in placeholder))},
                "known_per_rank": {r: int((codes[r] >= 0).sum()) for r in TAX_RANKS},
                "pairs_per_relation": rel_counts,
                "pairs_rank_known_different": {r: {"within": int((known_diff[r] & same).sum()),
                                                   "between": int((known_diff[r] & ~same).sum())}
                                               for r in KNOWN_DIFF_RANKS}}
    cluster_sizes_ok = Counter(int(sizes[labels[np.flatnonzero(cl == c)[0]]]) for c in np.unique(cl))
    counts = {"n_domains_table": in_info["n_table_rows"], "n_domains_ok": n, "n_excluded": len(excluded),  # 2026-11-15 rerun
              "excluded": {r["domain_id"]: {"cluster_id": int(r["cluster_id"]), "status": r["status"], "note": r["note"]}
                           for _, r in excluded.iterrows()},
              "n_clusters_with_ok_members": int(len(np.unique(cl))),
              "n_clusters_ge2_ok": len(multi_ids), "n_domains_in_clusters_ge2": int(sum(sizes[sizes >= 2])),
              "n_singleton_domains": int((sizes == 1).sum()),
              "cluster_size_distribution_ok": {str(k): v for k, v in sorted(cluster_sizes_ok.items())},
              "n_pairs": n_pairs, "n_pairs_within": int(same.sum()), "n_pairs_between": int((~same).sum())}
    identity_summary = {f"{m}_{w}": describe(meas[m][same if w == "within" else ~same])
                        for m in meas for w in ("within", "between")}
    stats = {
        "counts": counts, "input_checks": in_info, "identity_summary": identity_summary,
        "direct_vs_codon_agreement": agreement, "overlap": {**overlap_info, "pairs_without_overlap": no_overlap},
        "ng86_validation": ng86_validation,
        "nearest_neighbour": nn_info,
        "divergence": dsum, "taxonomy": tax_info,
        "tests": {
            "global_nt_identity_codon": tr("global", "nt_identity_codon", "all"),
            "global_aa_identity": tr("global", "aa_identity", "all"),
            "global_nt_identity_direct": tr("global", "nt_identity_direct", "all"),
            "nearest_neighbour_all": tr("nearest_neighbour", "nt_identity_codon", "all partners"),
            "nearest_neighbour_cov50": tr("nearest_neighbour", "nt_identity_codon",
                                          f"partners with aa_coverage_shorter >= {MIN_COVERAGE_SHORTER}"),
            "all_rows": json.loads(tests.to_json(orient="records")),
        },
        "per_cluster": {"n_clusters": len(summary), "n_significant_bh": int(summary["significant_bh"].sum()),
                        "significant_ids": summary.loc[summary["significant_bh"], "cluster_id"].astype(int).tolist(),
                        "min_p_possible": 1 / (N_CLUSTER_DRAWS + 1), "notable": notable,
                        "between_cluster_median_nt_identity_codon": between_median,
                        "deepest_rank_shared_by_all": dict(Counter(summary["deepest_rank_shared_by_all"]))},
        "candidate_cross_order_within_cluster_pairs": hgt,
        "between_cluster_high_identity": between_high,
        "msa": msa_stats,
        "figures": {k: v["verification"] for k, v in figs.items()},
        "runtime_seconds": {"pairs": pair_seconds, "permutations": perm_seconds, "total": round(time.time() - t0, 1)},
    }

    # ---------------- figure legends (numbers from this run) ----------------
    legends = build_legends(stats, summary, tests, fig_width, between_median)
    p_leg = OUT_FIG_DIR / "figure_legends.txt"
    write_text(p_leg, legends)

    params = {
        "seed": SEED, "n_permutations": N_PERM, "n_random_sets_per_cluster": N_CLUSTER_DRAWS,
        "per_cluster_rng": "numpy default_rng([seed, cluster_id]); random set = first k of argsort(uniform(n))",
        "permutation": f"cluster labels of the {n} ok domains shuffled (numpy default_rng(seed).permutation), "
                       "preserving cluster sizes; the same permutations for every global, stratified and "
                       "nearest-neighbour statistic",     # 2026-11-15 rerun: count from the data
        "p_value": "one-sided (statistic >= observed), p = (k+1)/(N+1); N = permutations with a defined statistic",
        "min_within_pairs_per_stratum": MIN_WITHIN_PAIRS_STRATUM, "bh_alpha": BH_ALPHA,
        "adequate_overlap_min_aa_coverage_shorter": MIN_COVERAGE_SHORTER,
        "protein_alignment": {"tool": "Bio.Align.PairwiseAligner", "mode": "global with all end gaps scored 0 (overlap)",
                              "matrix": AA_MATRIX, "open_gap_score": AA_OPEN, "extend_gap_score": AA_EXTEND,
                              "end_gap_score": END_GAP_SCORE, "first optimal alignment used": True},
        "nt_direct_alignment": {"tool": "Bio.Align.PairwiseAligner", "mode": "global with all end gaps scored 0 (overlap)",
                                "match": NT_MATCH, "mismatch": NT_MISMATCH, "N": "scores mismatch (-4) against every letter",
                                "open_gap_score": NT_OPEN, "extend_gap_score": NT_EXTEND, "end_gap_score": END_GAP_SCORE},
        "identity_definition": "identical columns / overlap columns; overlap = first..last column with residues in "
                               "both sequences; internal gap columns in the denominator; X (aa) and non-ACGT (nt) "
                               "never identical",
        "coverage_shorter": "residues of the shorter sequence inside the overlap / its length (equal lengths: smaller "
                            "of the two)",
        "codon_threading": "1 aa column = 3 nt columns; gap -> '---' (3 non-identical columns)",
        "ng86": {"method": "Nei & Gojobori 1986, Jukes-Cantor corrected", "genetic_code": GENETIC_CODE, "k": NG86_K,
                 "conventions": "as Biopython 1.88 Bio.codonalign.codonseq (stop-codon neighbours = non-synonymous "
                                "sites; all mutational pathways weighted equally, pathways through stop codons "
                                "included)",
                 "codon_columns": "codons with residues in both sequences (within the overlap), ACGT only",
                 "saturation": "pS >= 0.75 -> dS NaN, ng86_dS_saturated; pN >= 0.75 -> dN NaN, ng86_dN_saturated"},
        "taxonomy": {"ranks": TAX_RANKS, "placeholder_species_regex": PLACEHOLDER_SPECIES_RE.pattern,
                     "relation": "deepest rank with the same known taxon in both; else different_phylum (both phyla "
                                 "known) or unresolved"},
        "muscle": {"version_manifest": tool_version("muscle"), "version_run": muscle_version_run,
                   "path": str(tool_path("muscle").relative_to(ROOT)),
                   "args": "-align <in> -output <out> -threads 1 (defaults: -perm none, -perturb 0)"},
        "workers": N_WORKERS,
        "figures": {"width_mm": fig_width, "dpi": DPI, "font_family_used": font, "font_file": font_file,
                    "font_preference": FONT_PREFERENCE,
                    "font_sizes_pt": {"tick_labels": PT_TICK, "axis_labels": PT_LABEL, "annotations": PT_NOTE},
                    "formats": "SVG + PNG (no PDF since 2026-11-30)", "svg_fonttype": "none", "colors": {"within": WITHIN, "between": BETWEEN,
                                                                           "sequential": SEQ_BLUE, "density": SEQ_GRAY,
                                                                           "not_shown": MASK_GRAY},
                    "heatmap_mask": f"self comparisons and pairs with aa_coverage_shorter < {MIN_COVERAGE_SHORTER}"},
        "versions": {"python": sys.version.split()[0], "biopython": Bio.__version__, "numpy": np.__version__,
                     "pandas": pd.__version__, "matplotlib": matplotlib.__version__, "scipy": "not installed",
                     "muscle": muscle_version_run},
    }
    outputs = [OUT_PAIRS, OUT_CLUSTER, OUT_NN, OUT_TESTS, *mat_files.values()]
    for m in msa:
        outputs += [m["aa"], m["codon"]]
    for v in figs.values():
        outputs += list(v["files"].values())
    outputs.append(p_leg)
    notes = [
        "Pairs are not independent; all p-values come from label permutations (no Mann-Whitney / pair-level tests).",
        # 2026-11-15 rerun: the excluded domains are listed from the data (was a fixed sentence about three)
        f"{len(excluded)} step-18 domain(s) without verified nucleotides excluded: "
        + (", ".join(f"{r['domain_id']} (cluster {r['cluster_id']}, status {r['status']})" for _, r in excluded.iterrows())
           or "none") + ".",
        f"Nearest neighbour reported for all partners and for partners whose overlap holds >= "
        f"{MIN_COVERAGE_SHORTER:.0%} of the shorter domain (overlap alignment can give short end overlaps with "
        f"spurious high identity).",
        "NCBI placeholder species names ('<taxon> archaeon', '<genus> sp.', 'archaeon') are not used as shared species.",
        "Figures embed no creation date (SVG Date None, svg.hashsalt fixed); SVG + PNG only since 2026-11-30.",
        "2026-11-30: re-run on the new cut-domain models (config inputs.cut_domains_dir) and cluster file (config "
        "inputs.structure_clusters); result tables written as CSV; per-cluster aa-identity random-set test and "
        "between-cluster background medians added to the cluster summary.",
    ]
    write_step_manifest(STEP, params=params, inputs=[IN_TSV, IN_NT, IN_AA, IN_CLUSTERS, IN_MANIFEST18, IN_CSV],
                        outputs=outputs, stats=stats, notes=notes)
    log.info("global nt_identity_codon: %s", stats["tests"]["global_nt_identity_codon"])
    log.info("global aa_identity: %s", stats["tests"]["global_aa_identity"])
    log.info("NN all: %s", stats["tests"]["nearest_neighbour_all"])
    log.info("NN cov50: %s", stats["tests"]["nearest_neighbour_cov50"])
    log.info("divergence: %s", dsum)
    log.info("cross-order within-cluster pairs: n=%d, >=0.9: %d", hgt["n_pairs"], hgt["n_ge_0.90"])
    log.info("done in %.0f s; wrote %d outputs + manifest", time.time() - t0, len(outputs))


def build_legends(stats, summary, tests, width_mm, between_median) -> str:
    c = stats["counts"]
    g = stats["tests"]["global_nt_identity_codon"]
    d = stats["divergence"]["within"]
    nsig = stats["per_cluster"]["n_significant_bh"]
    cov = f"{MIN_COVERAGE_SHORTER:.0%}"
    pct = lambda v: f"{100 * v:.1f}%"  # noqa: E731
    leg = []
    leg.append(
        "Figure 1. Codon-guided nucleotide identity of the cut insertion domains.\n"
        f"Pairwise codon-guided nucleotide identity of the {c['n_domains_ok']} insertion domains with a verified "
        f"coding sequence. Rows and columns are in the same order: the {c['n_clusters_ge2_ok']} Foldseek structural "
        f"clusters with at least two domains ({c['n_domains_in_clusters_ge2']} domains) in order of cluster number, "
        f"then the {c['n_singleton_domains']} singleton domains; within a cluster, domains follow the cluster list. "
        "Thin lines mark cluster boundaries; clusters with at least five domains are labelled with their number. "
        "Identity is the fraction of identical nucleotides in the codon alignment obtained by threading each domain's "
        "codons onto its semi-global (end gaps free) BLOSUM62 protein alignment, counted over the region in which the "
        "two domains overlap. The colour scale is quadratic (colour intensity proportional to the square of the "
        "identity), which separates values between 30% and 100%; see the colour bar. "
        f"Grey: self comparisons and pairs whose overlap contains less than {cov} of the "
        "residues of the shorter domain (identity over such short end overlaps is not informative); these pairs are "
        "included in all statistical tests. Companion panel (Figure 1b): amino-acid identity of the same pairs, same "
        "order and colour scale.")
    strata_txt = []
    for _, r in tests[(tests["test"] == "stratified_relation") & (tests["measure"] == "nt_identity_codon")].iterrows():
        if r["tested"]:
            strata_txt.append(f"{r['stratum'].replace('_', ' ')}, p = {r['p_value']:.2g}")
    leg.append(
        "Figure 2. Within- and between-cluster nucleotide identity by taxonomic relation of the host organisms.\n"
        "Codon-guided nucleotide identity of all domain pairs, grouped by the deepest taxonomic rank at which the two "
        "host organisms share a known taxon (NCBI Taxonomy; placeholder species names such as '<taxon> archaeon' "
        "and '<genus> sp.' were not counted as shared species). Blue, pairs of domains from the same structural "
        "cluster; grey, pairs from different clusters. Boxes show the median and interquartile range, whiskers "
        "extend to 1.5 times the interquartile range; every pair is shown as a point. The number of pairs is given "
        "below each box. p, one-sided permutation p-value for a higher mean identity within than between clusters "
        f"in that category ({N_PERM:,} permutations of the cluster labels; categories with fewer than "
        f"{MIN_WITHIN_PAIRS_STRATUM} within-cluster pairs were not tested; the smallest attainable p is "
        f"1/{N_PERM + 1:,}): " + "; ".join(strata_txt) + ". "
        f"Over all pairs, mean identity was {pct(g['mean_within'])} within and {pct(g['mean_between'])} between "
        f"clusters (p = {g['p_value']:.2g}). In categories with few within-cluster pairs the observed difference "
        "rests on few clusters; see Methods for the interpretation of these p-values.")
    # 2026-12-10 cleanup: the Figure 3 legend (nt vs aa identity, lab list) removed with the figure (see main)
    leg.append(
        "Figure 4. Nucleotide identity within each structural cluster.\n"
        f"For each of the {len(summary)} structural clusters with at least two domains (cluster number and number of "
        "domains on the left), the median (circle) and range (line) of the codon-guided nucleotide identity of all "
        "pairs of its domains (for clusters of two domains, the single pair). Filled circles, clusters whose "
        "median within-cluster identity was higher than "
        f"expected for random sets of the same size drawn from all {c['n_domains_ok']} domains ({N_CLUSTER_DRAWS:,} "
        f"random sets per cluster; Benjamini–Hochberg q < {BH_ALPHA:g}; {nsig} of {len(summary)} clusters); open "
        f"circles, q ≥ {BH_ALPHA:g}. Dashed line, median identity of all between-cluster pairs "
        f"({pct(between_median)}).")
    leg.append(
        "Figure 5. Synonymous divergence of domains in the same structural cluster.\n"
        "Distribution of the number of synonymous substitutions per synonymous site (dS; Nei–Gojobori method with "
        "Jukes–Cantor correction) for within-cluster domain pairs, computed on the codon alignment over the "
        "overlap region (codons with a gap or an ambiguous base in either domain excluded). "
        f"Shown are the {d['dS_defined']:,} of {d['n_pairs']:,} within-cluster pairs for which dS is defined; for "
        f"{d['dS_saturated']:,} pairs the proportion of synonymous differences was 0.75 or higher (saturated), so "
        "dS is undefined. Dotted line, median dS. Bin width 0.05.")
    return "\n\n".join(leg) + "\n"


if __name__ == "__main__":
    main()
