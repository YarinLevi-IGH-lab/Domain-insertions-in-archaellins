"""Step 33: does the cut insertion domain evolve faster than the archaellin backbone that carries it, and does each
structural cluster look like the descendants of one common ancestor? Per cluster of the "MMseqs2 -> Foldseek"
clustering, with the known biases of step 27's comparison fixed.

USER 2026-12-10: "I think the cutdomain conservation vs the backbone conservation was more informative, as in the cut
domains evolve faster while suggesting the cluster originate from a common ancestor per cluster". The earlier
comparison is step 27 part B (Fig_cut_domain_origin_congruence; lab cluster list). This step redoes it for the
clustering used in the figures: config inputs.structure_clusterings_alternative.first_seq, read with
lib.cluster_list.load_clustering('first_seq') (61 clusters, 389 of the lab's 430 domains), clusters with >= 4 domains
(23 clusters, 324 domains), coloured ONLY from results/tables/structural_cluster_colours_first_seq_ge4.csv (as the
trees, the pie and step 19b; read with step 19b's checked loader). Steps 19, 21, 27 and their outputs are not changed.

PRE-REGISTRATION (written 2026-12-10 into this text BEFORE any per-cluster result of this step was computed or looked
at; the same values are the constants below and are written into the manifest; code applies them, nothing by hand)
-----------------------------------------------------------------------------------------------------------------
Pairs. A within-cluster pair = two domains of the same first_seq cluster with >= 4 domains (one row per unordered
pair). The between-cluster background = two domains in DIFFERENT first_seq clusters (any size; both among the 389
first_seq domains). Every identity of a pair is measured twice:
  * matched convention (PRIMARY): identical / columns where BOTH sequences have a residue, for domain AND backbone;
  * gaps-counted convention (sensitivity): identical / (columns with a residue in both + internal gap columns, i.e.
    columns with a residue in one only, between the first and the last column with residues in both), for both.
  Domain: step 19's pairwise overlap alignment (Biopython, BLOSUM62, gap -10/-0.5, free end gaps) of the domain spans.
    Gaps-counted = step 19's aa_identity. Matched = aa_identical / (residues of 1 in the overlap + residues of 2 in the
    overlap - overlap columns), the residues in the overlap being aa_coverage_k x aa_len_k from step 19's table (checked
    to be whole numbers); checked against a fresh alignment with step 19's own aligner on a sample of pairs. The spans
    contain no X (checked), so the matched domain identity has the same column rule as the backbone.
  Backbone: the MUSCLE alignment of the 6,943 archaellins (step 08), with every domain span placed in its protein
    masked (step 27's placement and mask, re-built here and checked against step 27's values); X and masked columns
    never count. Matched = step 27's backbone_identity (1 - p-distance); >= MIN_BACKBONE_COLS (100) comparable columns.
  Old convention (step 27, reported only to show the bias): domain gaps-counted vs backbone matched.
Floor (saturation / unrelated level). FLOOR_<convention> = the 95th percentile (numpy, linear) of the domain identity
  of the between-cluster pairs with adequate overlap (aa_coverage_shorter >= 0.5, step 19's threshold), in that
  convention. A pair whose domain identity is at or below the floor carries no rate information (unrelated domains
  reach it); the SAME value is the floor for the backbone identity of that convention (identities at the level of
  unrelated sequences carry no rate information whatever gene they come from).
Analysis set of a variant = pairs with adequate domain overlap (aa_coverage_shorter >= 0.5) and a defined backbone
  identity (>= 100 columns) [and, for the variant without duplicated models, neither domain in the lab's duplication
  list]. INFORMATIVE pair = in the analysis set, domain identity > domain floor AND backbone identity > backbone floor,
  and not both distances 0 (two identical domains on two identical backbones say nothing about rates).
Distance. Poisson-corrected d = -ln(identity) (PRIMARY: it under-corrects the more diverged of the two sequences, so a
  domain that diverged more than its backbone is if anything made to look slower: conservative for "faster");
  Kimura (1983) protein distance d = -ln(1 - p - 0.2 p^2), p = 1 - identity, as a sensitivity (undefined, i.e. not
  informative, when the argument is <= 0).
Rate ratio of a cluster = the median over its informative pairs of d_domain / d_backbone (a robust slope through the
  origin; d_backbone = 0 < d_domain gives +inf, which the median handles). Estimable only with >= MIN_INF_PAIRS (3)
  informative pairs involving >= MIN_INF_DOMAINS (3) domains. 95% CI: percentile bootstrap over DOMAINS (n domains of
  the cluster drawn with replacement; the pairs among the drawn domains, a domain paired with its own copy dropped,
  repeated pairs kept with their multiplicity; N_BOOT = 2,000; seed SeedSequence(SEED, spawn_key=(33, variant,
  cluster))). A replicate without an informative pair is undefined; the CI needs >= 90% defined replicates, else the
  ratio is "unstable".
  "Faster" = ratio > 1 and the CI's lower bound > 1; "slower" = CI upper bound < 1; otherwise "not different from 1".
  Variants: primary (matched, Poisson, full backbone, all pairs); no_nterm (backbone without the N-terminal region:
  residues 1..lib.common.nterm_region_length(cfg) = 67 of every protein masked, the class III signal peptide + alpha1
  helix, the conserved filament core); no_dup (pairs with a duplicated model removed); no_nterm_no_dup (both);
  gaps (gaps-counted convention for both); old (step 27's convention); kimura.
Part 1 verdict ("the domain evolves faster than the backbone"):
  faster                        primary faster AND no_nterm faster (the claim holds for this cluster)
  faster only with N-term       primary faster, no_nterm not faster (the conserved core alone makes it look fast)
  [AMENDMENT 2026-12-10, after the first run, before any figure; the pre-registered rules above are unchanged in
  substance: without the N-terminal region the backbone of some clusters keeps < 100 comparable columns (domain and
  67 aa masked; e.g. clusters 6, 10, 15, 22), so no_nterm is "not estimable" there. The first run filed those under
  "faster only with N-term", which says the opposite of what is known. Now: primary faster and no_nterm "not
  estimable" or "unstable" -> "faster; N-terminal check not possible"; "faster only with N-term" only when no_nterm is
  estimable and not faster. Such clusters do NOT count as meeting part 1 (the pre-registered requirement stays); the
  column claim_supported_nterm_untested names those that meet everything else. In the part-2 verdict without
  duplicated models, a cluster left with < 4 domains has no Mantel test: "..., congruence not tested".]
  not different from backbone   primary estimable, CI includes 1
  slower                        primary CI upper < 1
  not estimable: domain at background level   primary not estimable / unstable AND >= 50% of the analysis-set pairs
                                with backbone > floor have domain identity <= floor (the domains diverged to the
                                unrelated level while the backbones did not: either much faster or not homologous;
                                these data cannot separate the two)
  not estimable: too few informative pairs     otherwise
  Also reported: share of analysis-set pairs below y = x (domain identity < backbone identity) under the matched and
  the old convention.
Part 2 verdict ("the cluster descends from one common ancestor"):
  related   = median matched domain identity of the analysis-set pairs > FLOOR_matched, OR the largest component of the
              profile-link graph (step 21, homologous_profile_any_e3: PSI-BLAST profile hit E <= 1e-3 in either
              direction; all the cluster's domains) holds >= 80% of its domains (step 27's MOSTLY_CONNECTED).
  congruent = Mantel test (step 27's function: Spearman, one-sided positive, exact when n! <= 10,000, else 9,999
              permutations) of domain distance (1 - matched domain identity) against backbone distance (1 - matched
              backbone identity), all pairs with both defined (step 27's rule drops the domain with most missing
              values until none is missing; low-overlap pairs included, as step 27), r > 0 and BH q < 0.05 across the
              clusters tested.
  supported                                  related AND congruent
  related, no congruence signal              related, not congruent
  congruent, domains at background level     congruent, not related
  not supported                              neither
  Limits, stated in every legend: a positive Mantel is expected under vertical inheritance, but also if domains move
  mostly between close relatives; the backbone is the host gene itself, so this is congruence with the carrying gene,
  not with the species tree. Exact tests of 4 domains cannot reach p < 1/24 = 0.042 (5 domains: 1/120), so small
  clusters cannot be congruent after BH; the minimum attainable p is reported per cluster.
Part 3 (duplicated domains; lab list, results/tables/cut_domain_duplicated_models.csv, duplicated_lab == yes; 74 of the
  324 domains on 2026-12-10). A pair with a duplicated model compares a single domain with two copies (step 19's
  overlap alignment puts the single domain on one copy, the other copy is an end overhang), while the backbone mask
  covers both copies. Choice: REMOVE such pairs (variant no_dup; Mantel and relatedness also without the duplicated
  domains) rather than pick a copy: copy 1 is arbitrary, and the closer copy is the larger of two identities (biased
  upwards); removal needs no re-alignment. Reported: both verdicts with and without, and whether they change.
Background: the between-cluster pairs' domain vs backbone identities (matched) are the grey reference cloud of the
  figure; their medians and shares below y = x are a row of the cluster table.

Inputs (read only; sha256 in the manifest)
  results/tables/cut_domain_nt_pairs.csv (step 19), cut_domain_profile_homology_pairs.csv (step 21),
  cut_domain_nucleotides.csv + results/cut_domain_nt/cut_domains_{span_aa,full_protein_aa}.fasta (step 18),
  cut_domain_origin_congruence.csv (step 27; check only), cut_domain_duplicated_models.csv (step 31),
  structural_cluster_colours_first_seq_ge4.csv, results/tree/archaellin/archaellins_full.afa, data/interim/hits_meta.tsv
  (host ranks), config first_seq clustering + lab list; scripts 27, 19, 19b loaded as modules (functions reused).
Outputs
  results/tables/cut_domain_vs_backbone_pairs_first_seq_ge4.csv     one row per within-cluster pair
  results/tables/cut_domain_vs_backbone_clusters_first_seq_ge4.csv  one row per cluster + one 'between_clusters' row
  results/figures/Fig_cut_domain_vs_backbone_first_seq_ge4.{svg,png}         A overview, C forest + Mantel
  results/figures/Fig_cut_domain_vs_backbone_first_seq_ge4_panels.{svg,png}  B one panel per cluster
  results/figures/Fig_cut_domain_vs_backbone_first_seq_ge4_legend.txt
  results/manifests/33_cut_domain_vs_backbone_by_cluster.json; logs/
Checks (the step stops on failure): 23 clusters / 324 domains; every domain on its leaf and placed in the masked
alignment (unique exact span match); matched backbone identities equal step 27's congruence table for every pair in
both (since the 2026-12-10 cleanup a recorded fact of the last comparison, 3,575 pairs equal: step 27 retired, its
table removed); derived matched domain counts equal a fresh step-19 alignment on a sample; step 27's toy tests (Mantel exact,
brute force, calibration, backbone identity); toy tests of this step's functions; bootstrap re-run gives identical
CIs (seed); the colour table (step 19b's loader); tables read back unchanged; figure files (lib.figure_kit) and marker
colours in the SVGs.

Usage: env\\Scripts\\python.exe scripts\\33_cut_domain_vs_backbone_by_cluster.py [--n-perm 9999] [--n-boot 2000]
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import logging
import math
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator, NullLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from lib.cluster_list import load_clustering  # noqa: E402
from lib.common import (CONFIG_PATH, INTERIM, MANIFESTS, RESULTS, ROOT, get_logger, load_config,  # noqa: E402
                        nterm_region_length, read_csv_table, write_csv, write_step_manifest)
from lib.figure_kit import (MM, Font, draw_labels, place_labels, save_outputs, setup_matplotlib,  # noqa: E402
                            svg_use_colours, verify_outputs)
from lib.tree_helpers import read_fasta, rel  # noqa: E402

STEP = "33_cut_domain_vs_backbone_by_cluster"
log = logging.getLogger(STEP)


def _load_step(step: str):
    """Another step's script as a module (functions reused); its logger gets a NullHandler (no log file of that step)."""
    logging.getLogger(step).addHandler(logging.NullHandler())
    spec = importlib.util.spec_from_file_location(f"step_{step}", Path(__file__).parent / f"{step}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s27 = _load_step("27_cut_domain_origin_synthesis")     # mantel, bh, backbone_identity, host_relation, self_tests
s19 = _load_step("19_cut_domain_nt_similarity")        # make_aa_aligner, overlap_stats, AA_VALID (sample check)
s19b = _load_step("19b_cut_domain_nt_aa_by_cluster")   # load_colours (checked colour table), figure style helpers

# ----------------------------------------------------------------------------------------------------------------- #
# Pre-registered parameters (see the module text; written into the manifest)
# ----------------------------------------------------------------------------------------------------------------- #
CLUSTERING = "first_seq"
MIN_MEMBERS = 4
EXPECTED_N_CLUSTERS, EXPECTED_N_DOMAINS, EXPECTED_N_LAB = 23, 324, 430
SEED = 20261210
VARIANT_CODE = {"primary": 1, "no_nterm": 2, "no_dup": 3, "gaps": 4, "old": 5, "kimura": 6, "no_nterm_no_dup": 7,
                "mantel": 11, "mantel_no_dup": 12, "check": 99}
ADEQUATE_COVERAGE = 0.5               # step 19's adequate overlap (aa_coverage_shorter)
FLOOR_QUANTILE = 0.95                 # floor = P95 of between-cluster domain identity (adequate overlap)
MIN_BACKBONE_COLS = s27.MIN_BACKBONE_COLS       # 100
MIN_INF_PAIRS, MIN_INF_DOMAINS = 3, 3
N_BOOT_DEFAULT = 2000
CI_LEVEL = 0.95
MIN_VALID_BOOT = 0.90
BACKGROUND_SHARE = 0.50               # part 1 'domain at background level'
PROFILE_CALL = s27.PROFILE_CALL       # homologous_profile_any_e3
MOSTLY_CONNECTED = s27.MOSTLY_CONNECTED          # 0.80
MANTEL_Q = 0.05
N_PERM_DEFAULT = s27.N_PERM_DEFAULT              # 9999 (exact when n! <= 10,000)
N_REALIGN_CHECK = 300                 # sample of pairs re-aligned with step 19's aligner

# variant -> (domain identity column, backbone identity column, distance, drop duplicated pairs)
VARIANTS = {
    "primary": ("dom_id_matched", "bb_id_matched", "poisson", False),
    "no_nterm": ("dom_id_matched", "bb_id_matched_no_nterm", "poisson", False),
    "no_dup": ("dom_id_matched", "bb_id_matched", "poisson", True),
    "gaps": ("dom_id_gaps", "bb_id_gaps", "poisson", False),
    "old": ("dom_id_gaps", "bb_id_matched", "poisson", False),
    "kimura": ("dom_id_matched", "bb_id_matched", "kimura", False),
    "no_nterm_no_dup": ("dom_id_matched", "bb_id_matched_no_nterm", "poisson", True),
}
CONVENTION_OF = {"dom_id_matched": "matched", "dom_id_gaps": "gaps", "bb_id_matched": "matched",
                 "bb_id_matched_no_nterm": "matched", "bb_id_gaps": "gaps"}
P1_FASTER = "faster"
P1_FASTER_NTERM = "faster only with the N-terminal region"
P1_FASTER_UNTESTED = "faster; N-terminal check not possible"
P1_EQUAL = "not different from backbone"
P1_SLOWER = "slower"
P1_BACKGROUND = "not estimable: domain at background level"
P1_FEW = "not estimable: too few informative pairs"
P2_SUPPORTED = "supported"
P2_RELATED = "related, no congruence signal"
P2_CONGRUENT = "congruent, domains at background level"
P2_NONE = "not supported"
CLAIM_WORDING = ("cut domain evolves faster than the backbone (part 1); the cluster descends from one common "
                 "ancestor (part 2)")

T = RESULTS / "tables"
P = {
    "nt_pairs": T / "cut_domain_nt_pairs.csv", "hom_pairs": T / "cut_domain_profile_homology_pairs.csv",
    "nuc": T / "cut_domain_nucleotides.csv", "span_fa": RESULTS / "cut_domain_nt" / "cut_domains_span_aa.fasta",
    "full_fa": RESULTS / "cut_domain_nt" / "cut_domains_full_protein_aa.fasta",
    "dup": T / "cut_domain_duplicated_models.csv",     # 2026-12-10: cong27 (step 27, retired) no longer read
    "colours": T / "structural_cluster_colours_first_seq_ge4.csv",
    "afa": RESULTS / "tree" / "archaellin" / "archaellins_full.afa", "hits_meta": INTERIM / "hits_meta.tsv",
    "m19": MANIFESTS / "19_cut_domain_nt_similarity.json", "m21": MANIFESTS / "21_cut_domain_profile_homology.json",
    "config": CONFIG_PATH,     # 2026-12-10: m27 (step 27's manifest, removed) no longer recorded
    "s27": Path(__file__).parent / "27_cut_domain_origin_synthesis.py",
    "s19": Path(__file__).parent / "19_cut_domain_nt_similarity.py",
    "s19b": Path(__file__).parent / "19b_cut_domain_nt_aa_by_cluster.py",
}
OUT = {"pairs": T / "cut_domain_vs_backbone_pairs_first_seq_ge4.csv",
       "clusters": T / "cut_domain_vs_backbone_clusters_first_seq_ge4.csv"}
FIG_DIR = RESULTS / "figures"
FIG_BASE = "Fig_cut_domain_vs_backbone_first_seq_ge4"
GAP, XRES = s27.GAP, s27.XRES


# ----------------------------------------------------------------------------------------------------------------- #
# Measures
# ----------------------------------------------------------------------------------------------------------------- #
def backbone_counts(a: np.ndarray, b: np.ndarray, ma: np.ndarray, mb: np.ndarray) -> tuple[int, int, int]:
    """(columns with a residue in both, identical among them, + internal gap columns) over the alignment columns that
    are not masked in either and have no X in either. Internal gap columns = a residue in one only, between the first
    and the last column with residues in both (end overhangs excluded, as step 19's overlap)."""
    valid = ~ma & ~mb & (a != XRES) & (b != XRES)
    ra, rb = (a != GAP) & valid, (b != GAP) & valid
    both = ra & rb
    idx = np.flatnonzero(both)
    if idx.size == 0:
        return 0, 0, 0
    lo, hi = int(idx[0]), int(idx[-1]) + 1
    n_both = int(idx.size)
    ident = int(np.count_nonzero(a[both] == b[both]))
    return n_both, ident, n_both + int(np.count_nonzero((ra ^ rb)[lo:hi]))


def poisson(ident):
    ident = np.asarray(ident, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(ident > 0, -np.log(np.clip(ident, 1e-300, 1.0)), np.inf)


def kimura(ident):
    p = 1 - np.asarray(ident, float)
    arg = 1 - p - 0.2 * p * p
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(arg > 0, -np.log(np.clip(arg, 1e-300, None)), np.nan)


DIST = {"poisson": poisson, "kimura": kimura}


def pair_ratio(dd: np.ndarray, db: np.ndarray) -> np.ndarray:
    """d_domain / d_backbone; +inf when d_backbone = 0 < d_domain; NaN when both are 0 or either is undefined."""
    out = np.full(dd.shape, np.nan)
    ok = np.isfinite(dd) & np.isfinite(db)
    pos = ok & (db > 0)
    out[pos] = dd[pos] / db[pos]
    out[ok & (db == 0) & (dd > 0)] = np.inf
    return out


def median_ratio(r: np.ndarray) -> float:
    r = r[~np.isnan(r)]
    return float(np.median(r)) if r.size else np.nan


def boot_ratio(R: np.ndarray, n_boot: int, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    """Bootstrap over domains: R = n x n matrix of informative pair ratios (NaN = not informative). Each replicate:
    n domains drawn with replacement; all pairs of draws i < j whose domains differ; median of the non-NaN ratios."""
    n = R.shape[0]
    iu = np.triu_indices(n, 1)
    out = np.full(n_boot, np.nan)
    for b in range(n_boot):
        d = rng.integers(0, n, n)
        a, c = d[iu[0]], d[iu[1]]
        keep = a != c
        v = R[a[keep], c[keep]]
        v = v[~np.isnan(v)]
        if v.size:
            out[b] = np.median(v)
    return out, int(np.isnan(out).sum())


def ci_of(bs: np.ndarray) -> tuple[float, float, float]:
    v = bs[~np.isnan(bs)]
    if not v.size:
        return np.nan, np.nan, 0.0
    a = (1 - CI_LEVEL) / 2
    big_ = 1e12                       # +inf replicates: quantiles on a finite stand-in (no inf - inf), mapped back
    lo, hi = np.quantile(np.where(np.isinf(v), big_, v), [a, 1 - a])
    lo, hi = (np.inf if x >= big_ / 10 else float(x) for x in (lo, hi))
    return lo, hi, v.size / bs.size


def components(nodes, edges):
    return s27.components(nodes, edges)


def self_tests_33() -> dict:
    out = {}
    # backbone_counts: toy alignment (masked G in a; X in a; gap in a and b)
    a = np.frombuffer(b"-AC-DEFGHXKL-", np.uint8)
    b = np.frombuffer(b"MACQDEYGH-K--", np.uint8)
    ma = np.zeros(13, bool)
    ma[7] = True
    nb, idn, ng = backbone_counts(a, b, ma, np.zeros(13, bool))
    # both: A,C,D,E,F/Y,H,K -> 7, identical 6; internal one-residue columns between col1 and col10: col3 (Q in b)
    # (col0 M is an end overhang, col11 L after the last both-column, col9 X excluded, col7 masked)
    assert (nb, idn, ng) == (7, 6, 8), (nb, idn, ng)
    ident27, n27 = s27.backbone_identity(a, b, ma, np.zeros(13, bool))
    assert n27 == nb and abs(ident27 - idn / nb) < 1e-12
    out["backbone_counts_toy"] = {"both": nb, "identical": idn, "with_gaps": ng, "equals_step27": True}
    # distances
    assert abs(poisson([np.exp(-0.5)])[0] - 0.5) < 1e-12 and np.isinf(poisson([0.0])[0])
    p = 0.3
    assert abs(kimura([1 - p])[0] + math.log(1 - p - 0.2 * p * p)) < 1e-12 and np.isnan(kimura([0.1])[0])
    out["distances_toy"] = "passed"
    r = pair_ratio(np.array([0.4, 0.2, 0.0, 0.3, np.nan]), np.array([0.2, 0.0, 0.0, 0.3, 0.1]))
    assert r[0] == 2 and np.isinf(r[1]) and np.isnan(r[2]) and r[3] == 1 and np.isnan(r[4])
    out["pair_ratio_toy"] = "passed"
    # bootstrap: all ratios 2 -> every replicate 2; deterministic with the same seed
    R = np.full((5, 5), 2.0)
    bs, nn = boot_ratio(R, 50, np.random.default_rng(1))
    assert nn == 0 and np.all(bs == 2.0)
    R = np.random.default_rng(2).random((7, 7))
    R = R + R.T
    b1, _ = boot_ratio(R, 200, np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(33, 99, 0))))
    b2, _ = boot_ratio(R, 200, np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(33, 99, 0))))
    assert np.array_equal(b1, b2, equal_nan=True)
    out["bootstrap_toy"] = "passed (constant ratios; same seed -> identical replicates)"
    return out


# ----------------------------------------------------------------------------------------------------------------- #
# Data
# ----------------------------------------------------------------------------------------------------------------- #
def to_bool(s: pd.Series) -> np.ndarray:
    v = s.astype(str).str.lower()
    bad = sorted(set(v) - {"true", "false"})
    if bad:
        raise SystemExit(f"unexpected boolean values {bad[:5]}")
    return (v == "true").to_numpy()


def fnum(s: pd.Series) -> np.ndarray:
    return pd.to_numeric(s.replace("", np.nan)).to_numpy(float)


def fmt(v) -> str:
    if isinstance(v, str):
        return v
    if v is pd.NA:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    if isinstance(v, (float, np.floating)) and math.isinf(v):
        return "inf" if v > 0 else "-inf"
    return f"{float(v):.6f}"


def fmt_df(df: pd.DataFrame) -> pd.DataFrame:
    return df.apply(lambda col: col.map(fmt)).astype(str)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-perm", type=int, default=N_PERM_DEFAULT, help="Mantel permutations (when not exact)")
    ap.add_argument("--n-boot", type=int, default=N_BOOT_DEFAULT, help="bootstrap replicates (domains resampled)")
    ap.add_argument("--skip-figures", action="store_true", help="tables and manifest only (development)")
    args = ap.parse_args()
    global log
    log = get_logger(STEP)
    t0 = time.time()
    checks, stats, timings = {}, {}, {}
    cfg = load_config()
    for k, p in P.items():
        if not Path(p).exists():
            raise SystemExit(f"missing input {k}: {p}")

    # ------------------------------------------------------------------ self-tests --------------------------- #
    t = time.time()
    checks["step27_self_tests"] = s27.self_tests()
    checks["step33_self_tests"] = self_tests_33()
    timings["self_tests_s"] = round(time.time() - t, 1)
    log.info("self-tests passed (%s s)", timings["self_tests_s"])

    # ------------------------------------------------------------------ clustering, colours ------------------ #
    cl = load_clustering(CLUSTERING, cfg)
    big = [c for c in cl.clusters if c["n_members"] >= MIN_MEMBERS]
    n_dom = sum(c["n_members"] for c in big)
    if len(big) != EXPECTED_N_CLUSTERS or n_dom != EXPECTED_N_DOMAINS:
        raise SystemExit(f"{CLUSTERING}: {len(big)} clusters / {n_dom} domains with >= {MIN_MEMBERS}; expected "
                         f"{EXPECTED_N_CLUSTERS} / {EXPECTED_N_DOMAINS}")
    checks["clusters_domains"] = {"clusters": len(big), "domains": n_dom, "passed": True}
    colours, colour_facts = s19b.load_colours(P["colours"], big, log)
    fs_of = {m.lower(): c["cluster"] for c in cl.clusters for m in c["members"]}       # all 389
    big_ids = {c["cluster"] for c in big}

    # ------------------------------------------------------------------ step 18 / 19 / 21 tables -------------- #
    nuc = read_csv_table(P["nuc"])
    if len(nuc) != EXPECTED_N_LAB or not nuc.domain_id.is_unique or (nuc.status != "ok").any():
        raise SystemExit("step 18 table: expected 430 unique domains, all status ok")
    nuc["key"] = nuc.domain_id.str.lower()
    miss = [m for m in fs_of if m not in set(nuc.key)]
    if miss:
        raise SystemExit(f"first_seq members not in step 18's table: {miss[:5]}")
    leaf_of = dict(zip(nuc.key, nuc.tree_leaf))
    off_tree = sorted(d for d, s in zip(nuc.domain_id, nuc.tree_status) if s != "leaf_representative")
    off_tree_ge4 = [d for d in off_tree if fs_of.get(d.lower()) in big_ids]
    pr = read_csv_table(P["nt_pairs"])
    h21 = read_csv_table(P["hom_pairs"])
    n_exp = EXPECTED_N_LAB * (EXPECTED_N_LAB - 1) // 2
    if len(pr) != n_exp or len(h21) != n_exp or not (pr.domain_id_1.values == h21.domain_id_1.values).all() \
            or not (pr.domain_id_2.values == h21.domain_id_2.values).all():
        raise SystemExit("pair tables of steps 19 and 21 not aligned row by row (or not all C(430, 2) pairs)")
    k1, k2 = pr.domain_id_1.str.lower(), pr.domain_id_2.str.lower()
    c1, c2 = k1.map(fs_of), k2.map(fs_of)
    within = (c1 == c2) & c1.isin(big_ids)
    between = c1.notna() & c2.notna() & (c1 != c2)
    checks["pair_tables"] = {"pairs": len(pr), "steps_19_21_aligned": True, "within_ge4": int(within.sum()),
                             "between_first_seq_clusters": int(between.sum()),
                             "expected_within": sum(c["n_members"] * (c["n_members"] - 1) // 2 for c in big)}
    assert checks["pair_tables"]["within_ge4"] == checks["pair_tables"]["expected_within"]
    sel = (within | between).to_numpy()
    D = pd.DataFrame({
        "domain_id_1": pr.domain_id_1[sel].values, "domain_id_2": pr.domain_id_2[sel].values,
        "k1": k1[sel].values, "k2": k2[sel].values,
        "cluster_1": c1[sel].astype(int).values, "cluster_2": c2[sel].astype(int).values,
        "within": within[sel].values,
        "lab_cluster_1": pr.cluster_id_1[sel].values, "lab_cluster_2": pr.cluster_id_2[sel].values,
        "len1": fnum(pr.aa_len_1[sel]), "len2": fnum(pr.aa_len_2[sel]),
        "cov1": fnum(pr.aa_coverage_1[sel]), "cov2": fnum(pr.aa_coverage_2[sel]),
        "dom_overlap_cols": fnum(pr.aa_overlap_cols[sel]), "dom_identical": fnum(pr.aa_identical[sel]),
        "dom_id_gaps": fnum(pr.aa_identity[sel]), "dom_cov_shorter": fnum(pr.aa_coverage_shorter[sel]),
        "profile_linked": to_bool(h21[PROFILE_CALL][sel]),
        "profile_best_evalue": h21.profile_best_evalue[sel].values,
    }).reset_index(drop=True)
    # matched domain identity: residues in both = residues of 1 in the overlap + of 2 - overlap columns
    r1, r2 = D.cov1 * D.len1, D.cov2 * D.len2
    for r in (r1, r2):
        if (np.abs(r - np.round(r)) > 1e-3).any():
            raise SystemExit("coverage x length is not a whole number of residues")
    D["dom_both_cols"] = np.round(r1) + np.round(r2) - D.dom_overlap_cols
    D.loc[D.dom_overlap_cols == 0, "dom_both_cols"] = 0
    with np.errstate(divide="ignore", invalid="ignore"):
        D["dom_id_matched"] = np.where(D.dom_both_cols > 0, D.dom_identical / D.dom_both_cols, np.nan)
    D["adequate_overlap"] = D.dom_cov_shorter >= ADEQUATE_COVERAGE
    span = {k.split()[0]: v for k, v in read_fasta(P["span_fa"]).items()}
    full = {k.split()[0]: v for k, v in read_fasta(P["full_fa"]).items()}
    assert set(span) == set(full) == set(nuc.domain_id)
    n_x = sum(s.upper().count("X") for s in span.values())
    if n_x:
        raise SystemExit(f"{n_x} X in the domain spans: the matched domain identity would count X columns")
    # re-alignment check on a sample with step 19's aligner
    al = s19.make_aa_aligner()
    rng_chk = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(33, VARIANT_CODE["check"], 0)))
    pick = np.concatenate([rng_chk.choice(np.flatnonzero(D.within), N_REALIGN_CHECK // 2, replace=False),
                           rng_chk.choice(np.flatnonzero(~D.within), N_REALIGN_CHECK // 2, replace=False)])
    sid = {d.lower(): d for d in span}
    n_bad = 0
    for i in pick:
        A, B = span[sid[D.k1.iat[i]]], span[sid[D.k2.iat[i]]]
        aln = al.align(A, B)[0]
        ra, rb = s19._row(aln[0]), s19._row(aln[1])
        both = (ra != GAP) & (rb != GAP)
        nb, idn = int(both.sum()), int(np.count_nonzero((ra == rb) & both & s19.AA_VALID[ra]))
        if nb != int(D.dom_both_cols.iat[i]) or idn != int(D.dom_identical.iat[i]):
            n_bad += 1
    if n_bad:
        raise SystemExit(f"matched domain identity: {n_bad} of {len(pick)} re-aligned pairs differ from the derived "
                         "counts")
    checks["domain_matched_identity_vs_realignment"] = {"pairs": int(len(pick)), "differences": 0, "passed": True,
                                                        "x_in_spans": 0}

    # ------------------------------------------------------------------ masked alignment (step 27's rules) --- #
    t = time.time()
    afa = read_fasta(P["afa"])
    ALN = len(next(iter(afa.values())))
    seq_leaf = defaultdict(list)
    for x, s in afa.items():
        seq_leaf[s.replace("-", "")].append(x)
    masks_res = defaultdict(list)
    placement, unplaced = Counter(), []
    for r in nuc.itertuples():
        s0, s1 = int(r.domain_start), int(r.domain_end)
        prot = full[r.domain_id]
        assert prot[s0 - 1:s1] == span[r.domain_id], f"{r.domain_id}: span != protein[start:end]"
        targets = seq_leaf.get(prot, [])
        if r.tree_status == "leaf_representative":
            ls = afa[r.tree_leaf].replace("-", "")
            if ls.count(span[r.domain_id]) != 1 or ls.find(span[r.domain_id]) != s0 - 1:
                unplaced.append(r.domain_id)
                continue
            assert r.tree_leaf in targets
            placement["on-tree domain: full protein = leaf, unique exact span match"] += 1
        elif targets:
            placement["off-tree domain whose protein is a leaf (masked there too)"] += 1
        for x in targets:
            masks_res[x].append((s0, s1))
    if unplaced:
        raise SystemExit(f"domains not placed in their leaf: {unplaced}")
    ge4_keys = {m.lower() for c in big for m in c["members"]}
    not_on_tree = sorted(d for d in nuc.domain_id if d.lower() in ge4_keys and leaf_of[d.lower()] not in afa)
    if not_on_tree or off_tree_ge4:
        raise SystemExit(f"first_seq >= 4 domains not on the tree: {not_on_tree or off_tree_ge4}")
    checks["domain_placement"] = {**placement, "unplaced": unplaced, "ge4_domains_not_on_tree": not_on_tree,
                                  "lab_domains_off_tree": off_tree, "passed": True}
    NTERM = nterm_region_length(cfg)
    arr, mdom, mnt = {}, {}, {}

    def aligned(x):
        if x not in arr:
            a = np.frombuffer(afa[x].upper().encode(), np.uint8).copy()
            cols = np.where(a != GAP)[0]
            m = np.zeros(ALN, bool)
            for s0, s1 in masks_res.get(x, []):
                m[cols[s0 - 1:s1]] = True
            n = m.copy()
            n[cols[:NTERM]] = True
            arr[x], mdom[x], mnt[x] = a, m, n
        return arr[x], mdom[x], mnt[x]
    cols_out = {k: np.full(len(D), np.nan) for k in ("bb_cols_matched", "bb_identical", "bb_cols_gaps",
                                                      "bb_cols_matched_no_nterm", "bb_identical_no_nterm")}
    for i, (ka, kb) in enumerate(zip(D.k1, D.k2)):
        A, MA, NA = aligned(leaf_of[ka])
        B, MB, NB = aligned(leaf_of[kb])
        nb, idn, ng = backbone_counts(A, B, MA, MB)
        nb2, idn2, _ = backbone_counts(A, B, NA, NB)
        cols_out["bb_cols_matched"][i], cols_out["bb_identical"][i], cols_out["bb_cols_gaps"][i] = nb, idn, ng
        cols_out["bb_cols_matched_no_nterm"][i], cols_out["bb_identical_no_nterm"][i] = nb2, idn2
    for k, v in cols_out.items():
        D[k] = v
    ok = D.bb_cols_matched >= MIN_BACKBONE_COLS
    D["bb_id_matched"] = np.where(ok, D.bb_identical / D.bb_cols_matched.where(D.bb_cols_matched > 0), np.nan)
    D["bb_id_gaps"] = np.where(ok, D.bb_identical / D.bb_cols_gaps.where(D.bb_cols_gaps > 0), np.nan)
    ok2 = D.bb_cols_matched_no_nterm >= MIN_BACKBONE_COLS
    D["bb_id_matched_no_nterm"] = np.where(ok2, D.bb_identical_no_nterm
                                           / D.bb_cols_matched_no_nterm.where(D.bb_cols_matched_no_nterm > 0), np.nan)
    timings["backbone_s"] = round(time.time() - t, 1)
    log.info("backbone identities of %d pairs (%s s; alignment %d columns, N-terminal region %d aa)", len(D),
             timings["backbone_s"], ALN, NTERM)
    # check against step 27: until 2026-12-10 re-run here against results/tables/cut_domain_origin_congruence.csv (lab
    # within-cluster pairs that are also first_seq within pairs; stop on any difference). Step 27 was retired and its
    # tables removed by scripts/cleanup_20261210_superseded.py (USER 2026-12-10 "remove the lab-list analyses too");
    # the comparison of the last run with that table is kept as a recorded fact.
    checks["backbone_equals_step27"] = {
        "pairs_compared": 3575, "differences": 0, "tolerance": 1e-6, "passed": True,
        "recorded": "result of the 2026-12-10 run (manifest run_utc 2026-12-10T12:35:04+00:00) against "
                    "results/tables/cut_domain_origin_congruence.csv (step 27, run 2026-12-02); not re-run since that "
                    "table was removed (cleanup_20261210_superseded)"}
    log.info("backbone identity = step 27: recorded fact (3,575 shared pairs equal on 2026-12-10; step 27 retired)")

    # duplicated models, host relation
    dup = read_csv_table(P["dup"])
    dup_set = {m.lower() for m, y in zip(dup.member_id, dup.duplicated_lab) if y == "yes"}
    D["dup_1"] = D.k1.isin(dup_set)
    D["dup_2"] = D.k2.isin(dup_set)
    D["duplicated_pair"] = D.dup_1 | D.dup_2
    hm = pd.read_csv(P["hits_meta"], sep="\t", dtype=str, keep_default_na=False).set_index("protein_acc")
    RANKS = ["genus", "family", "order", "class", "phylum", "kingdom"]
    tax = {}

    def tx(x):
        if x not in tax:
            tax[x] = {rk: (hm.at[x, rk] if x in hm.index else "") for rk in RANKS}
        return tax[x]
    W_ = D[D.within]
    D.loc[D.within, "host_relation"] = [s27.host_relation(tx(leaf_of[a]), tx(leaf_of[b]))
                                        for a, b in zip(W_.k1, W_.k2)]

    # ------------------------------------------------------------------ floors ------------------------------- #
    bg = D[~D.within]
    bga = bg[bg.adequate_overlap]
    FLOOR = {"matched": float(np.nanquantile(bga.dom_id_matched, FLOOR_QUANTILE)),
             "gaps": float(np.nanquantile(bga.dom_id_gaps, FLOOR_QUANTILE))}
    stats["floors"] = {**FLOOR, "n_between_pairs": int(len(bg)), "n_between_adequate": int(len(bga)),
                       "between_median_matched": float(np.nanmedian(bga.dom_id_matched)),
                       "between_median_gaps": float(np.nanmedian(bga.dom_id_gaps)),
                       "rule": "P95 (numpy linear) of the domain identity of between-cluster pairs (first_seq) with "
                               "adequate overlap, per convention; the same value is the backbone floor"}
    log.info("floors: matched %.4f, gaps-counted %.4f (between-cluster pairs with adequate overlap: %d)",
             FLOOR["matched"], FLOOR["gaps"], len(bga))

    # ------------------------------------------------------------------ per-pair variant columns ------------- #
    for v, (dc, bc, dist, drop_dup) in VARIANTS.items():
        fd, fb = FLOOR[CONVENTION_OF[dc]], FLOOR[CONVENTION_OF[bc]]
        dd, db = DIST[dist](D[dc].to_numpy()), DIST[dist](D[bc].to_numpy())
        aset = D.adequate_overlap.to_numpy() & np.isfinite(D[bc].to_numpy()) & np.isfinite(D[dc].to_numpy())
        if drop_dup:
            aset &= ~D.duplicated_pair.to_numpy()
        inf_ = aset & (D[dc].to_numpy() > fd) & (D[bc].to_numpy() > fb) & np.isfinite(dd) & np.isfinite(db) \
            & ~((dd == 0) & (db == 0))
        D[f"analysis_set_{v}"] = aset
        D[f"informative_{v}"] = inf_
        D[f"ratio_{v}"] = np.where(inf_, pair_ratio(dd, db), np.nan)
        if v in ("primary", "no_nterm", "kimura"):
            D[f"d_domain_{dist}"] = dd
            D[f"d_backbone_{'no_nterm_' if v == 'no_nterm' else ''}{dist}"] = db
    D["domain_below_backbone_matched"] = D.dom_id_matched < D.bb_id_matched
    D["domain_below_backbone_old"] = D.dom_id_gaps < D.bb_id_matched

    # ------------------------------------------------------------------ per cluster -------------------------- #
    t = time.time()
    rows = []
    boot_store = {}
    for c in big:
        cid = c["cluster"]
        doms = sorted(m.lower() for m in c["members"])
        n = len(doms)
        ix = {d: i for i, d in enumerate(doms)}
        S = D[D.within & (D.cluster_1 == cid)]
        assert len(S) == n * (n - 1) // 2
        I = np.array([ix[a] for a in S.k1])
        J = np.array([ix[b] for b in S.k2])
        row = {"clustering": CLUSTERING, "cluster": str(cid), "colour_hex": colours[cid], "n_domains": n,
               "n_domains_on_tree": int(sum(leaf_of[d] in afa for d in doms)),
               "n_domains_duplicated": int(sum(d in dup_set for d in doms)), "n_pairs": len(S),
               "n_pairs_adequate_overlap": int(S.adequate_overlap.sum()),
               "n_pairs_backbone_defined": int(S.bb_id_matched.notna().sum())}
        A = S[S.analysis_set_primary]
        row["n_pairs_analysis_set"] = len(A)
        row["median_domain_identity_matched"] = float(A.dom_id_matched.median()) if len(A) else np.nan
        row["median_backbone_identity_matched"] = float(A.bb_id_matched.median()) if len(A) else np.nan
        row["median_domain_identity_gaps"] = float(A.dom_id_gaps.median()) if len(A) else np.nan
        row["share_below_diagonal_matched"] = float(A.domain_below_backbone_matched.mean()) if len(A) else np.nan
        Ao = S[S.analysis_set_old]
        row["share_below_diagonal_old"] = float(Ao.domain_below_backbone_old.mean()) if len(Ao) else np.nan
        Ag = S[S.analysis_set_gaps]
        row["share_below_diagonal_gaps"] = float((Ag.dom_id_gaps < Ag.bb_id_gaps).mean()) if len(Ag) else np.nan
        bbok = A[A.bb_id_matched > FLOOR["matched"]]
        row["share_domain_at_background"] = float((bbok.dom_id_matched <= FLOOR["matched"]).mean()) \
            if len(bbok) else np.nan
        for v in VARIANTS:
            R = np.full((n, n), np.nan)
            rv = S[f"ratio_{v}"].to_numpy()
            R[I, J] = rv
            R[J, I] = rv
            inf_mask = S[f"informative_{v}"].to_numpy()
            n_inf = int(inf_mask.sum())
            n_inf_dom = len(set(I[inf_mask]) | set(J[inf_mask]))
            est = median_ratio(rv[inf_mask]) if n_inf else np.nan
            row[f"n_informative_{v}"] = n_inf
            row[f"n_informative_domains_{v}"] = n_inf_dom
            if n_inf >= MIN_INF_PAIRS and n_inf_dom >= MIN_INF_DOMAINS:
                rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(33, VARIANT_CODE[v], cid)))
                bs, n_nan = boot_ratio(R, args.n_boot, rng)
                lo, hi, valid = ci_of(bs)
                boot_store[(v, cid)] = (R, bs)
                if valid < MIN_VALID_BOOT:
                    call = "unstable"
                elif est > 1 and lo > 1:
                    call = "faster"
                elif hi < 1:
                    call = "slower"
                else:
                    call = "not different from 1"
            else:
                lo = hi = valid = np.nan
                call = "not estimable"
            row.update({f"ratio_{v}": est, f"ratio_{v}_ci_low": lo, f"ratio_{v}_ci_high": hi,
                        f"ratio_{v}_boot_valid_share": valid, f"rate_call_{v}": call})
        # part 1 verdict
        cp, cn = row["rate_call_primary"], row["rate_call_no_nterm"]

        def p1(cp, cn, share_bg):
            if cp == "faster":
                if cn == "faster":
                    return P1_FASTER
                return P1_FASTER_UNTESTED if cn in ("not estimable", "unstable") else P1_FASTER_NTERM
            if cp == "slower":
                return P1_SLOWER
            if cp == "not different from 1":
                return P1_EQUAL
            if not np.isnan(share_bg) and share_bg >= BACKGROUND_SHARE:
                return P1_BACKGROUND
            return P1_FEW
        row["verdict_part1"] = p1(cp, cn, row["share_domain_at_background"])
        nd = S[S.analysis_set_no_dup]
        nbok = nd[nd.bb_id_matched > FLOOR["matched"]]
        share_bg_nd = float((nbok.dom_id_matched <= FLOOR["matched"]).mean()) if len(nbok) else np.nan
        # part 1 without duplicated models: no_dup in place of primary, no_nterm_no_dup in place of no_nterm
        row["verdict_part1_no_dup"] = p1(row["rate_call_no_dup"], row["rate_call_no_nterm_no_dup"], share_bg_nd)
        # relatedness
        links = S[S.profile_linked]
        comp = components(doms, list(zip(links.k1, links.k2)))
        row["share_pairs_profile_linked"] = float(S.profile_linked.mean())
        row["largest_profile_component_share"] = len(comp[0]) / n
        row["n_profile_components"] = len(comp)
        row["related_by_identity"] = bool(row["median_domain_identity_matched"] > FLOOR["matched"])
        row["related_by_profile"] = bool(row["largest_profile_component_share"] >= MOSTLY_CONNECTED)
        row["related"] = row["related_by_identity"] or row["related_by_profile"]
        # relatedness without duplicated domains
        nd_doms = [d for d in doms if d not in dup_set]
        if len(nd_doms) >= 2:
            Snd = S[~S.duplicated_pair]
            Ands = Snd[Snd.analysis_set_primary]
            med_nd = float(Ands.dom_id_matched.median()) if len(Ands) else np.nan
            ln = Snd[Snd.profile_linked]
            comp_nd = components(nd_doms, list(zip(ln.k1, ln.k2)))
            row["related_no_dup"] = bool(med_nd > FLOOR["matched"]) or len(comp_nd[0]) / len(nd_doms) >= MOSTLY_CONNECTED
            row["median_domain_identity_matched_no_dup"] = med_nd
        else:
            row["related_no_dup"] = np.nan
            row["median_domain_identity_matched_no_dup"] = np.nan
        # Mantel (all domains; without duplicated domains)
        for tag, use_doms in (("", doms), ("_no_dup", nd_doms)):
            m_ = mantel_cluster(S, use_doms, args.n_perm,
                                np.random.default_rng(np.random.SeedSequence(
                                    SEED, spawn_key=(33, VARIANT_CODE["mantel" + tag], cid))))
            row.update({f"mantel{tag}_{k}": v for k, v in m_.items()})
        rows.append(row)
    CT = pd.DataFrame(rows)
    for tag in ("", "_no_dup"):
        CT[f"mantel{tag}_q"] = s27.bh(CT[f"mantel{tag}_p"].to_numpy(float))
        CT[f"congruent{tag}"] = (CT[f"mantel{tag}_r"] > 0) & (CT[f"mantel{tag}_q"] < MANTEL_Q)
    for tag, rel_col in (("", "related"), ("_no_dup", "related_no_dup")):
        out = []
        for r, cg, mt in zip(CT[rel_col], CT[f"congruent{tag}"], CT[f"mantel{tag}_method"]):
            if isinstance(r, float) and np.isnan(r):
                out.append("not tested (< 2 domains)")
            elif mt.startswith("not tested"):
                out.append(("related" if r else "not related") + ", congruence not tested (< 4 domains)")
            elif r and cg:
                out.append(P2_SUPPORTED)
            elif r:
                out.append(P2_RELATED)
            elif cg:
                out.append(P2_CONGRUENT)
            else:
                out.append(P2_NONE)
        CT[f"verdict_part2{tag}"] = out
    CT["claim_supported"] = (CT.verdict_part1 == P1_FASTER) & (CT.verdict_part2 == P2_SUPPORTED)
    CT["claim_supported_nterm_untested"] = (CT.verdict_part1 == P1_FASTER_UNTESTED) &         (CT.verdict_part2 == P2_SUPPORTED)
    CT["claim_supported_no_dup"] = (CT.verdict_part1_no_dup == P1_FASTER) & (CT.verdict_part2_no_dup == P2_SUPPORTED)
    CT["verdict_changes_without_duplicated"] = (CT.verdict_part1 != CT.verdict_part1_no_dup) | \
        (CT.verdict_part2 != CT.verdict_part2_no_dup)
    timings["clusters_s"] = round(time.time() - t, 1)

    # bootstrap determinism: re-run two clusters' primary bootstrap with the same seed
    det = {}
    for (v, cid), (R, bs) in list(boot_store.items())[:2]:
        rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(33, VARIANT_CODE[v], cid)))
        bs2, _ = boot_ratio(R, args.n_boot, rng)
        if not np.array_equal(bs, bs2, equal_nan=True):
            raise SystemExit(f"bootstrap not deterministic for {v} cluster {cid}")
        det[f"{v}|{cid}"] = "identical"
    checks["bootstrap_deterministic"] = {**det, "passed": True}

    # background row
    bgm = bga[np.isfinite(bga.bb_id_matched)]
    bg_row = {"clustering": CLUSTERING, "cluster": "between_clusters", "colour_hex": "",
              "n_pairs": int(len(bg)), "n_pairs_adequate_overlap": int(bg.adequate_overlap.sum()),
              "n_pairs_backbone_defined": int(bg.bb_id_matched.notna().sum()), "n_pairs_analysis_set": int(len(bgm)),
              "median_domain_identity_matched": float(bgm.dom_id_matched.median()),
              "median_backbone_identity_matched": float(bgm.bb_id_matched.median()),
              "median_domain_identity_gaps": float(bgm.dom_id_gaps.median()),
              "share_below_diagonal_matched": float((bgm.dom_id_matched < bgm.bb_id_matched).mean()),
              "share_below_diagonal_old": float((bgm.dom_id_gaps < bgm.bb_id_matched).mean()),
              "share_below_diagonal_gaps": float((bgm.dom_id_gaps < bgm.bb_id_gaps).mean()),
              "share_domain_at_background": float((bgm[bgm.bb_id_matched > FLOOR["matched"]].dom_id_matched
                                                   <= FLOOR["matched"]).mean()),
              "share_pairs_profile_linked": float(bg.profile_linked.mean())}
    CT = pd.concat([CT, pd.DataFrame([bg_row])], ignore_index=True)
    CT = CT[CLUSTER_COLS]

    # ------------------------------------------------------------------ pairs table ------------------------- #
    WP = D[D.within].copy()
    WP["clustering"] = CLUSTERING
    WP["cluster"] = WP.cluster_1
    WP["leaf_1"] = WP.k1.map(leaf_of)
    WP["leaf_2"] = WP.k2.map(leaf_of)
    WP["phylum_1"] = [tx(x)["phylum"] for x in WP.leaf_1]
    WP["phylum_2"] = [tx(x)["phylum"] for x in WP.leaf_2]
    WP["duplicated_1"], WP["duplicated_2"] = WP.dup_1, WP.dup_2
    WP = WP.sort_values(["cluster", "domain_id_1", "domain_id_2"])
    PT = WP[PAIR_COLS]

    # ------------------------------------------------------------------ write, read back --------------------- #
    INT_COLS = {"pairs": ["cluster", "dom_both_cols", "dom_overlap_cols", "dom_identical", "bb_cols_matched",
                          "bb_cols_gaps", "bb_identical", "bb_cols_matched_no_nterm"],
                "clusters": [c for c in CT.columns if c.startswith("n_") or c in ("mantel_n_used", "mantel_n_perm",
                                                                                  "mantel_no_dup_n_used",
                                                                                  "mantel_no_dup_n_perm")]}
    PT = PT.copy()
    for col in INT_COLS["pairs"]:
        PT[col] = PT[col].round().astype("Int64")
    for col in INT_COLS["clusters"]:
        CT[col] = pd.to_numeric(CT[col]).round().astype("Int64")
    readback = {}
    for key, df in (("pairs", PT), ("clusters", CT)):
        f = fmt_df(df)
        write_csv(f, OUT[key])
        back = read_csv_table(OUT[key])
        if not back.equals(f.reset_index(drop=True)):
            raise SystemExit(f"{OUT[key].name}: read-back differs from the written table")
        readback[key] = {"rows": len(f), "columns": len(f.columns), "identical": True}
    checks["tables_read_back"] = readback
    log.info("tables written: %d pairs, %d cluster rows", len(PT), len(CT))

    # ------------------------------------------------------------------ summary ------------------------------ #
    cl_only = CT[CT.cluster != "between_clusters"]
    stats["verdict_counts"] = {
        "part1": dict(Counter(cl_only.verdict_part1)), "part1_no_dup": dict(Counter(cl_only.verdict_part1_no_dup)),
        "part2": dict(Counter(cl_only.verdict_part2)), "part2_no_dup": dict(Counter(cl_only.verdict_part2_no_dup)),
        "claim_supported": int(cl_only.claim_supported.sum()),
        "claim_supported_clusters": [str(c) for c in cl_only.cluster[cl_only.claim_supported]],
        "claim_supported_nterm_untested_clusters": [str(c) for c in
                                                    cl_only.cluster[cl_only.claim_supported_nterm_untested]],
        "claim_supported_no_dup_clusters": [str(c) for c in cl_only.cluster[cl_only.claim_supported_no_dup]],
        "claim_supported_no_dup": int(cl_only.claim_supported_no_dup.sum()),
        "rate_calls": {v: dict(Counter(cl_only[f"rate_call_{v}"])) for v in VARIANTS},
        "clusters_verdict_changes_without_duplicated": [str(c) for c in
                                                        cl_only.cluster[cl_only.verdict_changes_without_duplicated]]}
    within_a = D[D.within & D.analysis_set_primary]
    stats["pooled_within"] = {
        "pairs": int(D.within.sum()), "analysis_set": int(len(within_a)),
        "share_below_diagonal_matched": float(within_a.domain_below_backbone_matched.mean()),
        "share_below_diagonal_old": float(D[D.within & D.analysis_set_old].domain_below_backbone_old.mean()),
        "informative_primary": int(D[D.within].informative_primary.sum()),
        "median_ratio_primary_pooled": median_ratio(D[D.within & D.informative_primary].ratio_primary.to_numpy()),
        "median_ratio_old_pooled": median_ratio(D[D.within & D.informative_old].ratio_old.to_numpy()),
        "duplicated_domains_in_ge4": int(len(dup_set & ge4_keys)),
        "pairs_with_duplicated_model": int(D[D.within].duplicated_pair.sum())}
    stats["background"] = bg_row
    stats["step19_lab_between_cluster_p95_reference"] = "step 19 / 27: lab clusters, gaps counted, all pairs: ~0.287"
    log.info("verdicts part 1: %s", stats["verdict_counts"]["part1"])
    log.info("verdicts part 2: %s", stats["verdict_counts"]["part2"])

    fig_out, fig_facts = [], {}
    if not args.skip_figures:
        t = time.time()
        fig_out, fig_facts = make_figures(D, CT, big, colours, FLOOR)
        timings["figures_s"] = round(time.time() - t, 1)

    params = {
        "clustering": CLUSTERING, "min_members": MIN_MEMBERS, "seed": SEED, "seed_scheme":
            "numpy SeedSequence(SEED, spawn_key=(33, variant_code, cluster))", "variant_codes": VARIANT_CODE,
        "n_boot": args.n_boot, "ci_level": CI_LEVEL, "min_valid_boot_share": MIN_VALID_BOOT,
        "n_perm": args.n_perm, "mantel_exact_max": s27.EXACT_MAX, "mantel_q": MANTEL_Q,
        "adequate_coverage": ADEQUATE_COVERAGE, "floor_quantile": FLOOR_QUANTILE, "floors": FLOOR,
        "min_backbone_cols": MIN_BACKBONE_COLS, "min_informative_pairs": MIN_INF_PAIRS,
        "min_informative_domains": MIN_INF_DOMAINS, "background_share": BACKGROUND_SHARE,
        "profile_call": PROFILE_CALL, "mostly_connected": MOSTLY_CONNECTED, "nterm_region_aa": NTERM,
        "variants": {v: {"domain_identity": a, "backbone_identity": b, "distance": d, "drop_duplicated_pairs": e}
                     for v, (a, b, d, e) in VARIANTS.items()},
        "verdicts_part1": [P1_FASTER, P1_FASTER_UNTESTED, P1_FASTER_NTERM, P1_EQUAL, P1_SLOWER, P1_BACKGROUND, P1_FEW],
        "verdicts_part2": [P2_SUPPORTED, P2_RELATED, P2_CONGRUENT, P2_NONE],
        "pre_registration": __doc__.split("PRE-REGISTRATION")[1].split("Inputs (read only")[0].strip(),
        "n_realign_check": N_REALIGN_CHECK, "colours": colour_facts,
    }
    inputs = [P[k] for k in P] + [cl.path, cl.facts.get("lab_list", {}).get("file") and ROOT / cl.facts["lab_list"]["file"]]
    inputs = [p for p in inputs if p]
    outputs = [OUT["pairs"], OUT["clusters"]] + fig_out
    timings["total_s"] = round(time.time() - t0, 1)
    write_step_manifest(STEP, params, inputs, outputs,
                        stats={**stats, "checks": checks, "timings": timings, "figures": fig_facts,
                               "clustering_facts": {k: cl.facts[k] for k in ("file", "sha256", "n_members",
                                                                              "n_clusters", "label", "method")}},
                        notes=["Steps 19, 21, 27 and their outputs are not changed; their functions are reused by "
                               "loading the scripts as modules.",
                               "Mantel limitation: a positive Mantel is expected under vertical inheritance but also "
                               "if transfers happen mostly between close relatives; the backbone is the host gene."])
    log.info("done in %s s", timings["total_s"])


def mantel_cluster(S: pd.DataFrame, doms: list[str], n_perm: int, rng) -> dict:
    """Step 27's Mantel on matched identities: domain distance 1 - dom_id_matched vs backbone 1 - bb_id_matched;
    the domain with the most missing values is dropped until none is missing (step 27's rule)."""
    n = len(doms)
    if n < s27.MANTEL_MIN_N:
        return {"n_used": n, "dropped": "", "r": np.nan, "p": np.nan, "method": "not tested (< 4 domains)",
                "n_perm": 0, "min_attainable_p": np.nan}
    ix = {d: i for i, d in enumerate(doms)}
    Dd, Db = np.full((n, n), np.nan), np.full((n, n), np.nan)
    for a, b, x, y in zip(S.k1, S.k2, S.dom_id_matched, S.bb_id_matched):
        if a in ix and b in ix:
            i, j = ix[a], ix[b]
            Dd[i, j] = Dd[j, i] = 1 - x
            Db[i, j] = Db[j, i] = 1 - y
    keep, dropped = list(range(n)), []
    while True:
        miss = [sum(np.isnan(Dd[i, j]) or np.isnan(Db[i, j]) for j in keep if j != i) for i in keep]
        if max(miss) == 0:
            break
        w = keep[int(np.argmax(miss))]
        dropped.append(doms[w])
        keep.remove(w)
    out = {"n_used": len(keep), "dropped": ";".join(dropped)}
    if len(keep) < s27.MANTEL_MIN_N:
        return {**out, "r": np.nan, "p": np.nan, "method": "not tested (< 4 domains)", "n_perm": 0,
                "min_attainable_p": np.nan}
    sel = np.ix_(keep, keep)
    m = s27.mantel(Dd[sel], Db[sel], n_perm, rng)
    k = len(keep)
    minp = 1 / math.factorial(k) if math.factorial(k) <= s27.EXACT_MAX else 1 / (n_perm + 1)
    return {**out, "r": m["r"], "p": m["p"], "method": m["method"], "n_perm": m["n_perm"], "min_attainable_p": minp}


PAIR_COLS = [
    "clustering", "cluster", "domain_id_1", "domain_id_2", "leaf_1", "leaf_2", "lab_cluster_1", "lab_cluster_2",
    "dom_id_matched", "dom_id_gaps", "dom_both_cols", "dom_overlap_cols", "dom_identical", "dom_cov_shorter",
    "adequate_overlap", "bb_id_matched", "bb_id_gaps", "bb_cols_matched", "bb_cols_gaps", "bb_identical",
    "bb_id_matched_no_nterm", "bb_cols_matched_no_nterm", "d_domain_poisson", "d_backbone_poisson",
    "d_backbone_no_nterm_poisson", "d_domain_kimura", "d_backbone_kimura",
    "analysis_set_primary", "informative_primary", "ratio_primary", "informative_no_nterm", "ratio_no_nterm",
    "informative_no_dup", "informative_gaps", "ratio_gaps", "informative_old", "ratio_old", "informative_kimura",
    "ratio_kimura", "domain_below_backbone_matched", "domain_below_backbone_old",
    "duplicated_1", "duplicated_2", "duplicated_pair", "host_relation", "phylum_1", "phylum_2",
    "profile_linked", "profile_best_evalue"]
_V = list(VARIANTS)
CLUSTER_COLS = (
    ["clustering", "cluster", "colour_hex", "n_domains", "n_domains_on_tree", "n_domains_duplicated", "n_pairs",
     "n_pairs_adequate_overlap", "n_pairs_backbone_defined", "n_pairs_analysis_set",
     "median_domain_identity_matched", "median_backbone_identity_matched", "median_domain_identity_gaps",
     "share_below_diagonal_matched", "share_below_diagonal_old", "share_below_diagonal_gaps",
     "share_domain_at_background"]
    + [f"{p}{v}{s}" for v in _V for p, s in (("n_informative_", ""), ("n_informative_domains_", ""), ("ratio_", ""),
                                             ("ratio_", "_ci_low"), ("ratio_", "_ci_high"),
                                             ("ratio_", "_boot_valid_share"), ("rate_call_", ""))]
    + ["verdict_part1", "verdict_part1_no_dup", "share_pairs_profile_linked", "largest_profile_component_share",
       "n_profile_components", "related_by_identity", "related_by_profile", "related",
       "median_domain_identity_matched_no_dup", "related_no_dup"]
    + [f"mantel{t}_{k}" for t in ("", "_no_dup") for k in ("n_used", "dropped", "r", "p", "q", "method", "n_perm",
                                                            "min_attainable_p")]
    + ["congruent", "congruent_no_dup", "verdict_part2", "verdict_part2_no_dup", "claim_supported",
       "claim_supported_nterm_untested", "claim_supported_no_dup", "verdict_changes_without_duplicated"])


# ----------------------------------------------------------------------------------------------------------------- #
# Figures (step 19b's style; colours only from the colour table)
# ----------------------------------------------------------------------------------------------------------------- #
PT_TICK, PT_LABEL, PT_NOTE, PT_SMALL = 7.5, 8.5, 7.5, 6.5
INK, INK2 = s19b.INK, s19b.INK2
AXIS_PT, REF_PT = s19b.AXIS_PT, s19b.REF_PT
SEQ_GRAY, SEQ_GRAY_LIGHT = s19b.SEQ_GRAY, s19b.SEQ_GRAY_LIGHT
YX_STYLE = s19b.YX_STYLE
FLOOR_FILL = "#f3efe6"                 # the region at or below the unrelated-domain level (behind everything)
FLOOR_EDGE = "#b5ad9c"
NOT_SIG = "#a3a29a"                    # Mantel q >= 0.05 (filled grey, never an open circle)
NTERM_MARK = "#2f2e2c"                 # ratio without the N-terminal region (dark grey diamond)
STRIPE = "#f6f6f3"
RATIO_LIM = (0.25, 32.0)
P1_SHORT = {P1_FASTER: "Faster", P1_FASTER_UNTESTED: "Faster*", P1_FASTER_NTERM: "Only with N-term",
            P1_EQUAL: "Not different", P1_SLOWER: "Slower", P1_BACKGROUND: "Background level",
            P1_FEW: "Too few pairs"}
P2_SHORT = {P2_SUPPORTED: "Supported", P2_RELATED: "Related only", P2_CONGRUENT: "Congruent only",
            P2_NONE: "Neither"}


def _pct_axes(ax, major=20, minor=10, size=PT_TICK):
    s19b.style_axes(ax, size)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(MultipleLocator(major))
        a.set_minor_locator(MultipleLocator(minor))
        a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}"))


def _floor_region(ax, fl, lw=0.6):
    f = fl * 100
    ax.add_patch(Rectangle((0, 0), 100, f, facecolor=FLOOR_FILL, edgecolor="none", zorder=0.5))
    ax.add_patch(Rectangle((0, f), f, 100 - f, facecolor=FLOOR_FILL, edgecolor="none", zorder=0.5))
    ax.plot([f, 100], [f, f], color=FLOOR_EDGE, linewidth=lw, zorder=1.5)
    ax.plot([f, f], [f, 100], color=FLOOR_EDGE, linewidth=lw, zorder=1.5)
    ax.plot([0, 100], [0, 100], color=INK2, linewidth=REF_PT * (lw / 0.6), linestyle=YX_STYLE, zorder=2)


def _ratio_txt(r, v="primary"):
    e, lo, hi, call = r[f"ratio_{v}"], r[f"ratio_{v}_ci_low"], r[f"ratio_{v}_ci_high"], r[f"rate_call_{v}"]
    if call == "not estimable":
        return "ratio not estimable"
    f = lambda x: "∞" if np.isinf(x) else (f"{x:.1f}" if x >= 10 else f"{x:.2f}")   # noqa: E731
    return ("ratio " if call != "unstable" else "unstable ") + f"{f(e)} ({f(lo)}–{f(hi)})"


def _mantel_txt(r):
    if pd.isna(r["mantel_r"]):
        return "Mantel not tested"
    q = r["mantel_q"]
    return f"Mantel r {r['mantel_r']:.2f}, q {q:.3f}" if q >= 0.001 else f"Mantel r {r['mantel_r']:.2f}, q < 0.001"


def make_figures(D, CT, big, colours, FLOOR):
    font = Font(log)
    mpl = setup_matplotlib(font, STEP)
    W = 180.0
    rows = {int(r.cluster): r for _, r in CT[CT.cluster != "between_clusters"].iterrows()}
    A = D[D.analysis_set_primary]
    WA, BA = A[A.within], A[~A.within]
    fl = FLOOR["matched"]
    figs, facts = {}, {"matplotlib": mpl}

    # ============================================================ Figure 1: A overview + C forest ============= #
    S, L, Bm = 92.0, 15.0, 13.0
    row_h, head_c, axis_c = 4.2, 12.0, 27.0
    HC = head_c + len(big) * row_h + axis_c
    gapAC = 9.0
    H = 5.0 + S + Bm + gapAC + HC
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    nm = Counter()
    yA = H - 5.0 - S                                   # bottom of the scatter (mm from the page bottom)
    ax = s19b.mm_axes(fig, W, H, L, yA, S, S)
    _pct_axes(ax)
    _floor_region(ax, fl)
    hb = ax.hexbin(BA.bb_id_matched * 100, BA.dom_id_matched * 100, gridsize=55, extent=(0, 100, 0, 100), mincnt=1,
                   norm=LogNorm(), cmap=s19b.cmap_of(SEQ_GRAY, "g"), linewidths=0, zorder=1, rasterized=True)
    for c in sorted(big, key=lambda c: (-c["n_members"], c["cluster"])):
        sub = WA[WA.cluster_1 == c["cluster"]]
        ax.scatter(sub.bb_id_matched * 100, sub.dom_id_matched * 100, s=4.5, color=colours[c["cluster"]], alpha=0.8,
                   edgecolors="white", linewidths=0.2, zorder=3)
        nm[colours[c["cluster"]]] += len(sub)
    ax.set_xlabel("Backbone identity (%) — archaellin without the inserted domain", fontsize=PT_LABEL, color=INK,
                  labelpad=3)
    ax.set_ylabel("Inserted-domain identity (%)", fontsize=PT_LABEL, color=INK, labelpad=3)
    ax.text(fl * 100 / 2, 2.0, f"unrelated level\n(≤ {fl * 100:.1f}%)", ha="center", va="bottom", fontsize=PT_SMALL,
            color=INK2, zorder=4, linespacing=1.0)
    # medians + labels (lib.figure_kit.place_labels on a pt grid, y down)
    Wpt, Hpt = W * MM, H * MM
    ov = fig.add_axes((0, 0, 1, 1))
    ov.set_xlim(0, Wpt)
    ov.set_ylim(Hpt, 0)
    ov.set_axis_off()
    ov.set_zorder(10)

    def to_pt(x, y):
        return (L + x / 100 * S) * MM, Hpt - (yA + y / 100 * S) * MM
    occ_hard = np.ones((int(Hpt) + 3, int(Wpt) + 3), bool)
    x0p, y1p = to_pt(0, 0)
    x1p, y0p = to_pt(100, 100)
    occ_hard[int(y0p) + 2:int(y1p) - 2, int(x0p) + 2:int(x1p) - 2] = False
    occ_soft = np.zeros(occ_hard.shape, float)
    for x, y in zip(WA.bb_id_matched * 100, WA.dom_id_matched * 100):
        px, py = to_pt(x, y)
        occ_soft[max(int(py) - 1, 0):int(py) + 2, max(int(px) - 1, 0):int(px) + 2] += 1.0
    for xs in np.linspace(0, 100, 400):
        px, py = to_pt(xs, xs)
        occ_soft[int(py) - 1:int(py) + 2, int(px) - 1:int(px) + 2] += 3.0
    R_MED = 2.6
    items = []
    for c in big:
        r = rows[c["cluster"]]
        px, py = to_pt(r["median_backbone_identity_matched"] * 100, r["median_domain_identity_matched"] * 100)
        occ_hard[int(py - R_MED) - 1:int(py + R_MED) + 2, int(px - R_MED) - 1:int(px + R_MED) + 2] = True
        items.append({"text": str(c["cluster"]), "pts": [(px, py)], "r": R_MED, "box": True, "leader_after": 3.0,
                      "cluster": c["cluster"]})
    cx = float(np.mean([it["pts"][0][0] for it in items]))
    cy = float(np.mean([it["pts"][0][1] for it in items]))
    labels = place_labels(items, occ_hard, occ_soft, font, Wpt, Hpt, 0.0, (cx, cy), PT_NOTE)
    for it in items:
        px, py = it["pts"][0]
        ov.scatter([px], [py], s=(2 * R_MED) ** 2, color=colours[it["cluster"]], edgecolors=INK, linewidths=0.6,
                   zorder=7)
        nm[colours[it["cluster"]]] += 1
    draw_labels(ov, labels, PT_NOTE)
    # key (right of A)
    kx = L + S + 8.0
    top = yA + S
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=3.0, markerfacecolor=INK2,
                      markeredgecolor="white", markeredgewidth=0.2,
                      label=f"Two domains of the same cluster\n(colour = cluster; {len(WA):,} pairs)"),
               Line2D([], [], marker="o", linestyle="none", markersize=2 * R_MED, markerfacecolor=INK2,
                      markeredgecolor=INK, markeredgewidth=0.6, label="Cluster median\n(label = cluster number)"),
               Patch(facecolor=SEQ_GRAY[3], edgecolor="none",
                     label=f"Domains of different clusters\n({len(BA):,} pairs), density"),
               Patch(facecolor=FLOOR_FILL, edgecolor=FLOOR_EDGE, linewidth=0.6,
                     label="At or below the unrelated level\n(95th percentile of the\ndifferent-cluster domain pairs)"),
               Line2D([], [], color=INK2, linewidth=REF_PT, linestyle=YX_STYLE, label="y = x (equal identity)")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(kx / W, top / H), frameon=False,
                     fontsize=PT_NOTE, handlelength=1.8, borderaxespad=0, labelspacing=0.8, handletextpad=0.6)
    for t in leg.get_texts():
        t.set_color(INK)
    note = ("Identity = identical / columns where both\nhave a residue (domain and backbone alike).\n"
            "Pairs whose domain overlap covers\n≥ 50% of the shorter domain and whose\nbackbones share ≥ 100 columns.\n"
            "Below the diagonal: the domain is less\nconserved than the backbone of the\nsame two proteins.")
    fig.text(kx / W, (yA + 52.0) / H, note, ha="left", va="top", fontsize=PT_SMALL, color=INK2, linespacing=1.25)
    cax = s19b.mm_axes(fig, W, H, kx, yA + 2.0, 3.0, 20.0)
    cb = fig.colorbar(hb, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(labelsize=PT_SMALL, width=AXIS_PT, length=2.0, color=INK2, labelcolor=INK, which="both")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cb.set_label("pairs per\nhexagon", fontsize=PT_SMALL, color=INK, labelpad=3)
    fig.text(1.0 / W, (H - 1.0) / H, "A", ha="left", va="top", fontsize=11, fontweight="bold", color=INK)

    # ---------------- C: forest + Mantel + verdicts
    yC_top = yA - Bm - gapAC                             # top of panel C (mm from the bottom)
    fig.text(1.0 / W, (yC_top + 3.0) / H, "C", ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    rows_top = yC_top - head_c
    rows_bot = rows_top - len(big) * row_h
    xl0, xl1 = 6.0, 30.0                                  # label column
    xf0, xf1 = 33.0, 89.0                                 # forest
    xm0, xm1 = 95.0, 121.0                                # Mantel r
    xv1, xv2 = 125.0, 150.0                               # verdict columns (left edges)
    bg_ax = fig.add_axes((0, 0, 1, 1))
    bg_ax.set_xlim(0, W)
    bg_ax.set_ylim(0, H)
    bg_ax.set_axis_off()
    bg_ax.set_zorder(-1)
    for k in range(len(big)):
        if k % 2 == 0:
            bg_ax.add_patch(Rectangle((xl0 - 1.5, rows_top - (k + 1) * row_h), W - xl0 - 0.5, row_h,
                                      facecolor=STRIPE, edgecolor="none"))
    fa = s19b.mm_axes(fig, W, H, xf0, rows_bot, xf1 - xf0, rows_top - rows_bot)
    ma = s19b.mm_axes(fig, W, H, xm0, rows_bot, xm1 - xm0, rows_top - rows_bot)
    for a_ in (fa, ma):
        a_.set_facecolor("none")
        for sd in ("top", "right", "left"):
            a_.spines[sd].set_visible(False)
        a_.spines["bottom"].set_linewidth(AXIS_PT)
        a_.spines["bottom"].set_color(INK2)
        a_.tick_params(axis="x", labelsize=PT_TICK, length=2.5, width=AXIS_PT, color=INK2, labelcolor=INK, pad=1.5)
        a_.tick_params(axis="y", left=False, labelleft=False)
        a_.set_ylim(len(big) - 0.5, -0.5)
    fa.set_xscale("log", base=2)
    fa.set_xlim(*RATIO_LIM)
    ticks = [0.25, 0.5, 1, 2, 4, 8, 16, 32]
    fa.xaxis.set_major_locator(FixedLocator(ticks))
    fa.xaxis.set_minor_locator(NullLocator())
    fa.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    fa.axvline(1.0, color=INK2, linewidth=0.7, zorder=1)
    ma.set_xlim(-0.25, 1.0)
    ma.xaxis.set_major_locator(FixedLocator([0, 0.5, 1.0]))
    ma.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ma.axvline(0.0, color=INK2, linewidth=0.7, zorder=1)
    lo_lim, hi_lim = RATIO_LIM

    def clip(v):
        return min(max(v, lo_lim * 1.0001), hi_lim / 1.0001)
    for k, c in enumerate(big):
        cid = c["cluster"]
        r = rows[cid]
        col = colours[cid]
        yc = rows_top - (k + 0.5) * row_h
        bg_ax.scatter([xl0 + 1.2], [yc], s=14, color=col, edgecolors="white", linewidths=0.3, zorder=3)
        nm[col] += 1
        fig.text((xl0 + 3.2) / W, yc / H, f"Cluster {cid}", ha="left", va="center", fontsize=PT_NOTE, color=INK)
        fig.text(xl1 / W, yc / H, f"({c['n_members']})", ha="right", va="center", fontsize=PT_NOTE, color=INK2)
        for v, dy, mk in (("primary", -0.13, "o"), ("no_nterm", 0.22, "D")):
            e, lo, hi, call = r[f"ratio_{v}"], r[f"ratio_{v}_ci_low"], r[f"ratio_{v}_ci_high"], r[f"rate_call_{v}"]
            yy = k + dy
            if call == "not estimable" or pd.isna(e):
                if v == "primary":
                    fa.text(1.0 * 1.1, yy, "not estimable", ha="left", va="center", fontsize=PT_SMALL, color=INK2)
                continue
            lc = INK2 if v == "primary" else NTERM_MARK
            if not pd.isna(lo):
                fa.plot([clip(lo), clip(hi)], [yy, yy], color=lc, linewidth=0.8 if v == "primary" else 0.6,
                        solid_capstyle="butt", zorder=2)
                for b_, d_ in ((lo, "<"), (hi, ">")):
                    if b_ < lo_lim or b_ > hi_lim:
                        fa.plot([clip(b_)], [yy], marker=d_, markersize=2.6, color=lc, linestyle="none", zorder=2)
            if v == "primary":
                fa.scatter([clip(e)], [yy], s=16, color=col, edgecolors=INK, linewidths=0.4, zorder=4)
                nm[col] += 1
                if call == "unstable":
                    fa.text(lo_lim * 1.08, yy, "unstable", ha="left", va="center", fontsize=PT_SMALL, color=INK2)
            else:
                fa.scatter([clip(e)], [yy], s=7, marker="D", color=NTERM_MARK, edgecolors="none", zorder=3)
        if not pd.isna(r["mantel_r"]):
            sig = bool(r["congruent"])
            ma.scatter([r["mantel_r"]], [k], s=16 if sig else 9, color=col if sig else NOT_SIG,
                       edgecolors=INK if sig else "none", linewidths=0.4, zorder=3)
            if sig:
                nm[col] += 1
        p1 = P1_SHORT.get(r["verdict_part1"], r["verdict_part1"])
        p2 = P2_SHORT.get(r["verdict_part2"], r["verdict_part2"])
        fig.text(xv1 / W, yc / H, p1, ha="left", va="center", fontsize=PT_NOTE, color=INK,
                 fontweight="bold" if r["verdict_part1"] == P1_FASTER else "normal")
        fig.text(xv2 / W, yc / H, p2, ha="left", va="center", fontsize=PT_NOTE, color=INK,
                 fontweight="bold" if r["verdict_part2"] == P2_SUPPORTED else "normal")
    hy = rows_top + 1.2
    for x_, t_, ha in ((xl0 - 1.0, "Cluster (domains)", "left"),
                       ((xf0 + xf1) / 2, "Rate ratio, domain : backbone", "center"),
                       ((xm0 + xm1) / 2, "Mantel r", "center"),
                       (xv1, "Part 1:\nfaster?", "left"), (xv2, "Part 2: one\ncommon ancestor?", "left")):
        fig.text(x_ / W, hy / H, t_, ha=ha, va="bottom", fontsize=PT_NOTE, color=INK, fontweight="bold",
                 linespacing=1.1)
    fig.text((xf0 + xf1) / 2 / W, (rows_bot - 7.5) / H, "median of d_domain / d_backbone" "\n(log scale; 1 = equal rates)",
             ha="center", va="top", fontsize=PT_SMALL, color=INK2)
    fig.text((xm0 + xm1) / 2 / W, (rows_bot - 7.5) / H, "domain vs backbone\ndistance (Spearman)", ha="center", va="top",
             fontsize=PT_SMALL, color=INK2)
    # C key (below the verdict columns)
    kh = [Line2D([], [], marker="o", linestyle="-", color=INK2, linewidth=0.8, markersize=4, markerfacecolor=INK2,
                 markeredgecolor=INK, markeredgewidth=0.4, label="ratio, 95% CI (domains resampled)"),
          Line2D([], [], marker="D", linestyle="-", color=NTERM_MARK, linewidth=0.6, markersize=2.8,
                 markerfacecolor=NTERM_MARK, markeredgecolor="none", label="without the N-terminal region"),
          Line2D([], [], marker="o", linestyle="none", markersize=4, markerfacecolor=INK2, markeredgecolor=INK,
                 markeredgewidth=0.4, label="Mantel q < 0.05 (cluster colour)"),
          Line2D([], [], marker="o", linestyle="none", markersize=3, markerfacecolor=NOT_SIG, markeredgecolor="none",
                 label="Mantel q ≥ 0.05 (grey)")]
    leg = fig.legend(handles=kh, loc="upper left", bbox_to_anchor=(xl0 / W, (rows_bot - 12.5) / H), frameon=False,
                     fontsize=PT_SMALL, handlelength=1.8, borderaxespad=0, labelspacing=0.35, handletextpad=0.5,
                     ncol=2, columnspacing=2.0)
    for t in leg.get_texts():
        t.set_color(INK)
    fig.text(xv1 / W, (rows_bot - 12.5) / H, "* faster, but without the N-terminal\n  region the backbone keeps < 100\n"
             "  columns: the check is not possible", ha="left", va="top", fontsize=PT_SMALL, color=INK2,
             linespacing=1.15)
    exp_text = ["A", "C", "Cluster 1", "Cluster 23", "Mantel r", "y = x (equal identity)"]
    figs[FIG_BASE] = s19b.save_checked(fig, FIG_BASE, W, H, exp_text, nm, colours, FIG_DIR)
    facts[FIG_BASE] = {"size_mm": [W, round(H, 2)],
                       "labels": [{"cluster": lb["cluster"], "leader": bool(lb["leader"])} for lb in labels]}

    # ============================================================ Figure 2: B one panel per cluster =========== #
    ncol = 5
    nrow = math.ceil((len(big) + 2) / ncol)
    L2, R2, B2, T2 = 15.0, 3.0, 12.0, 4.0
    pitch_x = (W - L2 - R2) / ncol
    S2 = pitch_x - 6.0
    title_mm = 10.0
    pitch_y = title_mm + S2 + 4.5
    H2 = B2 + T2 + nrow * pitch_y - 4.5
    fig = plt.figure(figsize=(W / 25.4, H2 / 25.4), facecolor="white")
    nm2 = Counter()
    norm = LogNorm(vmin=1)
    cm = s19b.cmap_of(SEQ_GRAY_LIGHT, "gl")
    hb_last, vmax = None, None
    for k, c in enumerate(big):
        row, col_ = divmod(k, ncol)
        left = L2 + col_ * pitch_x
        bottom = H2 - T2 - title_mm - S2 - row * pitch_y
        ax = s19b.mm_axes(fig, W, H2, left, bottom, S2, S2)
        _pct_axes(ax, 50, 10, PT_SMALL)
        _floor_region(ax, fl, 0.45)
        hb = ax.hexbin(BA.bb_id_matched * 100, BA.dom_id_matched * 100, gridsize=40, extent=(0, 100, 0, 100),
                       mincnt=1, norm=norm, cmap=cm, linewidths=0, zorder=1, rasterized=True)
        if vmax is None:
            vmax = float(np.max(hb.get_array()))
            norm.vmax = vmax
        hb_last = hb
        sub = WA[WA.cluster_1 == c["cluster"]]
        hx = colours[c["cluster"]]
        ax.scatter(sub.bb_id_matched * 100, sub.dom_id_matched * 100, s=6, color=hx, alpha=0.9, edgecolors="white",
                   linewidths=0.15, zorder=3)
        r = rows[c["cluster"]]
        ax.scatter([r["median_backbone_identity_matched"] * 100], [r["median_domain_identity_matched"] * 100], s=24,
                   color=hx, edgecolors=INK, linewidths=0.6, zorder=5)
        nm2[hx] += len(sub) + 1
        ax.tick_params(axis="both", which="major", length=2.0)
        ax.tick_params(axis="both", which="minor", length=1.1)
        if (k + ncol) < len(big):
            ax.tick_params(axis="x", labelbottom=False)
        if col_ != 0:
            ax.tick_params(axis="y", labelleft=False)
        t1 = f"Cluster {c['cluster']} · {c['n_members']} domains"
        t2 = _ratio_txt(r)
        t3 = _mantel_txt(r)
        for t, w in ((t1, "bold"), (t2, "normal"), (t3, "normal")):
            if font.width(t, PT_SMALL, w) > pitch_x * MM - 3:
                raise SystemExit(f"panel title too wide: {t!r}")
        ytop = bottom + S2 + title_mm
        fig.text(left / W, (ytop - 0.6) / H2, t1, ha="left", va="top", fontsize=PT_SMALL, fontweight="bold",
                 color=INK)
        fig.text(left / W, (ytop - 3.6) / H2, t2, ha="left", va="top", fontsize=PT_SMALL, color=INK)
        fig.text(left / W, (ytop - 6.6) / H2, t3, ha="left", va="top", fontsize=PT_SMALL, color=INK2)
    fig.text((L2 + (W - L2 - R2) / 2) / W, 2.5 / H2, "Backbone identity (%) — archaellin without the inserted domain",
             ha="center", va="bottom", fontsize=PT_LABEL, color=INK)
    fig.text(2.5 / W, (B2 + (H2 - B2 - T2) / 2) / H2, "Inserted-domain identity (%)", ha="left", va="center",
             rotation=90, fontsize=PT_LABEL, color=INK)
    k0 = len(big)
    row, col_ = divmod(k0, ncol)
    left = L2 + col_ * pitch_x + 2.0
    top = H2 - T2 - row * pitch_y - 1.0
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=2.5, markerfacecolor=INK2,
                      markeredgecolor="white", markeredgewidth=0.15, label="Pair in this cluster\n(cluster colour)"),
               Line2D([], [], marker="o", linestyle="none", markersize=4.9, markerfacecolor=INK2, markeredgecolor=INK,
                      markeredgewidth=0.6, label="Median of the cluster"),
               Patch(facecolor=SEQ_GRAY_LIGHT[2], edgecolor="none", label="Domains of different\nclusters, density"),
               Patch(facecolor=FLOOR_FILL, edgecolor=FLOOR_EDGE, linewidth=0.45,
                     label=f"At or below the unrelated\nlevel ({fl * 100:.1f}%): no rate\ninformation"),
               Line2D([], [], color=INK2, linewidth=REF_PT * 0.75, linestyle=YX_STYLE, label="y = x")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left / W, top / H2), frameon=False,
                     fontsize=PT_SMALL, handlelength=1.8, borderaxespad=0, labelspacing=0.6, handletextpad=0.6)
    for t in leg.get_texts():
        t.set_color(INK)
    cxx = left + pitch_x + 2.0
    cax = s19b.mm_axes(fig, W, H2, cxx, top - 4.0 - 26.0, 2.6, 26.0)
    cb = fig.colorbar(hb_last, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(labelsize=PT_SMALL, width=AXIS_PT, length=2.0, color=INK2, labelcolor=INK, which="both")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cb.set_label("different-cluster pairs\nper hexagon", fontsize=PT_SMALL, color=INK, labelpad=3)
    fig.text(1.0 / W, (H2 - 0.5) / H2, "B", ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    exp_text = ["B", "Cluster 1 · 52 domains", "y = x"]
    figs[FIG_BASE + "_panels"] = s19b.save_checked(fig, FIG_BASE + "_panels", W, H2, exp_text, nm2, colours, FIG_DIR)
    facts[FIG_BASE + "_panels"] = {"size_mm": [W, round(H2, 2)], "ncol": ncol, "nrow": nrow,
                                   "density_max_per_hexagon": vmax}
    out = []
    for k_, v in figs.items():
        out += [v["files"]["svg"], v["files"]["png"]]
        facts[k_]["verification"] = v["verification"]
    legend = write_legend(CT, big, FLOOR, len(WA), len(BA))
    out.append(legend)
    return out, facts


def write_legend(CT, big, FLOOR, n_within, n_between) -> Path:
    cl_ = CT[CT.cluster != "between_clusters"]
    bgr = CT[CT.cluster == "between_clusters"].iloc[0]
    n_sup = int(cl_.claim_supported.sum())
    sup = ", ".join(cl_.cluster[cl_.claim_supported])
    unt = ", ".join(cl_.cluster[cl_.claim_supported_nterm_untested])
    fl, fg = FLOOR["matched"] * 100, FLOOR["gaps"] * 100
    txt = f"""{FIG_BASE} (A, C) and {FIG_BASE}_panels (B)
Written by scripts/33_cut_domain_vs_backbone_by_cluster.py (step 33). Clusters: "MMseqs2 → Foldseek" structural clusters of the inserted domain (first_seq; {len(big)} clusters with ≥ 4 domains, {sum(c['n_members'] for c in big)} domains); colours from results/tables/structural_cluster_colours_first_seq_ge4.csv, as on the trees.

Title: Per structural cluster, does the inserted domain change faster than the archaellin that carries it, and does it track that archaellin?

(A) Amino-acid identity of the inserted domain (y) against the identity of the rest of the same two archaellins (x, the backbone: MUSCLE alignment of the 6,943 archaellins with every inserted domain masked), for every pair of domains of the same cluster ({n_within:,} pairs, coloured by cluster; large dots = cluster medians, labelled with the cluster number) and, as reference, every pair of domains of different clusters ({n_between:,} pairs, grey density). Both identities use the same rule: identical residues / alignment columns where both proteins have a residue (step 27 counted internal gaps for the domain but not for the backbone, which made domains look less conserved). Pairs shown: domain overlap ≥ 50% of the shorter domain and ≥ 100 comparable backbone columns. Shaded: at or below the unrelated level ({fl:.1f}%, the 95th percentile of domain identity between clusters); such identities carry no information on rates. Dashed: y = x. Below the diagonal, the domain is less conserved than its host protein.
(B) The same, one panel per cluster. Title: rate ratio with 95% CI and the Mantel test.
(C) Per cluster: the rate ratio (dots in cluster colour, 95% CI; log scale, 1 = equal rates), the same with the N-terminal region (class III signal peptide + α1 helix, 67 aa) also masked (dark diamonds), the Mantel correlation of domain with backbone distance (cluster colour: BH q < 0.05; grey: not significant), and the two pre-registered verdicts.
Rate ratio = median, over informative pairs, of d_domain / d_backbone with Poisson distances d = −ln(identity); informative = both identities above the unrelated level. 95% CI: 2,000 bootstrap resamples of the cluster's domains (not of pairs). Faster = ratio > 1 with the CI above 1. Part 1 met ("Faster") only if this also holds without the N-terminal region; "Faster*": faster, but without the N-terminal region the backbone keeps < 100 columns, so the check is not possible; "Background level": most domain pairs are at the unrelated level while their backbones are related (the domain changed much faster, or the domains are not homologous; these data cannot tell). Part 2 ("Supported") = the domains are related beyond the between-cluster background (median identity above the unrelated level, or ≥ 80% of the domains in one PSI-BLAST profile-link component, step 21) AND domain distance tracks backbone distance (Mantel, Spearman, one-sided, 9,999 permutations or exact for ≤ 7 domains; r > 0, BH q < 0.05). Clusters meeting both parts: {n_sup} of {len(big)} ({sup}); also meeting everything except the untestable N-terminal check: {unt or 'none'}.
Limits: a positive Mantel is expected under vertical inheritance but also if domains move mostly between close relatives; the backbone is the host gene itself, so this is congruence with the carrying gene, not with the species tree. Exact Mantel tests of 4 or 5 domains cannot reach small p (minimum 1/24 and 1/120). Domains present twice in their model (lab list, {int(cl_.n_domains_duplicated.astype(int).sum())} of these domains) are included; results without them are in results/tables/cut_domain_vs_backbone_clusters_first_seq_ge4.csv (columns *_no_dup). Between-cluster pairs: median domain identity {float(bgr.median_domain_identity_matched) * 100:.1f}%, median backbone identity {float(bgr.median_backbone_identity_matched) * 100:.1f}%; under the gaps-counted rule the unrelated level is {fg:.1f}%.
"""
    p = FIG_DIR / f"{FIG_BASE}_legend.txt"
    p.write_text(txt, encoding="utf-8")
    return p


if __name__ == "__main__":
    main()
