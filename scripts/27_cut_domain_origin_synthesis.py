"""Step 27: did the cut insertion domains of the archaellins arise once and get inherited (founder effect), arise once
and spread sideways, or arise several times independently (convergence)? Synthesis of the tree evidence (step 26) and
the domain evidence (steps 18-21), with two new analyses (homology across gain clades; congruence of domain and host
gene). USER 2026-11-30: "I need a clear analysis on the cut domain proteins to answer if they evolved as convergent
evolution or a founder effect. and I need clear explanation of the answer and plots".

Two levels
  1. Per structural cluster (named in every legend and in the report by the ONE constant CLUSTER_METHOD_WORDING below;
     analysed = >= 2 carrier leaves, step 26): one verdict from pre-specified rules (VERDICT_RULES below; written into
     the manifest and applied by code only).
  2. The trait "the archaellin carries any inserted domain": one ancestral insertion or many separate insertions.

Inputs (all read only; sha256 of each in the manifest)
  Step 26: results/tables/cut_domain_{tree_distribution,gain_events,origin_sensitivity,interrupting_leaves}.csv and its
      manifest (seed, settings, rootings). Main setting: gain:loss 2:1, midpoint root, SH-like support < 0.70 collapsed.
  Steps 18-21: cut_domain_nucleotides.csv (domain coordinates, tree leaf), cut_domain_nt_pairs.csv (aa identity of
      every domain pair, step 19), cut_domain_profile_homology_pairs.csv / _clusters.csv / _cluster_graph.csv (PSI-BLAST
      profile links, step 21; call homologous_profile_any_e3), cut_domain_insertion_sites.csv (step 20; only for the
      supplementary figure, see the insertion-site rule), the FASTA files of step 18 (span and full protein).
  Tree: results/tree/archaellin/archaellins_full.nwk (+ .midpoint.nwk for drawing), archaellins_full.afa (MUSCLE
      alignment of the 6,943 leaves, untrimmed), leaf_map.tsv, dedup_map.tsv; results/tables/tree_leaf_annotations.csv,
      structural_cluster_members_on_trees.csv, long_proteins_ge280_processing_status.csv (step 25),
      data/interim/hits_meta.tsv (NCBI ranks, as step 26).
  Figures: step 14's drawing functions (scripts/14_supp_archaellin_tree_circular.py) and step 14d's branch rule
      (scripts/14d_annotated_tree_circular.py) are loaded as modules; cluster colours from 14d's manifest.
  Step 28's list (results/tables/structural_cluster_members_not_in_current_data.txt) is read (and required) only when
      some member of the cluster list is not a tree leaf (2026-12-02: none, all 430 are leaves).

Leaf states are rebuilt exactly as in step 26 and checked against its table (carriers, unknown leaves); the main-setting
parsimony and its gain events are recomputed with lib.tree_parsimony and checked against step 26's gain table (node IDs
and attributed carriers). Reconstructions for other settings use the same library.

Analyses
  A. Homology across gain clades. Each on-tree domain belongs to the gain event its leaf descends from. For clusters
     with >= 2 gains in the main setting, and (separately) for clusters with >= 2 gains in ANY of the 264 settings (the
     setting with the most gains, ties broken towards the main setting), domain pairs in the same gain clade are
     compared with pairs in different gain clades: amino-acid identity (step 19) and profile links (step 21), against
     the between-cluster background (pairs of domains of different clusters). Gain-clade graph: two gain clades are
     linked if any of their domain pairs is profile-linked; connected = every gain clade reachable.
  B. Congruence of domain and host gene. Backbone identity of two leaves = 1 - p-distance over the alignment columns
     where both have a residue (no X), after masking the domain residues (the domain span, domain_start..domain_end of
     step 18, of every domain placed in that protein). Domains are placed by their full protein (= the leaf sequence)
     and checked by an exact, unique substring match of the span. Mantel test per cluster with >= 4 on-tree domains:
     Spearman correlation of domain distance (1 - aa identity) with backbone distance (1 - backbone identity), one-sided
     (positive), 9,999 permutations (exact enumeration when n! <= 10,000), BH across clusters; the same with patristic
     distance on the tree (sensitivity; the tree was built from full-length sequences, domains included). Pooled scatter
     of all within-cluster pairs; flag pairs whose domain identity exceeds their backbone identity by >= FLAG_EXCESS
     (the domain is much more alike than the gene that carries it), with the hosts' taxonomic relation. Gain clades whose
     carriers span >= 2 phyla: backbone identity of their cross-phylum carrier pairs vs random cross-phylum pairs of
     inspected long leaves of the same two phyla (whole-gene transfer hint if the carriers' median is above the
     background 95th percentile).
  C. Trait level. Step 26's 'any' row; its null distribution of gains re-drawn with step 26's seed scheme (checked equal
     to step 26's summary) for the figure; within- vs between-cluster similarity (steps 19, 21); between-cluster pairs
     inside the same trait gain clade vs a label permutation (9,999).

Insertion-site rule (team lead 2026-11-30): the user has not chosen the reference frame for insertion positions, so
insertion sites are OUT of the verdict by default (--use-insertion-sites, default off, recorded in the manifest). Step
20 is used only if its manifest run time is after STEP20_CUTOFF; then a supplementary figure and report section show
the sites, labelled "not used in the verdict; reference frame pending the user's choice".

Outputs
  results/tables/cut_domain_origin_verdicts.csv           one row per cluster of the cluster list (96 since 2026-12-02)
  results/tables/cut_domain_origin_gain_clade_homology.csv one row per cluster x reconstruction (main / max-gain setting)
  results/tables/cut_domain_origin_gain_clade_pairs.csv   one row per pair of gain clades of a cluster
  results/tables/cut_domain_origin_congruence.csv         one row per within-cluster domain pair with both on the tree
  results/tables/cut_domain_origin_mantel.csv             one row per cluster with >= 4 on-tree domains
  results/tables/cut_domain_origin_cross_taxon_gains.csv  one row per cluster gain clade spanning >= 2 phyla
  results/tables/cut_domain_origin_trait_clades.csv       one row per gain clade of the trait 'any'
  results/tables/cut_domain_origin_summary.csv            the headline numbers (one row per quantity)
  results/figures/Fig_cut_domain_origin_{tree,verdicts,gain_clade_homology,trait,insertion_sites_supp}
      .png (600 dpi) / .svg / _legend.txt  (2026-12-10 cleanup, scripts/cleanup_20261210_superseded.py: the congruence
      figure Fig_cut_domain_origin_congruence is no longer drawn - superseded by step 33's
      Fig_cut_domain_vs_backbone_first_seq_ge4; the congruence / Mantel / cross-taxon TABLES are still written and the
      report's section 3 keeps its text with a pointer to step 33's figure)
  results/reports/cut_domain_origin_report.html (self-contained, figures embedded)
  results/manifests/27_cut_domain_origin_synthesis.json; logs/27_cut_domain_origin_synthesis_<time>.log

Built-in checks (the step stops if one fails): Mantel toy tests (monotone transform r = 1 with the exact p; exact
enumeration equals an independent brute force; calibration on random matrices), p-distance and component toy tests;
leaf states, carriers and unknown leaves equal step 26; main-setting gains and gain events equal step 26; gains of the
chosen other settings equal step 26's sensitivity table; the trait null re-drawn equals step 26's summary; pair tables
of steps 19 and 21 aligned row by row; domain IDs = step 18's; the cluster-level profile statistics equal step 21's
cluster table; every on-tree domain placed in its leaf (unique exact span match); counts match the member table and
step 26; every analysed cluster gets exactly one verdict; every number in the report comes from the tables; figure
files (page size, dpi, live SVG text).

Usage: env\\Scripts\\python.exe scripts\\27_cut_domain_origin_synthesis.py [--use-insertion-sites] [--n-perm 9999]
"""
from __future__ import annotations

import argparse
import base64
import datetime as dt
import html
import importlib.util
import io
import itertools
import json
import logging
import math
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (CONFIG_PATH, INTERIM, LOGS, MANIFESTS, RESULTS, ROOT, get_logger,  # noqa: E402
                        load_config, read_csv_table, sha256_file, write_csv, write_step_manifest)
from lib import tree_parsimony as tp  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-02: one loader for the cluster list)
from lib.tree_helpers import read_fasta, rel  # noqa: E402

STEP = "27_cut_domain_origin_synthesis"
log = logging.getLogger(STEP)            # handlers are added in main() (lib.common.get_logger)

T = RESULTS / "tables"
TREE_DIR = RESULTS / "tree" / "archaellin"
P = {
    "dist": T / "cut_domain_tree_distribution.csv", "events": T / "cut_domain_gain_events.csv",
    "sens": T / "cut_domain_origin_sensitivity.csv", "interrupt": T / "cut_domain_interrupting_leaves.csv",
    "m26": MANIFESTS / "26_cut_domain_tree_distribution.json",
    "nuc": T / "cut_domain_nucleotides.csv", "m18": MANIFESTS / "18_cut_domain_nucleotides.json",
    "span_fa": RESULTS / "cut_domain_nt" / "cut_domains_span_aa.fasta",
    "full_fa": RESULTS / "cut_domain_nt" / "cut_domains_full_protein_aa.fasta",
    "nt_pairs": T / "cut_domain_nt_pairs.csv", "nt_summary": T / "cut_domain_nt_cluster_summary.csv",
    "m19": MANIFESTS / "19_cut_domain_nt_similarity.json",
    "hom_pairs": T / "cut_domain_profile_homology_pairs.csv", "hom_clusters": T / "cut_domain_profile_homology_clusters.csv",
    "hom_graph": T / "cut_domain_profile_homology_cluster_graph.csv", "m21": MANIFESTS / "21_cut_domain_profile_homology.json",
    "ins_sites": T / "cut_domain_insertion_sites.csv", "ins_clusters": T / "cut_domain_insertion_sites_clusters.csv",
    "ins_hotspots": T / "cut_domain_insertion_hotspots.csv", "m20": MANIFESTS / "20_cut_domain_insertion_sites.json",
    "tree": TREE_DIR / "archaellins_full.nwk", "tree_mid": TREE_DIR / "archaellins_full.midpoint.nwk",
    "afa": TREE_DIR / "archaellins_full.afa", "leaf_map": TREE_DIR / "leaf_map.tsv", "dedup_map": TREE_DIR / "dedup_map.tsv",
    "leaf_table": T / "tree_leaf_annotations.csv", "members": T / "structural_cluster_members_on_trees.csv",
    "status25": T / "long_proteins_ge280_processing_status.csv", "hits_meta": INTERIM / "hits_meta.tsv",
    "m14d": MANIFESTS / "14d_annotated_tree_circular.json", "m14": MANIFESTS / "14_supp_archaellin_tree_circular.json",
    "s14": Path(__file__).parent / "14_supp_archaellin_tree_circular.py",
    "s14d": Path(__file__).parent / "14d_annotated_tree_circular.py", "config": CONFIG_PATH,
}
OUT = {
    "verdicts": T / "cut_domain_origin_verdicts.csv", "gch": T / "cut_domain_origin_gain_clade_homology.csv",
    "gcp": T / "cut_domain_origin_gain_clade_pairs.csv", "cong": T / "cut_domain_origin_congruence.csv",
    "mantel": T / "cut_domain_origin_mantel.csv", "cross": T / "cut_domain_origin_cross_taxon_gains.csv",
    "trait": T / "cut_domain_origin_trait_clades.csv", "summary": T / "cut_domain_origin_summary.csv",
    "report": RESULTS / "reports" / "cut_domain_origin_report.html",
}
FIG_DIR = RESULTS / "figures"
FIG_PREFIX = "Fig_cut_domain_origin_"
# 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py): figures no longer drawn; the report shows this note in
# their place (with the section's text)
FIGURES_REMOVED = {"congruence": "Figure removed on 2026-12-10 (superseded): the domain-versus-backbone comparison is "
                                 "now drawn per cluster of the MMseqs2 -> Foldseek clustering (clusters with >= 4 "
                                 "domains) by step 33: results/figures/Fig_cut_domain_vs_backbone_first_seq_ge4.svg / "
                                 ".png. The tables of this section are still written by this step."}
NOT_IN_DATA = T / "structural_cluster_members_not_in_current_data.txt"   # step 28; read only if members are off the tree

# How the legends and the report name the clusters. Team lead 2026-12-02: the new list (USER 2026-12-02,
# input/archellins_280plus_table_filtered.xlsx) does not name its clustering method and the user has been asked; until
# the user answers, the neutral wording below. Every legend and report sentence that names the clusters uses ONLY this
# constant (the 2026-11-30 run said "Foldseek folds of the inserted domain"), so one edit here changes all of them.
CLUSTER_METHOD_WORDING = "structural clusters of the inserted domain (lab list of 2026-12-02)"

# Data caveats found by steps 18/19 (reported for the lab to check; derived from the tables by code)
IDENTICAL_MIN = 0.999                     # between-cluster domain pairs this identical over ...
IDENTICAL_MIN_COVERAGE = 0.999            # ... the whole shorter domain: 'identical domains in two clusters'

# ----------------------------------------------------------------------------------------------------------------- #
# Parameters and the pre-specified verdict rules
# ----------------------------------------------------------------------------------------------------------------- #
SEED = 20261130                           # this step's streams: SeedSequence(SEED, spawn_key=(27, use, cluster))
USE_CODE = {"mantel_backbone": 1, "mantel_patristic": 2, "cross_taxon_bg": 3, "trait_perm": 4, "self_test": 9}
PROFILE_CALL = "homologous_profile_any_e3"  # step 21: profile hit E <= 1e-3 in either direction
BG_QUANTILE = 0.95                        # between-cluster background: 95th percentile of pair aa identity
MOSTLY_CONNECTED = 0.80                   # 'mostly profile-connected': largest profile component >= 80% of domains
CONVERGENT_MIN_CARRIERS = 3               # convergence needs >= 3 domain carriers on the tree ...
TREE_Q = 0.05                             # ... and fewer gains than random placement (step 26 q < 0.05)
FLAG_EXCESS = 0.20                        # domain identity - backbone identity >= 0.20: domain much more alike
MIN_BACKBONE_COLS = 100                   # backbone identity needs >= 100 comparable columns
MANTEL_MIN_N = 4
N_PERM_DEFAULT = 9999
EXACT_MAX = 10000                         # exact Mantel when n! <= this
CROSS_BG_PAIRS = 2000                     # random cross-phylum background pairs per phylum pair
BG_CLASSES = ("lt280", "nocut", "cut")    # background leaves: no unmasked insertion domain expected
BORDERLINE = 0.02                         # a rule decided only by identity within 2 points of BG_P95 is 'borderline'
TRAIT_PERM = 9999
LOSS_COST = 1
LEN_CUT = 280
STEP20_CUTOFF = dt.datetime(2026, 11, 30, 14, 30, tzinfo=dt.timezone(dt.timedelta(hours=2)))   # 14:30 local
SAME_SITE_RES, DISTINCT_SITE_RES = 5, 20  # step 20's site tolerance and clear separation (reference residues)

V_FOUNDER = "Single origin (founder)"
V_DIVERGED = "Single origin, sequence diverged"
V_SPREAD = "One origin, spread by transfer or loss"
V_CONVERGENT = "Independent origins (convergent)"
V_UNDECIDED = "Undecided / not informative"
V_SINGLETON = "Not tested: single carrier"
V_NOLEAF = "Not tested: no carrier on the tree"
VERDICTS = [V_FOUNDER, V_DIVERGED, V_SPREAD, V_CONVERGENT, V_UNDECIDED]
VERDICT_SHORT = {V_FOUNDER: "Single origin", V_DIVERGED: "Single origin, diverged", V_SPREAD: "One origin, spread",
                 V_CONVERGENT: "Independent origins", V_UNDECIDED: "Undecided"}
# validated: node validate_palette.js "<5 hex>" --mode light --pairs all -> ALL CHECKS PASS (see PALETTE_VALIDATION)
VERDICT_COLOURS = {V_FOUNDER: "#2a78d6", V_DIVERGED: "#23b189", V_SPREAD: "#566609", V_CONVERGENT: "#e57431",
                   V_UNDECIDED: "#91307f"}
VERDICT_RULES = {
    "definitions": {
        "background": f"between-cluster pairs of domains (different structural clusters; step 19 aa identity, step 21 "
                      f"profile call {PROFILE_CALL}); BG_P95 = {BG_QUANTILE:.0%} quantile of their aa identity",
        "cluster_homology_strong": f"over ALL domains of the cluster (step 18-21, on the tree or not): the profile-link "
                                   f"graph is connected, OR its largest component holds >= {MOSTLY_CONNECTED:.0%} of "
                                   f"the domains ('mostly connected'), OR the mean within-cluster aa identity > BG_P95",
        "gain_clade": "the carriers descending from one gain of the reconstruction; a domain belongs to the gain clade of "
                      "its leaf (covered leaves carry no cut domain and are not in the pair statistics)",
        "across_homologous": "gain clades holding a domain >= 2, and the gain-clade link graph (two clades linked if "
                             "any of their domain pairs is profile-linked) is connected, OR the mean aa identity of "
                             "pairs in different gain clades > BG_P95",
        "across_background": "gain clades holding a domain >= 2, no profile link between any two gain clades, and the "
                             "mean aa identity of pairs in different gain clades <= BG_P95",
        "across_mixed": "gain clades holding a domain >= 2, otherwise (some gain clades linked, others not)",
        "across_not_testable": "fewer than 2 gain clades hold a cut domain on the tree",
    },
    "rules_in_order": [
        "R0 not analysed by step 26 (1 carrier, or none on the tree): 'Not tested'",
        "R1 analysed only through a covered leaf (fewer than 2 own cut domains on the tree): Undecided / not informative",
        f"R2 gains_main == 1 and cluster_homology_strong: {V_FOUNDER}",
        f"R3 gains_main == 1 otherwise: {V_DIVERGED}",
        f"R4 gains_main >= 2 and across_homologous (main reconstruction): {V_SPREAD}",
        f"R5 gains_main >= 2 and across_background and >= {CONVERGENT_MIN_CARRIERS} domain carriers on the tree and "
        f"step-26 q_fewer_gains_inspected < {TREE_Q}: {V_CONVERGENT}",
        f"R6 gains_main >= 2 otherwise (mixed, not testable, or background with too few carriers / gains not fewer "
        f"than random): {V_UNDECIDED}",
        "Flag (not a rule): partial_cluster_on_tree (>= 25% of the cluster-file members off the tree, step 26): the "
        "verdict is given but marked partial (dagger)",
        "With --use-insertion-sites only: R5 additionally requires that the gain clades do NOT share an insertion site "
        f"(medians of the N-junction reference index more than {DISTINCT_SITE_RES} residues apart for some pair of "
        f"clades); gain clades within {SAME_SITE_RES} residues -> {V_UNDECIDED}",
    ],
    "justification": {
        "BG_P95": "a pair or cluster mean above the 95th percentile of unrelated (different-fold) domain pairs is more "
                  "similar than 95% of pairs that share no fold; the median alone would call half of the unrelated "
                  "pairs 'similar'",
        # 2026-12-02: the step-21 numbers of this sentence (2026-11-30: 44%, blastp 4%, 0-6 false links in 193,160
        # comparisons) are filled in at run time from step 21's record (profile_links_justification); the rules and
        # definitions above are unchanged
        "profile_links": "PSI-BLAST profiles detect homology below 30% identity (step 21: {profile_low}% of "
                         "within-cluster pairs below 30% identity are linked, blastp {blastp_low}%); the "
                         "reversed-sequence control gave {ctrl_min}-{ctrl_max} false links in {ctrl_n} comparisons",
        "mostly_connected_0.80": "tolerates one or two unlinked members in a cluster of 10-40 (short or partial "
                                 "domains), while a cluster split into two large unlinked groups is not 'mostly' "
                                 "connected",
        "convergence_needs_both": "absence of sequence similarity is weak evidence on its own: single-gain clusters "
                                  "(one origin on the tree) can also have drifted to background similarity. A "
                                  "convergence verdict therefore needs the tree (>= 2 gains, carriers non-random: q < "
                                  "0.05) AND the sequences (no link, background identity across gain clades) AND at "
                                  "least 3 carriers (with 2 carriers one pair decides and 2 separate carriers are never "
                                  "fewer gains than random)",
        "connected_graph": "profile links are transitive evidence of common ancestry: if every gain clade is linked "
                           "to the others (directly or through another clade), all descend from one ancestral domain",
    },
    "stability": "reported, not used: share of the 264 settings (22 roots x 3 support collapses x 4 cost ratios) with "
                 "1 gain; the smallest gain cost (midpoint, < 0.70) at which the gains fall to 1",
}
PALETTE_VALIDATION = {}                    # filled by validate_palettes() (node validate_palette.js), recorded
# The report's first words follow the verdict counts (2026-12-02: no fixed headline). "One origin" = Single origin
# (founder) + Single origin, sequence diverged + One origin, spread by transfer or loss.
HEADLINE_RULE = ("clusters with one origin > half of the analysed clusters and > independent origins: 'Mostly one origin "
                 "per cluster (founder effect), not convergence'; independent origins > half: 'Mostly independent "
                 "origins (convergence)'; otherwise: 'No single answer for most clusters'")


def headline(vcount: dict, n_analysed: int) -> str:
    one = vcount[V_FOUNDER] + vcount[V_DIVERGED] + vcount[V_SPREAD]
    conv = vcount[V_CONVERGENT]
    if one > n_analysed / 2 and one > conv:
        return "Mostly one origin per cluster (founder effect), not convergence"
    if conv > n_analysed / 2:
        return "Mostly independent origins (convergence)"
    return "No single answer for most clusters"


# ----------------------------------------------------------------------------------------------------------------- #
# Small helpers
# ----------------------------------------------------------------------------------------------------------------- #
def bh(p) -> np.ndarray:
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def rng_for(use: str, key: int = 0) -> np.random.Generator:
    return np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(27, USE_CODE[use], int(key))))


def avg_ranks(x: np.ndarray) -> np.ndarray:
    return pd.Series(x).rank(method="average").to_numpy()


def components(nodes: list, edges: list) -> list[set]:
    parent = {n: n for n in nodes}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    groups = defaultdict(set)
    for n in nodes:
        groups[find(n)].add(n)
    return sorted(groups.values(), key=lambda s: (-len(s), sorted(map(str, s))[0]))


def mantel(D1: np.ndarray, D2: np.ndarray, n_perm: int, rng: np.random.Generator) -> dict:
    """Spearman Mantel test, one-sided (positive association). Exact enumeration of all n! permutations when
    n! <= EXACT_MAX (p = share of permutations with r >= observed, identity included), else n_perm random permutations
    (p = (1 + #(r >= observed)) / (n_perm + 1)). Ranks of D2's upper triangle are computed once: permuting rows and
    columns only rearranges the same values."""
    n = D1.shape[0]
    iu = np.triu_indices(n, 1)
    a = avg_ranks(D1[iu])
    R2 = np.zeros((n, n))
    R2[iu] = avg_ranks(D2[iu])
    R2 = R2 + R2.T
    a = a - a.mean()
    if not np.any(a) or np.allclose(R2[iu], R2[iu][0]):
        return {"r": np.nan, "p": np.nan, "method": "undefined (no variation)", "n_perm": 0}

    def r_of(perm):
        b = R2[np.ix_(perm, perm)][iu]
        b = b - b.mean()
        return float((a * b).sum() / math.sqrt((a * a).sum() * (b * b).sum()))
    r_obs = r_of(np.arange(n))
    if math.factorial(n) <= EXACT_MAX:
        rs = np.array([r_of(np.array(pm)) for pm in itertools.permutations(range(n))])
        return {"r": r_obs, "p": float((rs >= r_obs - 1e-12).mean()), "method": "exact", "n_perm": len(rs)}
    rs = np.array([r_of(rng.permutation(n)) for _ in range(n_perm)])
    return {"r": r_obs, "p": float((1 + (rs >= r_obs - 1e-12).sum()) / (n_perm + 1)), "method": "permutation",
            "n_perm": n_perm}


GAP, XRES = ord("-"), ord("X")


def backbone_identity(a: np.ndarray, b: np.ndarray, ma: np.ndarray, mb: np.ndarray) -> tuple[float, int]:
    """1 - p-distance over the columns where both have a residue (not gap, not X, not masked)."""
    v = (a != GAP) & (b != GAP) & (a != XRES) & (b != XRES) & ~ma & ~mb
    n = int(v.sum())
    return (float((a[v] == b[v]).mean()) if n else np.nan), n


RELATION_ORDER = ["same genus", "same family", "same order or class", "same phylum", "same kingdom, other phylum",
                  "different kingdoms", "unresolved"]


def host_relation(t1: dict, t2: dict) -> str:
    """Deepest NCBI rank (genus .. kingdom) known and equal in both hosts; ranks unknown in either are skipped."""
    for rk, lab in (("genus", "same genus"), ("family", "same family"), ("order", "same order or class"),
                    ("class", "same order or class"), ("phylum", "same phylum"),
                    ("kingdom", "same kingdom, other phylum")):
        if t1.get(rk) and t2.get(rk) and t1[rk] == t2[rk]:
            return lab
    if t1.get("kingdom") and t2.get("kingdom") and t1["kingdom"] != t2["kingdom"]:
        return "different kingdoms"
    return "unresolved"


def fmt_num(v, nd=2, pct=False) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    if pct:
        return f"{100 * v:.{nd}f}%"
    if isinstance(v, (int, np.integer)):
        return f"{v:,}"
    return f"{v:.{nd}f}"


def profile_links_justification(m21: dict) -> dict:
    """The step-21 numbers of VERDICT_RULES['justification']['profile_links'] from step 21's record: share of
    within-cluster pairs below 30% aa identity linked by profiles and by blastp (E <= 1e-3), and the false links of the
    reversed-sequence controls (both directions, E <= 1e-3)."""
    det = m21["stats"]["detection_by_aa_identity_bin"]
    low = {"<20%", "20–25%", "25–30%"}
    out = {}
    for method, key in (("profile", "profile_low"), ("blastp", "blastp_low")):
        rows = [r for r in det if r["method"] == method and r["relation"] == "within" and r["aa_identity_bin"] in low]
        if len(rows) != 3:
            raise SystemExit(f"step 21 record: expected 3 within-cluster identity bins below 30% for {method}, "
                             f"found {len(rows)}")
        n, k = sum(r["n_pairs"] for r in rows), sum(r["n_homologous"] for r in rows)
        out[key] = f"{100 * k / n:.0f}"
        out[key + "_counts"] = [k, n]
    nc = m21["stats"]["negative_controls"]
    ctrl = [nc[f"profile | {d} | E <= 0.001"] for d in ("vs_reversed", "reversed_vs_real")]
    ns = {c["n_comparisons"] for c in ctrl}
    if len(ns) != 1:
        raise SystemExit(f"step 21 record: the two reversed-sequence controls differ in size: {ns}")
    out.update({"ctrl_min": min(c["n_hits"] for c in ctrl), "ctrl_max": max(c["n_hits"] for c in ctrl),
                "ctrl_n": f"{ns.pop():,}"})
    return out


def data_caveats(pr: pd.DataFrame, nuc: pd.DataFrame) -> dict:
    """Data points for the lab to check, from the tables (no judgement by hand):
    identical: pairs of domains of DIFFERENT clusters that are identical (aa identity >= IDENTICAL_MIN over a coverage
        of the shorter domain >= IDENTICAL_MIN_COVERAGE; step 19), with their hosts (step 18); same_gene = same genome
        assembly (GCA/GCF and version merged) and the same CDS start, same_taxid = same NCBI taxid.
    mismatches: models whose residues differ from their protein (step 18 structure_mismatches).
    stray: models with a one-residue segment (step 18 segments): the gap-inclusive domain span then includes the
        unmodelled residues between that residue and the rest of the model."""
    n = nuc.set_index("domain_id")
    idn = pr[(~pr.same) & (pr.aa_identity >= IDENTICAL_MIN) & (pr.aa_coverage_shorter >= IDENTICAL_MIN_COVERAGE)]
    asm = lambda a: (re.match(r"GC[AF]_(\d+)", a or "") or [None, a])[1]  # noqa: E731
    ident = []
    for r in idn.itertuples():
        a, b = (r.domain_id_1, r.domain_id_2) if int(r.c1) <= int(r.c2) else (r.domain_id_2, r.domain_id_1)
        ra, rb = n.loc[a], n.loc[b]
        same_gene = bool(asm(ra.assembly) and asm(ra.assembly) == asm(rb.assembly) and ra.cds_start
                         and ra.cds_start == rb.cds_start)
        ident.append({"cluster_a": n.at[a, "cluster_id"], "cluster_b": n.at[b, "cluster_id"], "domain_a": a,
                      "domain_b": b, "span_a": f"{ra.domain_start}–{ra.domain_end}",
                      "span_b": f"{rb.domain_start}–{rb.domain_end}", "aa_identity": float(r.aa_identity),
                      "coverage_shorter": float(r.aa_coverage_shorter), "organism_a": ra.organism,
                      "organism_b": rb.organism, "same_taxid": ra.taxid == rb.taxid and ra.taxid != "",
                      "same_gene": same_gene, "assembly_a": ra.assembly, "assembly_b": rb.assembly})
    ident.sort(key=lambda d: (int(d["cluster_a"]), int(d["cluster_b"])))
    mism = []
    for r in nuc.itertuples():
        if r.structure_mismatches:
            for tok in r.structure_mismatches.split(";"):
                m = re.fullmatch(r"(\d+):structure=(\w+):protein=(\w+)", tok.strip())
                if not m:
                    raise SystemExit(f"{r.domain_id}: unparsed structure_mismatches {r.structure_mismatches!r}")
                mism.append({"domain": r.domain_id, "cluster": r.cluster_id, "residue": int(m.group(1)),
                             "structure": m.group(2), "protein": m.group(3), "placement": r.placement_method})
    stray = []
    for r in nuc.itertuples():
        segs = [tuple(int(x) for x in s.split("-")) for s in r.segments.split(";") if s]
        ones = [a for a, b in segs if a == b]
        if ones and len(segs) >= 2:
            rest = [s for s in segs if s[0] != s[1]]
            r0, r1 = (min(a for a, _ in rest), max(b for _, b in rest)) if rest else (None, None)
            # at the edge = the stray residue lies outside the other segments, so the gap-inclusive span is longer
            edge = [a for a in ones if rest and (a < r0 or a > r1)]
            stray.append({"domain": r.domain_id, "cluster": r.cluster_id, "stray_residues": ones,
                          "at_edge": bool(edge), "rest": ";".join(f"{a}–{b}" for a, b in rest),
                          "span": f"{r.domain_start}–{r.domain_end}",
                          "span_without_stray": f"{r0}–{r1}" if rest else "",
                          # unmodelled residues that the stray residue(s) add to the span (the strays themselves
                          # are in the model)
                          "extra_span_residues": ((int(r.domain_end) - int(r.domain_start)) - (r1 - r0) - len(edge))
                          if rest else 0,
                          "gaps": r.gaps.replace("-", "–"), "n_gap_residues": int(r.n_gap_residues)})
    return {"identical_between_clusters": ident, "structure_mismatches": mism, "stray_residue_models": stray,
            "rule": f"identical = aa identity >= {IDENTICAL_MIN} over >= {IDENTICAL_MIN_COVERAGE:.1%} of the shorter "
                    "domain (step 19), clusters differ; same gene = same assembly number and CDS start (step 18); "
                    "stray = a one-residue model segment (step 18 segments)"}


def load_module(name: str, path: Path, loggers: list[str]):
    """Load a step script as a module without creating its log file (its logger gets a NullHandler first)."""
    for ln in loggers:
        logging.getLogger(ln).addHandler(logging.NullHandler())
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ----------------------------------------------------------------------------------------------------------------- #
# Self-tests
# ----------------------------------------------------------------------------------------------------------------- #
def self_tests() -> dict:
    out = {}
    rng = rng_for("self_test")
    # 1. monotone transform: r = 1, exact p = automorphisms / n! (distinct distances: 1 / 120 for n = 5)
    pts = rng.random((5, 2))
    D1 = np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1))
    m = mantel(D1, D1 ** 2 + 3, 0, rng)
    assert m["method"] == "exact" and abs(m["r"] - 1) < 1e-12 and abs(m["p"] - 1 / 120) < 1e-12, m
    out["monotone_n5"] = {"r": m["r"], "p": m["p"], "expected_p": 1 / 120}
    # 2. exact enumeration vs an independent brute force (every permuted matrix re-ranked, Pearson of the ranks), n = 6
    A = rng.random((6, 6))
    A = A + A.T
    B = rng.random((6, 6))
    B = B + B.T
    m = mantel(A, B, 0, rng)
    iu = np.triu_indices(6, 1)

    def spearman_bf(x, y):
        rx = pd.Series(x).rank(method="average").to_numpy()
        ry = pd.Series(y).rank(method="average").to_numpy()
        return float(np.corrcoef(rx, ry)[0, 1])
    r_obs = spearman_bf(A[iu], B[iu])
    rs = [spearman_bf(A[iu], B[np.ix_(pm, pm)][iu]) for pm in map(list, itertools.permutations(range(6)))]
    p_bf = float(np.mean(np.array(rs) >= r_obs - 1e-12))
    assert abs(m["r"] - r_obs) < 1e-12 and abs(m["p"] - p_bf) < 1e-12, (m, r_obs, p_bf)
    out["exact_vs_bruteforce_n6"] = {"r": m["r"], "p": m["p"], "p_bruteforce": p_bf}
    # 3. permutation branch: a strongly related n = 9 pair -> small p; calibration on 200 unrelated pairs (n = 8)
    pts = rng.random((9, 2))
    D1 = np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1))
    noise = rng.normal(0, 0.02, (9, 9))
    m = mantel(D1, D1 + (noise + noise.T), 999, rng)
    assert m["method"] == "permutation" and m["r"] > 0.8 and m["p"] <= 0.01, m
    ps = []
    for _ in range(200):
        a = rng.random((8, 8))
        b = rng.random((8, 8))
        ps.append(mantel(a + a.T, b + b.T, 199, rng)["p"])
    frac = float(np.mean(np.array(ps) <= 0.05))
    assert 0.01 <= frac <= 0.11, frac
    out["permutation_related_n9"] = {"r": m["r"], "p": m["p"]}
    out["calibration_unrelated_n8"] = {"cases": 200, "n_perm": 199, "share_p_le_0.05": frac}
    # 4. backbone identity on a toy alignment
    a = np.frombuffer(b"AC-DEFGHXK", np.uint8)
    b = np.frombuffer(b"ACQDEYGH-K", np.uint8)
    ma = np.zeros(10, bool)
    ma[[6]] = True                         # 'G' masked in a
    ident, n = backbone_identity(a, b, ma, np.zeros(10, bool))
    # comparable columns: 0 A/A, 1 C/C, 3 D/D, 4 E/E, 5 F/Y, 7 H/H, 9 K/K -> 6 of 7
    assert n == 7 and abs(ident - 6 / 7) < 1e-12, (ident, n)
    out["backbone_identity_toy"] = {"identity": ident, "columns": n}
    # 5. components
    comp = components(["a", "b", "c", "d"], [("a", "b"), ("c", "c")])
    assert [len(c) for c in comp] == [2, 1, 1], comp
    out["components_toy"] = "passed"
    # 6. host relation
    assert host_relation({"genus": "", "family": "F", "phylum": "P"}, {"genus": "G", "family": "F"}) == "same family"
    assert host_relation({"kingdom": "K1", "phylum": "P1"}, {"kingdom": "K2", "phylum": "P2"}) == "different kingdoms"
    out["host_relation_toy"] = "passed"
    return out


# ----------------------------------------------------------------------------------------------------------------- #
# Leaf states (step 26's rules, rebuilt and checked against its table)
# ----------------------------------------------------------------------------------------------------------------- #
def parse_covered_by(text: str) -> list[str]:
    return re.findall(r"([A-Za-z0-9_.]+) \(", text)


def build_states(lt: pd.DataFrame, mem: pd.DataFrame, st_all: pd.DataFrame, clusters: list[str]) -> dict:
    L = lt.index.tolist()
    length = lt.length_aa.astype(int).to_numpy()
    ge280 = length >= LEN_CUT
    on_tree = mem[mem.leaf_archaellin != ""]
    assert on_tree.leaf_archaellin.is_unique, "a leaf has several clusters"
    cut_cluster = dict(zip(on_tree.leaf_archaellin, on_tree.structural_cluster))
    st_tree = st_all[st_all.tree_archaellin == "leaf"].set_index("protein_acc")
    assert set(st_tree.index) == {x for x, g in zip(L, ge280) if g}, "step-25 leaves != leaves >= 280 aa"
    st_idx = st_all.set_index("protein_acc")
    S_CUT, S_NOCUT, S_NP = ("processed: domain cut", "processed: inspected, no domain cut", "not processed")

    def covering_state(acc):
        if acc not in st_idx.index:
            return ("unknown", None)
        r = st_idx.loc[acc]
        if r.processing_status == S_CUT:
            return ("cut", r.structural_cluster)
        if r.processing_status == S_NOCUT:
            return ("nocut", None)
        return ("unknown", None)
    leaf_class, cover_info = [], {}
    for x, g in zip(L, ge280):
        if not g:
            leaf_class.append("lt280")
            continue
        ps = st_tree.at[x, "processing_status"]
        if ps == S_CUT:
            leaf_class.append("cut")
        elif ps == S_NOCUT:
            leaf_class.append("nocut")
        elif ps == S_NP:
            leaf_class.append("not_processed")
        else:
            leaf_class.append("covered")
            cover_info[x] = [(a, *covering_state(a)) for a in parse_covered_by(st_tree.at[x, "covered_by"])]
    leaf_class = np.array(leaf_class)
    chars = clusters + ["any"]
    cidx = {c: j for j, c in enumerate(chars)}
    S = np.full((len(L), len(chars)), -9, np.int8)
    for i, x in enumerate(L):
        cls = leaf_class[i]
        if cls in ("lt280", "nocut"):
            S[i, :] = 0
        elif cls == "not_processed":
            S[i, :] = -1
        elif cls == "cut":
            S[i, :] = 0
            S[i, cidx[cut_cluster[x]]] = 1
            S[i, cidx["any"]] = 1
        else:
            for c in chars:
                vals = set()
                for a, kind, cl in cover_info[x]:
                    if kind == "unknown":
                        vals.add(-1)
                    elif c == "any":
                        vals.add(1 if kind == "cut" else 0)
                    else:
                        vals.add(1 if (kind == "cut" and cl == c) else 0)
                S[i, cidx[c]] = vals.pop() if len(vals) == 1 else -1
    assert not (S == -9).any()
    return {"L": L, "li": {x: i for i, x in enumerate(L)}, "S": S, "cidx": cidx, "chars": chars, "ge280": ge280,
            "leaf_class": leaf_class, "cut_cluster": cut_cluster}


# ----------------------------------------------------------------------------------------------------------------- #
# Reconstructions
# ----------------------------------------------------------------------------------------------------------------- #
def gain_events(rt, K, col: int, gain_cost: int, st_leaf: np.ndarray, label: str) -> tuple[list[dict], int]:
    """Gains of one most-parsimonious reconstruction (fewest gains; lib.tree_parsimony.traceback) with step 26's
    event numbering, node IDs and attributed carriers."""
    tb = tp.traceback(rt, K, col, gain_cost, LOSS_COST)
    car_pos = np.where(st_leaf == 1)[0]
    ev_of_leaf = tb["event_of"][rt.leaf_nodes]
    out, gi = [], 0
    for ei, ev in enumerate(tb["events"]):
        if ev["type"] != "gain":
            continue
        gi += 1
        grp, Pn = ev["group"], ev["parent"]
        if Pn >= 0 and len(grp) == len(rt.children[Pn]) and len(grp) > 1:
            grp_nodes, kind = [Pn], "internal branch"
        elif Pn < 0:
            grp_nodes, kind = grp, "root"
        elif len(grp) == 1:
            grp_nodes = grp
            kind = "terminal branch" if rt.is_leaf[grp[0]] else "internal branch"
        else:
            grp_nodes, kind = grp, "polytomy group"
        below = sorted(set().union(*(range(rt.lo[k], rt.hi[k]) for k in grp_nodes)))
        names = [rt.leaf_names[p] for p in below]
        att = sorted(rt.leaf_names[p] for p in car_pos[ev_of_leaf[car_pos] == ei])
        out.append({"event_id": f"{label}_g{gi:03d}", "node_id": tp.node_id(names), "below": names,
                    "attributed": att, "kind": kind})
    n_loss = sum(e["type"] == "loss" for e in tb["events"])
    return out, n_loss


ROOT_RANK = {"midpoint": 0, "minvar": 1}
COLLAPSE_RANK = {"<0.70": 0, "none": 1, "<0.90": 2}
COST_RANK = {2: 0, 1: 1, 4: 2, 8: 3}
COLLAPSE_VALUE = {"none": None, "<0.70": 0.70, "<0.90": 0.90}


def setting_key(r) -> tuple:
    rr = ROOT_RANK.get(r.rooting)
    if rr is None:
        m = re.match(r"(long|deep)_branch_(\d+)", r.rooting)
        rr = (2 if m.group(1) == "long" else 12) + int(m.group(2))
    return (rr, COLLAPSE_RANK[r.collapse], COST_RANK[int(r.gain_cost)])


# ----------------------------------------------------------------------------------------------------------------- #
# Main
# ----------------------------------------------------------------------------------------------------------------- #
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--use-insertion-sites", action="store_true",
                    help="let insertion sites (step 20) enter the verdict rule R5 (default off: the reference frame "
                         "is pending the user's choice)")
    ap.add_argument("--n-perm", type=int, default=N_PERM_DEFAULT, help="Mantel permutations (when not exact)")
    ap.add_argument("--skip-figures", action="store_true", help="tables and manifest only (development)")
    args = ap.parse_args()
    get_logger(STEP)
    t0 = time.time()
    timings, checks, stats = {}, {}, {}
    cfg = load_config()
    P["cluster_file"] = ROOT / cfg["inputs"]["structure_clusters"]
    for k, p in P.items():
        if not Path(p).exists():
            raise SystemExit(f"missing input {k}: {p}")

    t = time.time()
    checks["self_tests"] = self_tests()
    timings["self_tests_s"] = round(time.time() - t, 1)
    log.info("self-tests passed (%s s)", timings["self_tests_s"])

    # ------------------------------------------------------------------ step 20 freshness ---------------------- #
    m20 = json.loads(P["m20"].read_text(encoding="utf-8"))
    run20 = dt.datetime.fromisoformat(m20["run_utc"])
    step20_fresh = run20 > STEP20_CUTOFF
    stats["step20"] = {"manifest_run_utc": m20["run_utc"],
                       "run_local": run20.astimezone(STEP20_CUTOFF.tzinfo).isoformat(timespec="minutes"),
                       "cutoff_local": STEP20_CUTOFF.isoformat(timespec="minutes"), "fresh": step20_fresh,
                       "used_in_verdict": bool(args.use_insertion_sites and step20_fresh),
                       "supplementary_figure": step20_fresh}
    if args.use_insertion_sites and not step20_fresh:
        raise SystemExit("--use-insertion-sites: step 20's manifest is older than the cut-off; re-run step 20 first")
    log.info("step 20 run %s (fresh: %s); insertion sites in the verdict: %s", m20["run_utc"], step20_fresh,
             args.use_insertion_sites)

    # ------------------------------------------------------------------ step 26 tables ------------------------- #
    m26 = json.loads(P["m26"].read_text(encoding="utf-8"))
    main26 = m26["params"]["main_setting"]
    assert (main26["gain_cost"], main26["loss_cost"], main26["rooting"], main26["collapse_below"]) == (2, 1, "midpoint",
                                                                                                       0.7)
    dist = read_csv_table(P["dist"]).set_index("structural_cluster")
    ev26 = read_csv_table(P["events"])
    sens = read_csv_table(P["sens"])
    for c_ in ("gain_cost", "gains_min", "gains_max", "losses_at_min_gains"):
        sens[c_] = sens[c_].astype(int)
    num = lambda c, col: float(dist.at[c, col]) if dist.at[c, col] != "" else np.nan  # noqa: E731
    analysed = [c for c in dist.index if dist.at[c, "analysis_set"] == "analysed (>= 2 carriers)"]
    singletons = [c for c in dist.index if dist.at[c, "analysis_set"] == "singleton (1 carrier)"]
    noleaf = [c for c in dist.index if dist.at[c, "analysis_set"] == "no carrier leaf on the tree"]
    clusters = sorted([c for c in dist.index if c != "any"], key=int)
    # 2026-12-02: no hard-coded counts of the old 117-cluster run (were 117 / 45 / 69 / 3): the cluster list's number of
    # clusters, split completely into analysed / singleton / no-leaf clusters
    n_list_clusters = load_cluster_list(P["cluster_file"]).facts["n_clusters"]
    assert len(clusters) == n_list_clusters == len(analysed) + len(singletons) + len(noleaf), \
        (n_list_clusters, len(clusters), len(analysed), len(singletons), len(noleaf))
    analysed = sorted(analysed, key=int)

    # ------------------------------------------------------------------ leaves, states ------------------------- #
    ut = tp.UnrootedTree.from_newick(P["tree"].read_text(encoding="utf-8"))
    lt = read_csv_table(P["leaf_table"])
    leaves = [ut.name[v] for v in ut.leaves]
    assert set(lt.leaf_id) == set(leaves) and len(lt) == 6943
    lm = pd.read_csv(P["leaf_map"], sep="\t", dtype=str, keep_default_na=False)
    dd = pd.read_csv(P["dedup_map"], sep="\t", dtype=str, keep_default_na=False)
    assert set(lm.leaf_id) == set(leaves) and len(dd) == 0
    lt = lt.set_index("leaf_id")
    mem = read_csv_table(P["members"])
    cl_file = {str(c["cluster"]): c for c in load_cluster_list(P["cluster_file"]).clusters}   # 2026-12-02: shared loader
    assert set(cl_file) == set(clusters)
    for c in clusters:   # 2026-12-02: the list's rows per cluster (one row per protein; no Count column)
        assert cl_file[c]["n_members"] == int((mem.structural_cluster == c).sum()) == int(dist.at[c, "n_in_cluster_file"])
    # members of the list that are not tree leaves (2026-12-02: none). Step 28's list is an input only when there are.
    n_off_tree = int(dist.at["any", "n_in_cluster_file"]) - int(dist.at["any", "n_on_tree"])
    assert n_off_tree == int((mem.leaf_archaellin == "").sum()) >= 0, "off-tree members: step 26 != member table"
    if n_off_tree:
        if not NOT_IN_DATA.exists():
            raise SystemExit(f"{n_off_tree} members are not tree leaves: run step 28 first ({rel(NOT_IN_DATA)})")
        P["not_in_data"] = NOT_IN_DATA
    checks["list_members_on_tree"] = {"members": len(mem), "on_tree": len(mem) - n_off_tree,
                                      "off_tree": n_off_tree, "step28_list_read": bool(n_off_tree)}
    st_all = read_csv_table(P["status25"])
    ST = build_states(lt, mem, st_all, clusters)
    L, li, S, cidx = ST["L"], ST["li"], ST["S"], ST["cidx"]
    for c in clusters + ["any"]:
        j = cidx[c]
        car = [L[i] for i in np.where(S[:, j] == 1)[0]]
        assert len(car) == int(dist.at[c, "n_carriers"]), f"{c}: carriers != step 26"
        if car:
            assert set(car) == set(dist.at[c, "carrier_leaves"].split(";")), f"{c}: carrier leaves != step 26"
        assert int((S[:, j] == -1).sum()) == int(dist.at[c, "n_unknown_leaves"]), f"{c}: unknown leaves != step 26"
    checks["states_equal_step26"] = {"characters": len(clusters) + 1, "carriers_and_unknown_leaves_equal": True}
    hm = pd.read_csv(P["hits_meta"], sep="\t", dtype=str, keep_default_na=False).set_index("protein_acc")
    RANKS = ["genus", "family", "order", "class", "phylum", "kingdom"]
    tax = {x: {rk: hm.at[x, rk] for rk in RANKS} for x in L}

    # ------------------------------------------------------------------ trees, main reconstruction ------------- #
    t = time.time()
    mid = tp.midpoint_root(ut)
    rinfo26 = {r["rooting"]: r for r in m26["stats"]["rootings"]}
    assert mid["edge"] == rinfo26["midpoint"]["edge"] and abs(mid["x"] - rinfo26["midpoint"]["x"]) < 1e-5
    tree_cache = {}

    def rooted(rooting: str, collapse: str):
        key = (rooting, collapse)
        if key not in tree_cache:
            r = rinfo26[rooting]
            tree_cache[key] = tp.RootedTree(ut, edge=r["edge"], x=float(r["x"]),
                                            collapse_below=COLLAPSE_VALUE[collapse])
        return tree_cache[key]
    rt_main = rooted("midpoint", "<0.70")
    rt_full = tp.RootedTree(ut, edge=mid["edge"], x=mid["x"])
    assert rt_main.leaf_names == rt_full.leaf_names
    pos_tree = {x: i for i, x in enumerate(rt_main.leaf_names)}        # leaf -> position in tree leaf order
    perm_main = np.array([li[x] for x in rt_main.leaf_names])          # tree position -> canonical index
    chars_main = analysed + ["any"]
    Sm = S[perm_main][:, [cidx[c] for c in chars_main]]
    rmain = tp.run_parsimony(rt_main, Sm, 2, LOSS_COST)
    events = {}                                                         # (character, reconstruction) -> events
    for jj, c in enumerate(chars_main):
        g_main = int(num(c, "gains_main"))
        assert int(rmain["gains_min"][jj]) == g_main and int(rmain["gains_max"][jj]) == int(num(c, "gains_main_max_tied"))
        evs, nl = gain_events(rt_main, rmain["K_min"], jj, 2, Sm[:, jj], "any" if c == "any" else f"c{c}")
        assert len(evs) == g_main and nl == int(num(c, "losses_main"))
        e26 = ev26[ev26.character == c]
        assert len(e26) == len(evs)
        for e, (_, r) in zip(evs, e26.iterrows()):
            assert e["event_id"] == r.event_id and e["node_id"] == r.node_id, (c, e["event_id"], r.event_id)
            assert ";".join(e["attributed"]) == r.carrier_leaves_attributed, (c, e["event_id"])
        events[(c, "main")] = evs
    checks["main_reconstruction_equals_step26"] = {"characters": len(chars_main), "gains_events_nodes_carriers": True}
    timings["main_reconstruction_s"] = round(time.time() - t, 1)

    # ------------------------------------------------------------------ max-gain settings ---------------------- #
    t = time.time()
    maxset = {}
    for c in analysed:
        sc = sens[sens.character == c]
        assert len(sc) == 264
        gmax = int(sc.gains_min.max())
        if gmax < 2:
            continue
        cand = sc[sc.gains_min == gmax]
        best = min(cand.itertuples(), key=setting_key)
        rt = rooted(best.rooting, best.collapse)
        perm = np.array([li[x] for x in rt.leaf_names])
        st_c = S[perm][:, [cidx[c]]]
        r = tp.run_parsimony(rt, st_c, int(best.gain_cost), LOSS_COST)
        assert int(r["gains_min"][0]) == gmax, (c, best)
        evs, nl = gain_events(rt, r["K_min"], 0, int(best.gain_cost), st_c[:, 0], f"c{c}x")
        assert len(evs) == gmax and nl == int(best.losses_at_min_gains)
        events[(c, "max_gains_setting")] = evs
        maxset[c] = {"rooting": best.rooting, "collapse": best.collapse, "gain_cost": int(best.gain_cost),
                     "gains": gmax, "n_settings_with_this_many": int(len(cand)),
                     "label": f"{int(best.gain_cost)}:1, {best.rooting}, collapse {best.collapse}"}
    checks["max_gain_settings_equal_step26_sensitivity"] = {"clusters": len(maxset), "passed": True}
    timings["max_gain_reconstructions_s"] = round(time.time() - t, 1)
    log.info("max-gain reconstructions: %d clusters (%s s)", len(maxset), timings["max_gain_reconstructions_s"])

    # ------------------------------------------------------------------ domains and pairs ---------------------- #
    t = time.time()
    nuc = read_csv_table(P["nuc"])
    # 2026-12-02: counts from the member table / cluster list (were 473 domains, 430 on the tree). Every domain must
    # have a verified gene (step 18 status 'ok'): the pair tables of steps 19/21 and the masks below need every domain.
    # This is a check that stops the run (team lead 2026-12-02), not an assumption.
    if len(nuc) != len(mem) or not nuc.domain_id.is_unique:
        raise SystemExit(f"step 18 table: {len(nuc)} rows for {len(mem)} members of the list, or repeated domain IDs")
    not_ok = nuc[nuc.status != "ok"]
    if len(not_ok):
        raise SystemExit(f"step 18: {len(not_ok)} domain(s) without status 'ok' (step 27 needs every domain): "
                         + "; ".join(f"{d} ({s})" for d, s in zip(not_ok.domain_id, not_ok.status)))
    checks["step18_every_domain_status_ok"] = {"domains": len(nuc), "members_in_list": len(mem),
                                               "status_ok": int((nuc.status == "ok").sum()), "passed": True}
    dom_cluster = dict(zip(nuc.domain_id, nuc.cluster_id))
    dom_leaf = {d: x for d, x, s in zip(nuc.domain_id, nuc.tree_leaf, nuc.tree_status) if s == "leaf_representative"}
    assert len(dom_leaf) == len(set(dom_leaf.values())) == len(ST["cut_cluster"])
    assert {x: c for d, x in dom_leaf.items() for c in [dom_cluster[d]]} == ST["cut_cluster"], \
        "domain leaves / clusters != member table"
    leaf_dom = {x: d for d, x in dom_leaf.items()}
    cols19 = ["domain_id_1", "domain_id_2", "cluster_id_1", "cluster_id_2", "aa_identity", "aa_coverage_shorter"]
    pr = pd.read_csv(P["nt_pairs"], usecols=cols19, dtype={"domain_id_1": str, "domain_id_2": str})
    h21 = pd.read_csv(P["hom_pairs"], usecols=["domain_id_1", "domain_id_2", PROFILE_CALL, "profile_best_evalue"],
                      dtype={"domain_id_1": str, "domain_id_2": str})
    assert len(pr) == len(h21) == len(nuc) * (len(nuc) - 1) // 2      # 2026-12-02: was 473 * 472 // 2
    assert (pr.domain_id_1.values == h21.domain_id_1.values).all() and (pr.domain_id_2.values == h21.domain_id_2.values).all()
    pr["link"] = h21[PROFILE_CALL].astype(str).str.lower().isin(["true", "1", "yes"]).values
    pr["c1"] = pr.cluster_id_1.astype(str)
    pr["c2"] = pr.cluster_id_2.astype(str)
    assert set(pr.domain_id_1) | set(pr.domain_id_2) == set(nuc.domain_id)
    assert all(dom_cluster[d] == c for d, c in zip(pr.domain_id_1, pr.c1))
    pr["same"] = pr.c1 == pr.c2
    checks["pair_tables_aligned"] = {"pairs": len(pr), "steps_19_21_same_order": True, "domain_ids_equal_step18": True}
    between = pr[~pr.same]
    within = pr[pr.same]
    bg_id = between.aa_identity.dropna()
    BG = {"n_pairs": int(len(between)), "n_identity_defined": int(len(bg_id)), "median": float(bg_id.median()),
          "mean": float(bg_id.mean()), "p95": float(bg_id.quantile(BG_QUANTILE)),
          "link_rate": float(between.link.mean()), "n_linked": int(between.link.sum()),
          "within_n_pairs": int(len(within)), "within_mean": float(within.aa_identity.mean()),
          "within_median": float(within.aa_identity.median()), "within_link_rate": float(within.link.mean()),
          "within_n_linked": int(within.link.sum())}
    stats["background"] = BG
    log.info("background: between-cluster aa identity median %.3f, P95 %.3f, link rate %.4f; within mean %.3f, "
             "link rate %.3f", BG["median"], BG["p95"], BG["link_rate"], BG["within_mean"], BG["within_link_rate"])
    # the step-21 numbers of the profile-link justification (were the 2026-11-30 values), from step 21's record
    m21 = json.loads(P["m21"].read_text(encoding="utf-8"))
    PLJ = profile_links_justification(m21)
    VERDICT_RULES["justification"]["profile_links"] = VERDICT_RULES["justification"]["profile_links"].format(**PLJ)
    stats["profile_links_justification"] = {**PLJ, "source": rel(P["m21"]), "step21_run_utc": m21.get("run_utc")}
    # data points for the lab to check (identical domains in two clusters, model/protein mismatches, stray residues)
    CAV = data_caveats(pr, nuc)
    stats["data_caveats"] = CAV
    log.info("data caveats: %d identical between-cluster pairs (%d same gene), %d model mismatches, %d stray-residue "
             "models", len(CAV["identical_between_clusters"]),
             sum(d["same_gene"] for d in CAV["identical_between_clusters"]), len(CAV["structure_mismatches"]),
             len(CAV["stray_residue_models"]))

    # cluster homology over all domains
    hc21 = read_csv_table(P["hom_clusters"]).set_index("cluster_id")
    chom = {}
    for c in clusters:
        doms = [d for d in nuc.domain_id if dom_cluster[d] == c]
        w = within[within.c1 == c]
        if len(doms) < 2:
            chom[c] = {"n_domains": len(doms)}
            continue
        comp = components(doms, list(zip(w.domain_id_1[w.link], w.domain_id_2[w.link])))
        mean_id = float(w.aa_identity.mean())
        rec = {"n_domains": len(doms), "n_pairs": int(len(w)), "mean_identity": mean_id,
               "median_identity": float(w.aa_identity.median()), "frac_linked": float(w.link.mean()),
               "n_components": len(comp), "largest_component_share": len(comp[0]) / len(doms),
               "connected": len(comp) == 1, "identity_above_bg_p95": mean_id > BG["p95"]}
        rec["homology_strong"] = bool(rec["connected"] or rec["largest_component_share"] >= MOSTLY_CONNECTED
                                      or rec["identity_above_bg_p95"])
        # cross-check with step 21's cluster table
        r21 = hc21.loc[c]
        assert int(r21.n_pairs) == rec["n_pairs"] and abs(float(r21.frac_profile_any_e3) - rec["frac_linked"]) < 1e-6
        assert int(r21.n_components_profile_any_e3) == rec["n_components"], c
        chom[c] = rec
    checks["cluster_homology_equals_step21"] = {"clusters": sum(1 for v in chom.values() if v["n_domains"] >= 2),
                                                "pairs_frac_linked_components_equal": True}
    # global sequence families: profile-link components over all 473 domains (links within and between clusters)
    lk_all = pr[pr.link]
    fam_comp = components(list(nuc.domain_id), list(zip(lk_all.domain_id_1, lk_all.domain_id_2)))
    fam_of = {d: k + 1 for k, comp in enumerate(fam_comp) for d in comp}
    fam_clusters = {k + 1: sorted({dom_cluster[d] for d in comp}, key=int) for k, comp in enumerate(fam_comp)}
    FAM = {"n_families": len(fam_comp), "n_single_domain_families": sum(len(c_) == 1 for c_ in fam_comp),
           "n_multi_cluster_families": sum(len(v) >= 2 for v in fam_clusters.values()),
           "multi_cluster_families": {str(k): ";".join(v) for k, v in fam_clusters.items() if len(v) >= 2},
           "largest_family_domains": len(fam_comp[0]),
           "clusters_split_over_several_families": sorted([c for c in clusters if len({fam_of[d] for d in nuc.domain_id
                                                           if dom_cluster[d] == c}) >= 2], key=int)}
    stats["sequence_families"] = FAM
    log.info("profile families: %d over %d domains (%d with several clusters)", FAM["n_families"], len(nuc),
             FAM["n_multi_cluster_families"])

    # ------------------------------------------------------------------ A. gain-clade homology ----------------- #
    pair_idx = {}
    for k, (a, b) in enumerate(zip(pr.domain_id_1.values, pr.domain_id_2.values)):
        pair_idx[(a, b)] = k
        pair_idx[(b, a)] = k
    idv, lkv = pr.aa_identity.to_numpy(), pr.link.to_numpy()
    gch_rows, gcp_rows = [], []
    clade_of = {}                                       # (cluster, reconstruction) -> {domain: event_id}
    for (c, recon), evs in events.items():
        if c == "any" or len(evs) < 2:
            continue
        dmap = {}
        for e in evs:
            for x in e["attributed"]:
                if x in leaf_dom:
                    dmap[leaf_dom[x]] = e["event_id"]
        clade_of[(c, recon)] = dmap
        doms = sorted(dmap)
        same_k, diff_k = [], []
        for a, b in itertools.combinations(doms, 2):
            (same_k if dmap[a] == dmap[b] else diff_k).append(pair_idx[(a, b)])
        testable = sorted({dmap[d] for d in doms})
        cl_pairs = defaultdict(list)
        for a, b in itertools.combinations(doms, 2):
            if dmap[a] != dmap[b]:
                cl_pairs[tuple(sorted((dmap[a], dmap[b])))].append(pair_idx[(a, b)])
        links = [k for k, v in cl_pairs.items() if lkv[v].any()]
        comp = components(testable, links)
        for (ea, eb), v in sorted(cl_pairs.items()):
            gcp_rows.append({"structural_cluster": c, "reconstruction": recon, "gain_clade_a": ea, "gain_clade_b": eb,
                             "n_pairs": len(v), "n_linked": int(lkv[v].sum()), "mean_aa_identity": np.nanmean(idv[v]),
                             "max_aa_identity": np.nanmax(idv[v]), "linked": bool(lkv[v].any())})
        same_k, diff_k = np.array(same_k, int), np.array(diff_k, int)
        mean_diff = float(np.nanmean(idv[diff_k])) if len(diff_k) else np.nan
        if len(testable) < 2:
            cls = "not testable"
        elif len(comp) == 1 or mean_diff > BG["p95"]:
            cls = "homologous"
        elif not links and not (mean_diff > BG["p95"]):
            cls = "background"
        else:
            cls = "mixed"
        n_att_dom = {e["event_id"]: sum(1 for x in e["attributed"] if x in leaf_dom) for e in evs}
        gch_rows.append({
            "structural_cluster": c, "reconstruction": recon,
            "setting": "2:1, midpoint, collapse <0.70 (main)" if recon == "main" else maxset[c]["label"],
            "gains": len(evs), "gain_clades_with_domain": len(testable),
            "gain_clades_without_domain": len(evs) - len(testable),
            "domains_per_gain_clade": ";".join(f"{e['event_id']}:{n_att_dom[e['event_id']]}" for e in evs),
            "n_domains": len(doms),
            "within_clade_n_pairs": len(same_k),
            "within_clade_mean_aa_identity": float(np.nanmean(idv[same_k])) if len(same_k) else np.nan,
            "within_clade_median_aa_identity": float(np.nanmedian(idv[same_k])) if len(same_k) else np.nan,
            "within_clade_frac_linked": float(lkv[same_k].mean()) if len(same_k) else np.nan,
            "across_clade_n_pairs": len(diff_k), "across_clade_mean_aa_identity": mean_diff,
            "across_clade_median_aa_identity": float(np.nanmedian(idv[diff_k])) if len(diff_k) else np.nan,
            "across_clade_max_aa_identity": float(np.nanmax(idv[diff_k])) if len(diff_k) else np.nan,
            "across_clade_n_linked": int(lkv[diff_k].sum()) if len(diff_k) else 0,
            "across_clade_frac_linked": float(lkv[diff_k].mean()) if len(diff_k) else np.nan,
            "gain_clade_pairs": len(cl_pairs), "gain_clade_pairs_linked": len(links),
            "gain_clade_link_components": len(comp),
            "gain_clade_components": " | ".join(",".join(sorted(s)) for s in comp),
            "gain_clades_connected": len(comp) == 1 and len(testable) >= 2,
            "background_median_aa_identity": BG["median"], "background_p95_aa_identity": BG["p95"],
            "background_link_rate": BG["link_rate"],
            "across_above_background_p95": bool(mean_diff > BG["p95"]) if len(diff_k) else False,
            "across_class": cls})
    gch = pd.DataFrame(gch_rows)
    gch["_o"] = gch.structural_cluster.astype(int)
    gch = gch.sort_values(["reconstruction", "_o"], ascending=[False, True]).drop(columns="_o").reset_index(drop=True)
    gcp = pd.DataFrame(gcp_rows)
    across = {(r.structural_cluster, r.reconstruction): r for r in gch.itertuples()}
    timings["homology_s"] = round(time.time() - t, 1)

    # ------------------------------------------------------------------ B. backbone, congruence ---------------- #
    t = time.time()
    afa = read_fasta(P["afa"])
    assert set(afa) == set(leaves)
    ALN = len(next(iter(afa.values())))
    seq_leaf = defaultdict(list)
    for x, s in afa.items():
        seq_leaf[s.replace("-", "")].append(x)
    full = {k.split()[0]: v for k, v in read_fasta(P["full_fa"]).items()}
    span = {k.split()[0]: v for k, v in read_fasta(P["span_fa"]).items()}
    assert set(full) == set(span) == set(nuc.domain_id)
    masks_res = defaultdict(list)                       # leaf -> [(start, end)] 1-based inclusive residue ranges
    placement = Counter()
    unplaced = []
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
    assert not unplaced, f"domains not placed in their leaf: {unplaced}"
    stats["domain_placement"] = {**placement, "unplaced": unplaced,
                                 "off_tree_domains_on_a_leaf": sorted(d for d, s in zip(nuc.domain_id, nuc.tree_status)
                                                                      if s != "leaf_representative"
                                                                      and seq_leaf.get(full[d]))}
    arr_cache, mask_cache = {}, {}

    def aligned(x: str):
        if x not in arr_cache:
            s = afa[x].upper()
            a = np.frombuffer(s.encode(), np.uint8).copy()
            m = np.zeros(ALN, bool)
            cols = np.where(a != GAP)[0]
            for s0, s1 in masks_res.get(x, []):
                m[cols[s0 - 1:s1]] = True
            arr_cache[x], mask_cache[x] = a, m
        return arr_cache[x], mask_cache[x]
    # patristic distances on the uncollapsed midpoint tree (rooting-independent)
    leaf_node = {nm: rt_full.leaf_nodes[i] for i, nm in enumerate(rt_full.leaf_names)}

    def patristic(a: str, b: str) -> float:
        ia, ib = rt_full.leaf_pos[a], rt_full.leaf_pos[b]
        lo_, hi_ = min(ia, ib), max(ia, ib)
        k = leaf_node[a]
        while not (rt_full.lo[k] <= lo_ and rt_full.hi[k] > hi_):
            k = rt_full.parent[k]
        return float(rt_full.depth[leaf_node[a]] + rt_full.depth[leaf_node[b]] - 2 * rt_full.depth[k])
    rngc = np.random.default_rng(SEED)
    for _ in range(20):
        a, b = rngc.choice(len(L), 2, replace=False)
        d_, _, _ = ut.distances_from(ut.leaf_index[L[a]])
        assert abs(d_[ut.leaf_index[L[b]]] - patristic(L[a], L[b])) < 1e-9
    checks["patristic_vs_path_lengths"] = {"pairs": 20, "passed": True}
    ev_main_of = {}
    for c in analysed:
        for e in events[(c, "main")]:
            for x in e["attributed"]:
                ev_main_of[(c, x)] = e["event_id"]
    cong_rows = []
    for k in np.where(pr.same.to_numpy())[0]:
        a, b = pr.domain_id_1.iat[k], pr.domain_id_2.iat[k]
        if a not in dom_leaf or b not in dom_leaf:
            continue
        c = pr.c1.iat[k]
        xa, xb = dom_leaf[a], dom_leaf[b]
        A, MA = aligned(xa)
        B, MB = aligned(xb)
        bb, ncol = backbone_identity(A, B, MA, MB)
        if ncol < MIN_BACKBONE_COLS:
            bb = np.nan
        di = float(idv[k])
        rel_ = host_relation(tax[xa], tax[xb])
        ea, eb = ev_main_of.get((c, xa), ""), ev_main_of.get((c, xb), "")
        cong_rows.append({
            "structural_cluster": c, "domain_id_1": a, "domain_id_2": b, "leaf_1": xa, "leaf_2": xb,
            "gain_clade_1": ea, "gain_clade_2": eb,
            "same_gain_clade": (ea == eb) if ea and eb else "",
            "domain_aa_identity": di, "profile_linked": bool(lkv[k]), "backbone_identity": bb,
            "backbone_columns": ncol, "domain_minus_backbone": di - bb if not (np.isnan(di) or np.isnan(bb)) else np.nan,
            "patristic_distance": patristic(xa, xb), "host_relation": rel_,
            "phylum_1": tax[xa]["phylum"], "phylum_2": tax[xb]["phylum"],
            "kingdom_1": tax[xa]["kingdom"], "kingdom_2": tax[xb]["kingdom"],
            "organism_1": lt.at[xa, "organism"], "organism_2": lt.at[xb, "organism"]})
    cong = pd.DataFrame(cong_rows)
    cong["flag_domain_much_more_similar"] = cong.domain_minus_backbone >= FLAG_EXCESS
    stats["congruence"] = {"pairs": int(len(cong)), "pairs_backbone_defined": int(cong.backbone_identity.notna().sum()),
                           "pairs_flagged": int(cong.flag_domain_much_more_similar.sum()),
                           "median_backbone_columns": float(cong.backbone_columns.median()),
                           "flagged_by_relation": dict(Counter(cong[cong.flag_domain_much_more_similar].host_relation)),
                           "flagged_by_cluster": dict(Counter(cong[cong.flag_domain_much_more_similar]
                                                              .structural_cluster))}
    # Mantel per cluster
    mantel_rows = []
    for c in analysed:
        doms = sorted(d for d in dom_leaf if dom_cluster[d] == c)
        if len(doms) < MANTEL_MIN_N:
            continue
        sub = cong[cong.structural_cluster == c]
        key = {(r.domain_id_1, r.domain_id_2): r for r in sub.itertuples()}
        n = len(doms)
        D = {k_: np.full((n, n), np.nan) for k_ in ("dom", "bb", "pat")}
        for i, j in itertools.combinations(range(n), 2):
            r = key.get((doms[i], doms[j])) or key.get((doms[j], doms[i]))
            for k_, v in (("dom", 1 - r.domain_aa_identity), ("bb", 1 - r.backbone_identity),
                          ("pat", r.patristic_distance)):
                D[k_][i, j] = D[k_][j, i] = v
        dropped = []
        keep = list(range(n))
        while True:
            miss = [sum(np.isnan(D["dom"][i, j]) or np.isnan(D["bb"][i, j]) for j in keep if j != i) for i in keep]
            if max(miss) == 0:
                break
            worst = keep[int(np.argmax(miss))]
            dropped.append(doms[worst])
            keep.remove(worst)
        row = {"structural_cluster": c, "n_domains_on_tree": n, "n_used": len(keep), "dropped_missing": ";".join(dropped)}
        if len(keep) >= MANTEL_MIN_N:
            sel = np.ix_(keep, keep)
            for k_, use in (("bb", "mantel_backbone"), ("pat", "mantel_patristic")):
                m = mantel(D["dom"][sel], D[k_][sel], args.n_perm, rng_for(use, int(c)))
                nm = "backbone" if k_ == "bb" else "patristic"
                row.update({f"r_{nm}": m["r"], f"p_{nm}": m["p"], f"method_{nm}": m["method"],
                            f"n_perm_{nm}": m["n_perm"]})
            iu = np.triu_indices(len(keep), 1)
            row["mean_domain_identity"] = float(np.mean(1 - D["dom"][sel][iu]))
            row["mean_backbone_identity"] = float(np.mean(1 - D["bb"][sel][iu]))
        mantel_rows.append(row)
    mt = pd.DataFrame(mantel_rows)
    for nm in ("backbone", "patristic"):
        mt[f"q_{nm}"] = bh(mt[f"p_{nm}"].to_numpy(float))
    mt["congruent_q_lt_0.05"] = mt.q_backbone < 0.05
    mtd = mt.set_index("structural_cluster")

    # cross-phylum gain clades
    rng_bg = rng_for("cross_taxon_bg")
    Sany = S[:, cidx["any"]]
    cross_rows = []
    for c in analysed:
        for e in events[(c, "main")]:
            cut_car = [x for x in e["attributed"] if x in leaf_dom]
            phyla = sorted({tax[x]["phylum"] for x in cut_car} - {""})
            if len(phyla) < 2:
                continue
            pairs_ = [(a, b) for a, b in itertools.combinations(cut_car, 2)
                      if tax[a]["phylum"] and tax[b]["phylum"] and tax[a]["phylum"] != tax[b]["phylum"]]
            vals = []
            for a, b in pairs_:
                A, MA = aligned(a)
                B, MB = aligned(b)
                v, ncol = backbone_identity(A, B, MA, MB)
                if ncol >= MIN_BACKBONE_COLS:
                    vals.append(v)
            # background: random cross-phylum pairs of leaves of the same two phyla whose domain state is known and
            # whose domain (if any) is masked: < 280 aa (not screened, no room for a domain), inspected without a cut,
            # or domain cut (masked); covered and unprocessed leaves (possible unmasked domain) and the cluster's own
            # carriers are left out
            car_set = set(L[i] for i in np.where(S[:, cidx[c]] == 1)[0])
            bg_vals = []
            bg_level = []
            king_of = {tax[x]["phylum"]: tax[x]["kingdom"] for x in cut_car}

            def pool(ph):
                """Background leaves of phylum ph; if it has none besides the carriers, those of its kingdom
                (other phyla), recorded in background_level."""
                pl = [x for i, x in enumerate(L) if tax[x]["phylum"] == ph and ST["leaf_class"][i] in BG_CLASSES
                      and x not in car_set]
                if pl:
                    return pl, ph
                kg = king_of[ph]
                return ([x for i, x in enumerate(L) if tax[x]["kingdom"] == kg and tax[x]["phylum"] not in phyla
                         and ST["leaf_class"][i] in BG_CLASSES and x not in car_set], f"kingdom {kg} (other phyla)")
            for pa, pb in itertools.combinations(phyla, 2):
                pool_a, la_ = pool(pa)
                pool_b, lb_ = pool(pb)
                bg_level.append(f"{la_} x {lb_}")
                if not pool_a or not pool_b:
                    continue
                for _ in range(CROSS_BG_PAIRS):
                    a = pool_a[rng_bg.integers(len(pool_a))]
                    b = pool_b[rng_bg.integers(len(pool_b))]
                    A, MA = aligned(a)
                    B, MB = aligned(b)
                    v, ncol = backbone_identity(A, B, MA, MB)
                    if ncol >= MIN_BACKBONE_COLS:
                        bg_vals.append(v)
            bg_vals = np.array(bg_vals)
            med = float(np.median(vals)) if vals else np.nan
            p95 = float(np.quantile(bg_vals, 0.95)) if len(bg_vals) else np.nan
            dom_vals = [idv[pair_idx[(leaf_dom[a], leaf_dom[b])]] for a, b in pairs_]
            cross_rows.append({
                "structural_cluster": c, "event_id": e["event_id"], "gains_in_cluster": len(events[(c, "main")]),
                "n_carriers_attributed": len(e["attributed"]), "n_cut_carriers": len(cut_car),
                "phyla": ";".join(phyla),
                "kingdoms": ";".join(sorted({tax[x]["kingdom"] for x in cut_car} - {""})),
                "n_cross_phylum_pairs": len(pairs_), "carrier_backbone_identity_median": med,
                "carrier_backbone_identity_min": float(np.min(vals)) if vals else np.nan,
                "carrier_backbone_identity_max": float(np.max(vals)) if vals else np.nan,
                "carrier_domain_identity_median": float(np.nanmedian(dom_vals)) if dom_vals else np.nan,
                "background_level": "; ".join(bg_level), "background_n_pairs": int(len(bg_vals)),
                "background_backbone_identity_median": float(np.median(bg_vals)) if len(bg_vals) else np.nan,
                "background_backbone_identity_p95": p95,
                "carrier_median_percentile_in_background": float((bg_vals < med).mean() * 100) if len(bg_vals) else np.nan,
                "whole_gene_transfer_hint": bool(med > p95) if len(bg_vals) and vals else False,
                "_bg": bg_vals, "_car": np.array(vals)})
    cross = pd.DataFrame(cross_rows)
    timings["congruence_s"] = round(time.time() - t, 1)
    log.info("congruence: %d within-cluster pairs on the tree, %d flagged; Mantel for %d clusters; %d cross-phylum "
             "gain clades (%s s)", len(cong), int(cong.flag_domain_much_more_similar.sum()), len(mt), len(cross),
             timings["congruence_s"])

    # ------------------------------------------------------------------ C. trait level ------------------------- #
    t = time.time()
    # the null of step 26 re-drawn (same seed scheme) for the histogram; checked against step 26's summary
    seed26 = int(m26["params"]["seed"])
    known_any = Sany != -1
    pools = {"inspected": np.where(known_any & ST["ge280"])[0], "all_leaves": np.where(known_any)[0]}
    base = S[perm_main, cidx["any"]].copy()
    base[base == 1] = 0
    base_K = tp.leaf_K(base[:, None])[:, 0, :]
    inv_pm = np.empty(len(L), int)
    inv_pm[perm_main] = np.arange(len(L))
    n_any = int((Sany == 1).sum())
    wg = 2 * tp.B_LEX + 1
    null_any = {}
    for pn, code in (("inspected", 1), ("all_leaves", 2)):
        rng = np.random.default_rng(np.random.SeedSequence(seed26, spawn_key=(0, code, 2)))
        pool_pos = inv_pm[pools[pn]]
        gains = []
        done = 0
        n_draws = int(m26["params"]["n_null_gains"])
        while done < n_draws:
            cnum = min(1000, n_draws - done)
            keys = rng.random((cnum, len(pool_pos)))
            sets = pool_pos[np.argpartition(keys, n_any - 1, axis=1)[:, :n_any]]
            Kl = np.repeat(base_K[:, None, :], cnum, axis=1)
            colsr = np.repeat(np.arange(cnum), n_any)
            Kl[sets.ravel(), colsr, 0] = tp.INF_K
            Kl[sets.ravel(), colsr, 1] = 0
            K = tp.sankoff(rt_main, Kl, np.full(cnum, wg), np.full(cnum, LOSS_COST * tp.B_LEX))
            T0, T1 = tp.root_totals(K, np.full(cnum, wg))
            gains.append(tp.decode(T0, T1, 2, LOSS_COST, "min")["gains"])
            done += cnum
        gains = np.concatenate(gains)
        obs = int(num("any", "gains_main"))
        summ = {"median": float(np.median(gains)), "mean": float(gains.mean()),
                "q025": float(np.quantile(gains, 0.025)), "q975": float(np.quantile(gains, 0.975)),
                "p": (1 + int((gains <= obs).sum())) / (len(gains) + 1)}
        for k_, col in (("median", f"null_gains_median_{pn}"), ("mean", f"null_gains_mean_{pn}"),
                        ("q025", f"null_gains_q025_{pn}"), ("q975", f"null_gains_q975_{pn}"),
                        ("p", f"p_fewer_gains_{pn}")):
            assert abs(summ[k_] - num("any", col)) < 1e-4 * max(1, abs(num("any", col))), (pn, k_, summ[k_])
        null_any[pn] = gains
    checks["trait_null_equals_step26"] = {"pools": list(null_any), "draws": int(m26["params"]["n_null_gains"]),
                                         "median_mean_q025_q975_p_equal": True}
    # trait gain clades
    tev = events[("any", "main")]
    lab_of_dom = {}
    trait_rows = []
    ev26_any = ev26[ev26.character == "any"].set_index("event_id")
    for e in tev:
        doms = [leaf_dom[x] for x in e["attributed"] if x in leaf_dom]
        for d in doms:
            lab_of_dom[d] = e["event_id"]
        cl_in = sorted({dom_cluster[d] for d in doms}, key=int)
        ks = [pair_idx[(a, b)] for a, b in itertools.combinations(doms, 2) if dom_cluster[a] != dom_cluster[b]]
        ks = np.array(ks, int)
        linked_cp = sorted({tuple(sorted((pr.c1.iat[k], pr.c2.iat[k]), key=int)) for k in ks if lkv[k]})
        trait_rows.append({
            "event_id": e["event_id"], "n_carriers_attributed": len(e["attributed"]), "n_cut_domains": len(doms),
            "n_clusters": len(cl_in), "clusters": ";".join(cl_in),
            "n_profile_families": len({fam_of[d] for d in doms}),
            "profile_families": ";".join(str(f) for f in sorted({fam_of[d] for d in doms})),
            "clusters_step26": ev26_any.at[e["event_id"], "clusters_in_clade"],
            "n_cluster_gains_nested": ev26_any.at[e["event_id"], "n_cluster_gains_nested"],
            "phyla": ";".join(sorted({tax[x]["phylum"] for x in e["attributed"]} - {""})),
            "n_between_cluster_pairs": len(ks),
            "between_mean_aa_identity": float(np.nanmean(idv[ks])) if len(ks) else np.nan,
            "between_max_aa_identity": float(np.nanmax(idv[ks])) if len(ks) else np.nan,
            "between_n_linked": int(lkv[ks].sum()) if len(ks) else 0,
            "between_frac_linked": float(lkv[ks].mean()) if len(ks) else np.nan,
            "linked_cluster_pairs": ";".join(f"{a}-{b}" for a, b in linked_cp)})
    trait = pd.DataFrame(trait_rows)
    assert len(lab_of_dom) == len(dom_leaf), (len(lab_of_dom), len(dom_leaf))     # 2026-12-02: was 430
    # permutation: between-cluster pairs of on-tree domains in the same trait gain clade vs label shuffles
    dl = sorted(lab_of_dom)
    di_ = {d: i for i, d in enumerate(dl)}
    bt = between[between.domain_id_1.isin(lab_of_dom) & between.domain_id_2.isin(lab_of_dom)]
    I = np.array([di_[d] for d in bt.domain_id_1])
    J = np.array([di_[d] for d in bt.domain_id_2])
    bl, bi = bt.link.to_numpy(), bt.aa_identity.to_numpy()
    labs_list = sorted(set(lab_of_dom.values()))
    lab = np.array([labs_list.index(lab_of_dom[d]) for d in dl])
    same_obs = lab[I] == lab[J]
    obs_link, obs_id = float(bl[same_obs].mean()), float(np.nanmean(bi[same_obs]))
    rngp = rng_for("trait_perm")
    nl_ge = ni_ge = 0
    for _ in range(TRAIT_PERM):
        pl = rngp.permutation(lab)
        sm = pl[I] == pl[J]
        nl_ge += bl[sm].mean() >= obs_link - 1e-12
        ni_ge += np.nanmean(bi[sm]) >= obs_id - 1e-12
    TRAIT = {
        "gains_main": int(num("any", "gains_main")), "gains_main_max_tied": int(num("any", "gains_main_max_tied")),
        "losses_main": int(num("any", "losses_main")),
        "gains_min_all_settings": int(num("any", "gains_min_all_settings")),
        "gains_max_all_settings": int(num("any", "gains_max_all_settings")),
        "null_median_inspected": num("any", "null_gains_median_inspected"),
        "null_q025_inspected": num("any", "null_gains_q025_inspected"),
        "null_q975_inspected": num("any", "null_gains_q975_inspected"),
        "p_fewer_inspected": num("any", "p_fewer_gains_inspected"),
        "null_median_all_leaves": num("any", "null_gains_median_all_leaves"),
        "p_fewer_all_leaves": num("any", "p_fewer_gains_all_leaves"),
        "mpd_ses_inspected": num("any", "mpd_ses_inspected"), "mntd_ses_inspected": num("any", "mntd_ses_inspected"),
        "n_carriers": int(num("any", "n_carriers")),
        "n_gain_clades": len(tev), "n_gain_clades_several_clusters": int((trait.n_clusters >= 2).sum()),
        "carriers_in_several_cluster_clades": int(trait[trait.n_clusters >= 2].n_carriers_attributed.sum()),
        "max_clusters_in_a_clade": int(trait.n_clusters.max()),
        "between_pairs_same_trait_clade": int(same_obs.sum()),
        "between_same_trait_clade_link_rate": obs_link, "between_same_trait_clade_mean_identity": obs_id,
        "between_other_trait_clade_link_rate": float(bl[~same_obs].mean()),
        "between_other_trait_clade_mean_identity": float(np.nanmean(bi[~same_obs])),
        "perm_p_link": (1 + nl_ge) / (TRAIT_PERM + 1), "perm_p_identity": (1 + ni_ge) / (TRAIT_PERM + 1),
        "n_perm": TRAIT_PERM}
    sa = sens[(sens.character == "any")]
    one = sa[sa.gains_min == 1]
    TRAIT["settings_with_1_gain"] = int(len(one))
    TRAIT["settings_with_1_gain_list"] = sorted({f"gain:loss {r.gain_cost}:1 with support {r.collapse} collapsed"
                                                 for r in one.itertuples()})
    TRAIT["settings_with_1_gain_rootings"] = int(one.rooting.nunique())
    TRAIT["losses_when_1_gain_min"] = int(one.losses_at_min_gains.min()) if len(one) else None
    TRAIT["losses_when_1_gain_max"] = int(one.losses_at_min_gains.max()) if len(one) else None
    msa = sa[(sa.rooting == "midpoint") & (sa.collapse == "<0.70")].set_index("gain_cost")
    TRAIT["gains_by_cost_main_root"] = {int(g): int(msa.at[g, "gains_min"]) for g in msa.index}
    TRAIT["losses_by_cost_main_root"] = {int(g): int(msa.at[g, "losses_at_min_gains"]) for g in msa.index}
    # profile families and trait gain clades
    fam_tc = defaultdict(set)
    for d, e_ in lab_of_dom.items():
        fam_tc[fam_of[d]].add(e_)
    TRAIT["n_profile_families_on_tree"] = len(fam_tc)
    TRAIT["profile_families_in_several_trait_clades"] = int(sum(len(v) >= 2 for v in fam_tc.values()))
    TRAIT["trait_clades_with_several_families"] = int((trait.n_profile_families >= 2).sum())
    TRAIT["trait_clades_several_clusters_one_family"] = int(((trait.n_clusters >= 2)
                                                             & (trait.n_profile_families == 1)).sum())
    # pre-specified trait reading (two parts: across lineages = between trait gain clades; within a trait gain clade)
    sep = (TRAIT["gains_main"] >= 2 and TRAIT["p_fewer_inspected"] >= 0.05
           and TRAIT["between_other_trait_clade_link_rate"] < 0.05)
    rel_within = TRAIT["perm_p_link"] < 0.05
    TRAIT["separate_insertions_across_lineages"] = bool(sep)       # for the report's wording (no new rule)
    TRAIT["related_clusters_within_lineages"] = bool(rel_within)
    TRAIT["reading_across_lineages"] = ("separate insertions: as many trait gains as random placement among long "
                                        "archaellins, and the domains of different trait gain clades unrelated"
                                        if sep else "not decided")
    TRAIT["reading_within_lineages"] = ("different structural clusters inside one trait gain clade are profile-linked "
                                        "more often than chance: one insertion that later diverged is supported for "
                                        "the linked clusters" if rel_within else
                                        "clusters inside one trait gain clade are no more related than chance")
    TRAIT["reading"] = ("several separate insertions in different archaellin lineages; within a lineage, related "
                        "clusters (one insertion that diverged)" if sep and rel_within else
                        "several separate insertions" if sep else
                        "related domains within trait clades" if rel_within else "not decided")
    stats["trait"] = {k: v for k, v in TRAIT.items()}
    timings["trait_s"] = round(time.time() - t, 1)
    log.info("trait: %d gains (null median %.0f, p %.3f); same-trait-clade between-cluster link rate %.4f vs %.4f "
             "(perm p %.3f) -> %s", TRAIT["gains_main"], TRAIT["null_median_inspected"], TRAIT["p_fewer_inspected"],
             obs_link, TRAIT["between_other_trait_clade_link_rate"], TRAIT["perm_p_link"], TRAIT["reading"])

    # ------------------------------------------------------------------ insertion sites (supplementary) -------- #
    ins = None
    ins_by_clade = {}
    if step20_fresh:
        ins = read_csv_table(P["ins_sites"])
        need = {"domain_id", "cluster_id", "ref_idx_N", "ref_idx_C", "status", "hotspot_site_id"}
        miss = need - set(ins.columns)
        if miss:
            raise SystemExit(f"step 20 table lacks columns {sorted(miss)}")
        assert set(ins.domain_id) == set(nuc.domain_id)
        refN = {d: (float(v) if v != "" else np.nan) for d, v in zip(ins.domain_id, ins.ref_idx_N)}
        for (c, recon), dmap in clade_of.items():
            if recon != "main":
                continue
            med = {}
            for evid in sorted(set(dmap.values())):
                v = [refN[d] for d, e in dmap.items() if e == evid and not np.isnan(refN[d])]
                med[evid] = float(np.median(v)) if v else np.nan
            vals = [v for v in med.values() if not np.isnan(v)]
            spread = (max(vals) - min(vals)) if len(vals) >= 2 else np.nan
            ins_by_clade[c] = {"medians": med, "max_difference": spread,
                               "class": ("same site" if spread <= SAME_SITE_RES else
                                         "distinct sites" if spread > DISTINCT_SITE_RES else "adjacent sites")
                               if not np.isnan(spread) else "not testable"}
        gch["insertion_N_median_by_gain_clade"] = [
            ";".join(f"{k}:{v:g}" for k, v in ins_by_clade[r.structural_cluster]["medians"].items())
            if r.reconstruction == "main" and r.structural_cluster in ins_by_clade else "" for r in gch.itertuples()]
        gch["insertion_sites_across_gain_clades"] = [
            ins_by_clade[r.structural_cluster]["class"] if r.reconstruction == "main" and r.structural_cluster in
            ins_by_clade else "" for r in gch.itertuples()]
        gch["insertion_note"] = np.where(gch.insertion_sites_across_gain_clades != "",
                                         "step 20; NOT used in the verdict unless --use-insertion-sites", "")

    # ------------------------------------------------------------------ verdicts -------------------------------- #
    n_settings = int((sens.character == "any").sum())
    n_roots = len(m26["params"]["rootings"])
    assert n_settings == n_roots * 3 * 4
    vrows = []
    for c in clusters:
        aset = dist.at[c, "analysis_set"]
        r = {"structural_cluster": c, "analysis_set": aset, "n_in_cluster_file": int(dist.at[c, "n_in_cluster_file"]),
             "n_on_tree": int(dist.at[c, "n_on_tree"]), "n_carriers": int(dist.at[c, "n_carriers"]),
             "n_carriers_covered": int(dist.at[c, "n_carriers_covered"]),
             "n_domain_carriers_on_tree": sum(1 for d in dom_leaf if dom_cluster[d] == c),
             "partial_cluster_on_tree": dist.at[c, "partial_cluster_on_tree"] == "True" or
             dist.at[c, "partial_cluster_on_tree"] == "yes",
             "analysed_only_with_covered_leaves": dist.at[c, "analysed_only_with_covered_leaves"] in ("True", "yes")}
        h = chom.get(c, {})
        r.update({"n_domains_with_sequence": h.get("n_domains", 0), "within_n_pairs": h.get("n_pairs", 0),
                  "within_mean_aa_identity": h.get("mean_identity", np.nan),
                  "within_median_aa_identity": h.get("median_identity", np.nan),
                  "background_p95_aa_identity": BG["p95"],
                  "within_identity_above_background_p95": h.get("identity_above_bg_p95", ""),
                  "within_frac_profile_linked": h.get("frac_linked", np.nan),
                  "profile_components": h.get("n_components", ""),
                  "largest_profile_component_share": h.get("largest_component_share", np.nan),
                  "profile_connected": h.get("connected", ""), "cluster_homology": (
                      "strong" if h.get("homology_strong") else "weak") if "homology_strong" in h else ""})
        if aset.startswith("analysed"):
            sc = sens[sens.character == c]
            msc = sc[(sc.rooting == "midpoint") & (sc.collapse == "<0.70")].set_index("gain_cost").gains_min
            r.update({
                "gains_main": int(num(c, "gains_main")), "gains_main_max_tied": int(num(c, "gains_main_max_tied")),
                "gains_min_all_settings": int(num(c, "gains_min_all_settings")),
                "gains_max_all_settings": int(num(c, "gains_max_all_settings")),
                "share_settings_1_gain": float((sc.gains_min == 1).mean()),
                "share_settings_ge2_gains": float((sc.gains_min >= 2).mean()),
                "gains_by_cost_main_root": ";".join(f"{g}:1={int(msc[g])}" for g in sorted(msc.index)),
                "lowest_gain_cost_with_1_gain_main_root": next((int(g) for g in sorted(msc.index) if msc[g] == 1), ""),
                "q_fewer_gains_inspected": num(c, "q_fewer_gains_inspected"),
                "mpd_ses_inspected": num(c, "mpd_ses_inspected"), "mpd_q_inspected": num(c, "mpd_q_inspected"),
                "n_phyla": int(num(c, "n_phyla")), "n_kingdoms": int(num(c, "n_kingdoms")),
                "phyla": dist.at[c, "phyla"],
                "n_interrupting": int(num(c, "n_interrupting")),
                "n_int_paralog_same_genome": int(num(c, "n_int_paralog_same_genome")),
                "n_int_absent_genome_without_carrier": int(num(c, "n_int_absent_genome_without_carrier")),
                "n_int_lt280": int(num(c, "n_int_lt280"))})
            am = across.get((c, "main"))
            ax_ = across.get((c, "max_gains_setting"))
            r.update({"across_class_main": am.across_class if am is not None else "",
                      "across_mean_aa_identity_main": am.across_clade_mean_aa_identity if am is not None else np.nan,
                      "across_frac_linked_main": am.across_clade_frac_linked if am is not None else np.nan,
                      "gain_clades_linked_main": (f"{am.gain_clade_pairs_linked}/{am.gain_clade_pairs}"
                                                  if am is not None else ""),
                      "max_gain_setting": maxset[c]["label"] if c in maxset else "",
                      "gains_max_gain_setting": maxset[c]["gains"] if c in maxset else 1,
                      "across_class_max_gain_setting": ax_.across_class if ax_ is not None else ""})
            mrow = mtd.loc[c] if c in mtd.index else None
            r.update({"mantel_n": int(mrow.n_used) if mrow is not None else 0,
                      "mantel_r_backbone": float(mrow.r_backbone) if mrow is not None and "r_backbone" in mrow
                      and pd.notna(mrow.r_backbone) else np.nan,
                      "mantel_q_backbone": float(mrow.q_backbone) if mrow is not None and pd.notna(mrow.q_backbone)
                      else np.nan,
                      "mantel_r_patristic": float(mrow.r_patristic) if mrow is not None and pd.notna(mrow.r_patristic)
                      else np.nan,
                      "mantel_q_patristic": float(mrow.q_patristic) if mrow is not None and pd.notna(mrow.q_patristic)
                      else np.nan,
                      "n_pairs_domain_much_more_similar": int(cong[(cong.structural_cluster == c)
                                                                   & cong.flag_domain_much_more_similar].shape[0]),
                      "n_cross_phylum_gain_clades": int((cross.structural_cluster == c).sum()) if len(cross) else 0,
                      "whole_gene_transfer_hint": bool(cross[cross.structural_cluster == c].whole_gene_transfer_hint.any())
                      if len(cross) else False})
            # ---- the rules ----
            gm = r["gains_main"]
            reason = ""
            if r["analysed_only_with_covered_leaves"]:
                v, rule = V_UNDECIDED, "R1"
                reason = (f"only {r['n_domain_carriers_on_tree']} cut domain on the tree; the second carrier is a "
                          "near-identical protein covered by it (step 25)")
            elif gm == 1:
                strong = h.get("homology_strong", False)
                v, rule = (V_FOUNDER, "R2") if strong else (V_DIVERGED, "R3")
                bits = []
                if h.get("connected"):
                    bits.append("all domains profile-connected")
                elif h.get("largest_component_share", 0) >= MOSTLY_CONNECTED:
                    bits.append(f"{h['largest_component_share']:.0%} of the domains in one profile-linked group")
                if h.get("identity_above_bg_p95"):
                    bits.append(f"mean identity {h['mean_identity']:.1%} > background P95 {BG['p95']:.1%}")
                if not strong:
                    bits.append(f"mean identity {h.get('mean_identity', np.nan):.1%} (background P95 "
                                f"{BG['p95']:.1%}); {h.get('n_components', '?')} profile groups, largest "
                                f"{h.get('largest_component_share', np.nan):.0%}")
                reason = "1 gain; " + "; ".join(bits)
            else:
                cls = am.across_class if am is not None else "not testable"
                site_ok = True
                if args.use_insertion_sites and c in ins_by_clade:
                    site_ok = ins_by_clade[c]["class"] != "same site"
                if cls == "homologous":
                    v, rule = V_SPREAD, "R4"
                    reason = (f"{gm} gains; gain clades homologous ({am.gain_clade_pairs_linked} of "
                              f"{am.gain_clade_pairs} clade pairs profile-linked, {am.gain_clade_link_components} "
                              f"linked group; across-clade identity {am.across_clade_mean_aa_identity:.1%})")
                elif (cls == "background" and r["n_domain_carriers_on_tree"] >= CONVERGENT_MIN_CARRIERS
                      and r["q_fewer_gains_inspected"] < TREE_Q and site_ok):
                    v, rule = V_CONVERGENT, "R5"
                    reason = (f"{gm} gains; no profile link between gain clades and across-clade identity "
                              f"{am.across_clade_mean_aa_identity:.1%} <= background P95 {BG['p95']:.1%}")
                else:
                    v, rule = V_UNDECIDED, "R6"
                    if cls == "background" and not site_ok:
                        why = "gain clades at background similarity but at the same insertion site"
                    elif cls == "background" and r["n_domain_carriers_on_tree"] < CONVERGENT_MIN_CARRIERS:
                        why = (f"gain clades at background similarity, but only {r['n_domain_carriers_on_tree']} "
                               "carriers (one pair decides)")
                    elif cls == "background":
                        why = (f"gain clades at background similarity, but the carriers are not fewer gains than "
                               f"random (q = {r['q_fewer_gains_inspected']:.2f})")
                    elif cls == "mixed":
                        why = (f"mixed: {am.gain_clade_pairs_linked} of {am.gain_clade_pairs} gain-clade pairs "
                               f"linked, {am.gain_clade_link_components} separate groups")
                    else:
                        why = "fewer than 2 gain clades hold a cut domain"
                    reason = f"{gm} gains; {why}"
            # borderline: the decision rests on the identity criterion alone, within BORDERLINE of BG_P95
            border = ""
            if rule in ("R2", "R3"):
                only_id = not h.get("connected") and h.get("largest_component_share", 0) < MOSTLY_CONNECTED
                gap = h.get("mean_identity", np.nan) - BG["p95"]
                if only_id and abs(gap) < BORDERLINE:
                    border = (f"cluster homology decided by mean identity alone, {100 * gap:+.1f} points from the "
                              f"background P95 (profile groups: {h.get('n_components')}, largest "
                              f"{h.get('largest_component_share', np.nan):.0%})")
            elif rule in ("R4", "R5", "R6") and am is not None and not am.gain_clades_connected \
                    and abs(am.across_clade_mean_aa_identity - BG["p95"]) < BORDERLINE:
                border = (f"across-clade identity {100 * (am.across_clade_mean_aa_identity - BG['p95']):+.1f} points "
                          "from the background P95")
            if border:
                reason += f" [borderline: {border}]"
            # sensitivity (reported, never the verdict unless --use-insertion-sites): R5 with the site condition
            if step20_fresh:
                alt = v
                if rule == "R5" and c in ins_by_clade and ins_by_clade[c]["class"] == "same site":
                    alt = V_UNDECIDED
                r["insertion_sites_across_gain_clades"] = ins_by_clade[c]["class"] if c in ins_by_clade else ""
                r["verdict_if_insertion_sites_used"] = alt
            r.update({"verdict": v, "verdict_rule": rule, "verdict_reason": reason, "borderline": border != "",
                      "global_profile_families": len({fam_of[d] for d in nuc.domain_id if dom_cluster[d] == c})})
            stab = f"{r['share_settings_1_gain']:.0%} of {n_settings} settings give 1 gain"
            if gm >= 2 and r["lowest_gain_cost_with_1_gain_main_root"] != "":
                stab += f"; 1 gain at gain:loss >= {r['lowest_gain_cost_with_1_gain_main_root']}:1 (midpoint, <0.70)"
            elif gm >= 2:
                stab += "; >= 2 gains at every cost ratio (midpoint, <0.70)"
            r["stability"] = stab
        else:
            r.update({"verdict": V_SINGLETON if c in singletons else V_NOLEAF, "verdict_rule": "R0",
                      "verdict_reason": "one carrier leaf: one gain by definition, not tested" if c in singletons
                      else "no carrier leaf on the tree", "stability": "", "borderline": False,
                      "global_profile_families": len({fam_of[d] for d in nuc.domain_id if dom_cluster[d] == c})})
        vrows.append(r)
    ver = pd.DataFrame(vrows)
    va = ver[ver.analysis_set.str.startswith("analysed")]
    assert len(va) == len(analysed) and va.verdict.isin(VERDICTS).all() and va.structural_cluster.is_unique
    assert ver.structural_cluster.is_unique and len(ver) == len(clusters)     # 2026-12-02: were 45 / 117
    checks["one_verdict_per_analysed_cluster"] = {"analysed": len(va), "categories": dict(Counter(va.verdict)),
                                                  "passed": True}
    vcount = {v: int((va.verdict == v).sum()) for v in VERDICTS}
    vpartial = {v: sorted(va[(va.verdict == v) & va.partial_cluster_on_tree].structural_cluster, key=int)
                for v in VERDICTS}
    vlists = {v: sorted(va[va.verdict == v].structural_cluster, key=int) for v in VERDICTS}
    stats["verdicts"] = {"counts": vcount, "clusters": vlists, "partial": vpartial,
                         "not_tested_single_carrier": len(singletons), "not_tested_no_leaf": noleaf}
    log.info("verdicts: %s", vcount)

    # ------------------------------------------------------------------ summary table ------------------------ #
    srows = []

    def add(q, v, src):
        srows.append({"quantity": q, "value": v, "source": src})
    add("clusters in the cluster file", len(clusters), "step 26 distribution table")
    add("analysed clusters (>= 2 carriers)", len(analysed), "step 26")
    add("single-carrier clusters (not tested)", len(singletons), "step 26")
    add("clusters without a carrier on the tree", len(noleaf), "step 26")
    for v in VERDICTS:
        add(f"verdict: {v}", vcount[v], "this step")
    add("cluster-file members", int(dist.at["any", "n_in_cluster_file"]), "step 26")
    add("cluster-file members on the tree", int(dist.at["any", "n_on_tree"]), "step 26")
    add("between-cluster aa identity, median", BG["median"], "step 19 pairs")
    add("between-cluster aa identity, 95th percentile", BG["p95"], "step 19 pairs")
    add("within-cluster aa identity, mean", BG["within_mean"], "step 19 pairs")
    add("between-cluster aa identity, mean", BG["mean"], "step 19 pairs")
    add("within-cluster pairs profile-linked, share", BG["within_link_rate"], "step 21 pairs")
    add("between-cluster pairs profile-linked, share", BG["link_rate"], "step 21 pairs")
    for k_ in ("gains_main", "gains_main_max_tied", "losses_main", "null_median_inspected", "p_fewer_inspected",
               "null_median_all_leaves", "n_gain_clades_several_clusters", "carriers_in_several_cluster_clades",
               "between_same_trait_clade_link_rate", "between_other_trait_clade_link_rate", "perm_p_link",
               "between_same_trait_clade_mean_identity", "between_other_trait_clade_mean_identity",
               "perm_p_identity", "settings_with_1_gain", "losses_when_1_gain_min", "gains_min_all_settings",
               "gains_max_all_settings"):
        add(f"trait any: {k_}", TRAIT[k_], "step 26 / this step")
    add("trait reading", TRAIT["reading"], "this step (pre-specified rule)")
    add(f"profile-linked sequence families over the {len(nuc)} domains", FAM["n_families"], "step 21 pairs, this step")
    add("profile families holding several structural clusters", FAM["n_multi_cluster_families"], "this step")
    add("clusters whose domains fall into several profile families",
        len(FAM["clusters_split_over_several_families"]), "this step")
    for k_ in ("n_profile_families_on_tree", "profile_families_in_several_trait_clades",
               "trait_clades_with_several_families", "trait_clades_several_clusters_one_family"):
        add(f"trait any: {k_}", TRAIT[k_], "this step")
    add("borderline verdicts", int(va.borderline.sum()), "this step")
    add("within-cluster domain pairs on the tree", len(cong), "this step")
    add("pairs with domain identity - backbone identity >= 0.20", int(cong.flag_domain_much_more_similar.sum()),
        "this step")
    add("clusters with a Mantel test", int(mt.r_backbone.notna().sum()), "this step")
    add("clusters congruent (Mantel backbone q < 0.05)", int((mt.q_backbone < 0.05).sum()), "this step")
    add("cross-phylum cluster gain clades", len(cross), "this step")
    add("cross-phylum gain clades with a whole-gene transfer hint",
        int(cross.whole_gene_transfer_hint.sum()) if len(cross) else 0, "this step")
    # sensitivity facts quoted in the report (from step 26's sensitivity table, analysed clusters)
    sa_ = sens[sens.character.isin(analysed)]
    at_main = sa_[(sa_.collapse == "<0.70") & (sa_.gain_cost == 2)]
    SENS = {"clusters_whose_gains_change_with_the_root": sorted(
                [c for c, g in at_main.groupby("character") if g.gains_min.nunique() > 1], key=int),
            "clusters_one_gain_by_cost": {int(gc): int(((sa_.rooting == "midpoint") & (sa_.collapse == "<0.70")
                                                        & (sa_.gain_cost == gc) & (sa_.gains_min == 1)).sum())
                                          for gc in sorted(sa_.gain_cost.unique())},
            "analysed": len(analysed)}
    stats["sensitivity_facts"] = SENS
    add("analysed clusters whose main-setting gains change with the root",
        len(SENS["clusters_whose_gains_change_with_the_root"]), "step 26 sensitivity table")
    for gc, k_ in SENS["clusters_one_gain_by_cost"].items():
        add(f"analysed clusters with 1 gain at gain:loss {gc}:1 (midpoint, <0.70)", k_, "step 26 sensitivity table")
    add("members of the cluster list not on the tree", n_off_tree, "step 26 / member table")
    add("step 18 domains with status ok", int((nuc.status == "ok").sum()), "step 18")
    add("identical domain pairs in two different clusters", len(CAV["identical_between_clusters"]), "steps 18/19")
    add("identical domain pairs in two different clusters, same gene", sum(d["same_gene"] for d in
                                                                          CAV["identical_between_clusters"]),
        "steps 18/19")
    add("models whose residues differ from their protein", len(CAV["structure_mismatches"]), "step 18")
    add("models with a stray residue that lengthens the domain span",
        sum(d["at_edge"] for d in CAV["stray_residue_models"]), "step 18")
    summ = pd.DataFrame(srows)

    # ------------------------------------------------------------------ tables ------------------------------- #
    def fmt(df: pd.DataFrame) -> pd.DataFrame:
        out = df.copy()
        for col in out.columns:
            if out[col].dtype == bool:
                out[col] = out[col].map({True: "yes", False: "no"})
            elif out[col].dtype.kind == "f":
                out[col] = out[col].map(lambda v: "" if pd.isna(v) else f"{v:.6g}")
            elif out[col].dtype == object:
                out[col] = out[col].map(lambda v: "yes" if v is True else "no" if v is False else
                                        ("" if v is None or (isinstance(v, float) and math.isnan(v)) else
                                         (f"{v:.6g}" if isinstance(v, float) else v)))
        return out
    vcols = list(ver.columns)
    front = ["structural_cluster", "verdict", "verdict_rule", "verdict_reason", "borderline", "stability",
             "partial_cluster_on_tree"]
    ver = ver[front + [c_ for c_ in vcols if c_ not in front]]
    ver["_o"] = ver.structural_cluster.astype(int)
    ver = ver.sort_values("_o").drop(columns="_o")
    write_csv(fmt(ver), OUT["verdicts"])
    write_csv(fmt(gch), OUT["gch"])
    write_csv(fmt(gcp), OUT["gcp"])
    write_csv(fmt(cong), OUT["cong"])
    write_csv(fmt(mt), OUT["mantel"])
    write_csv(fmt(cross.drop(columns=["_bg", "_car"])) if len(cross) else pd.DataFrame(), OUT["cross"])
    write_csv(fmt(trait), OUT["trait"])
    write_csv(fmt(summ), OUT["summary"])
    log.info("tables written")

    # ------------------------------------------------------------------ figures, report ----------------------- #
    fig_out, fig_stats = [], {}
    ctx = {"ver": ver, "va": ver[ver.analysis_set.str.startswith("analysed")].copy(), "gch": gch, "gcp": gcp,
           "cong": cong, "mt": mt, "cross": cross, "trait": trait, "TRAIT": TRAIT, "BG": BG, "null_any": null_any,
           "events": events, "dist": dist, "ST": ST, "dom_leaf": dom_leaf, "dom_cluster": dom_cluster,
           "pr": pr, "lab_of_dom": lab_of_dom, "ins": ins, "ins_by_clade": ins_by_clade, "maxset": maxset,
           "analysed": analysed, "singletons": singletons, "noleaf": noleaf, "args": args, "stats": stats,
           "vcount": vcount, "vlists": vlists, "vpartial": vpartial, "chom": chom, "mem": mem, "lt": lt,
           "clade_of": clade_of, "step20_fresh": step20_fresh, "m20": m20,
           "CAV": CAV, "SENS": SENS, "n_off_tree": n_off_tree, "nuc": nuc,
           "n_settings": n_settings, "n_roots": n_roots, "n_leaves": len(L), "aln_len": ALN,
           "n_cut_no_motility": int(sum(1 for x in dom_leaf.values()
                                        if not re.search(r"FlaH|tandem|Che", lt.at[x, "criteria_combination"]))),
           "ins_agree5": (float((pd.to_numeric(ins.max_abs_delta_all_junctions, errors="coerce").dropna() <= 5).mean())
                          if ins is not None else np.nan)}
    if not args.skip_figures:
        t = time.time()
        validate_palettes()
        fig_out, fig_stats = make_figures(ctx)
        timings["figures_s"] = round(time.time() - t, 1)
        t = time.time()
        rep_stats = write_report(ctx, fig_out)
        stats["report"] = rep_stats
        timings["report_s"] = round(time.time() - t, 1)
    stats["figures"] = fig_stats
    stats["palette_validation"] = PALETTE_VALIDATION

    # ------------------------------------------------------------------ manifest ----------------------------- #
    timings["total_s"] = round(time.time() - t0, 1)
    params = {
        "seed": SEED, "seed_scheme": "numpy SeedSequence(seed, spawn_key=(27, use, cluster)); uses " + json.dumps(USE_CODE),
        "step26_seed_for_trait_null": seed26, "use_insertion_sites": bool(args.use_insertion_sites),
        "step20_cutoff_local": STEP20_CUTOFF.isoformat(), "n_perm_mantel": args.n_perm,
        "exact_mantel_when_n_factorial_le": EXACT_MAX, "mantel": "Spearman, one-sided (positive), BH across clusters",
        "mantel_min_domains": MANTEL_MIN_N, "profile_call": PROFILE_CALL, "background_quantile": BG_QUANTILE,
        "mostly_connected_share": MOSTLY_CONNECTED, "convergent_min_carriers": CONVERGENT_MIN_CARRIERS,
        "tree_q": TREE_Q, "flag_domain_minus_backbone": FLAG_EXCESS, "min_backbone_columns": MIN_BACKBONE_COLS,
        "backbone_identity": "1 - p-distance over alignment columns with a residue in both (gaps, X and masked "
                             "domain residues excluded); mask = domain span (domain_start..domain_end, step 18) of every "
                             "domain whose full protein equals the leaf sequence",
        "cross_taxon_background_pairs_per_phylum_pair": CROSS_BG_PAIRS,
        "cross_taxon_background_pool": "inspected leaves >= 280 aa of the two phyla (domain cut: masked; inspected "
                                       "without cut), carriers of the cluster excluded",
        "trait_permutation": f"{TRAIT_PERM} shuffles of the trait gain-clade labels of the {len(dom_leaf)} on-tree "
                             "domains; "
                             "statistic: profile-link share and mean aa identity of between-cluster pairs in the same "
                             "label",
        "max_gain_setting_choice": "per cluster, the setting with the most gains (gains_min) among the 264; ties: "
                                   "midpoint > minvar > long_branch_01..10 > deep_branch_01..10; collapse <0.70 > none "
                                   "> <0.90; gain cost 2 > 1 > 4 > 8 (closest to the main setting)",
        "main_setting": main26, "verdict_rules": VERDICT_RULES, "verdict_colours": VERDICT_COLOURS,
        "cluster_method_wording": CLUSTER_METHOD_WORDING,
        "report_headline_rule": HEADLINE_RULE,
        "data_caveat_rule": CAV["rule"],
        "host_relation": "deepest NCBI rank (hits_meta.tsv, as step 26) known and equal in both hosts: "
                         + ", ".join(RELATION_ORDER),
        "packages": {"numpy": np.__version__, "pandas": pd.__version__,
                     "matplotlib": __import__("matplotlib").__version__}, "installed_for_this_step": "none"}
    inputs = [p for k, p in P.items() if k not in ("s14", "s14d")] + [P["s14"], P["s14d"]]
    outputs = [OUT[k] for k in ("verdicts", "gch", "gcp", "cong", "mantel", "cross", "trait", "summary")] + fig_out
    if not args.skip_figures:
        outputs.append(OUT["report"])
    notes = [
        "Synthesis of step 26 (tree) and steps 18-21 (domains); verdict rules pre-specified in VERDICT_RULES and "
        "applied by code only.",
        "Insertion sites (step 20) are not used in the verdict unless --use-insertion-sites (reference frame pending "
        "the user's choice); they appear in a supplementary figure when step 20 is newer than the cut-off.",
        # 2026-12-02: the note on the old run (2026-11-30: all 473 domains with a CDS; the 8QX4_A domain UPI003753E7F2
        # placed on WP_011278027.1) was removed: UPI003753E7F2 is not in the new cluster list (USER 2026-12-02)
        f"Steps 18-21 re-run on the cluster list of 2026-12-02 ({len(nuc)} domains, {len(dom_leaf)} on the tree).",
        "The tree was built from full-length sequences: the patristic Mantel test is a sensitivity analysis only.",
        "2026-12-02: VERDICT_RULES definitions and rules_in_order unchanged since 2026-11-30; only the step-21 numbers "
        "of justification.profile_links are now read from step 21's record (stats.profile_links_justification).",
        f"The clusters are named in legends and report by CLUSTER_METHOD_WORDING ('{CLUSTER_METHOD_WORDING}'): the new "
        "list does not name its clustering method (the user has been asked)."]
    if not n_off_tree:
        notes.append(f"All {len(mem)} members of the cluster list are tree leaves: step 28's list is not read.")
    write_step_manifest(STEP, params=params, inputs=inputs, outputs=outputs,
                        stats={**stats, "checks": checks, "timings": timings}, notes=notes)
    log.info("done in %s s", timings["total_s"])


# ----------------------------------------------------------------------------------------------------------------- #
# Palettes
# ----------------------------------------------------------------------------------------------------------------- #
VALIDATOR = Path("C:/Users/shirandr/AppData/Local/Temp/claude/bundled-skills/2.1.330/44a30a79b63232ff20b308b286b6a3be/"
                 "dataviz/scripts/validate_palette.js")
C_LINK, C_NOLINK = "#2a78d6", "#eb6834"          # profile-linked / not linked (categorical slots 1-2)
C_NULL, C_GRID, C_RULE, C_BAND = "#c3c2b7", "#e1e0d9", "#c3c2b7", "#e8e7e1"
C_OTHER = "#52514e"                              # carriers / gains of the clusters without a 14d colour (14d's
                                                 # neutral branch ink; vs each 14d cluster colour >= 15 normal,
                                                 # >= 8 CVD, checked in validate_palettes)
REL_RAMP = ["#0d366b", "#184f95", "#2a78d6", "#5598e7", "#86b6ef", "#eb6834", "#c3c2b7"]   # host relation
TRAIT_ARC_MULTI, TRAIT_ARC_SINGLE = "#0b0b0b", "#898781"


def validate_palettes():
    """Run the dataviz validator on every new categorical / ordinal set and record the verdict lines."""
    import subprocess
    sets = {"verdict colours (categorical, all pairs)": (list(VERDICT_COLOURS.values()), ["--pairs", "all"]),
            "profile link yes/no (categorical, all pairs)": ([C_LINK, C_NOLINK], ["--pairs", "all"]),
            "host relation, 5 ordinal blue steps": (REL_RAMP[:5], ["--ordinal"]),
            "host relation 'different kingdoms' vs blues (categorical, all pairs)": ([REL_RAMP[2], REL_RAMP[5]],
                                                                                    ["--pairs", "all"])}
    # 2026-12-02: the tree figure's whole set at once (step 14d's cluster colours of the new list + the grey of the
    # other clusters, = the tree's neutral branch ink); the grey is expected to be flagged only as 'reads gray'
    cc = cluster_colours()
    sets[f"tree: {len(cc)} cluster colours (step 14d) + other-cluster grey (categorical, all pairs)"] = (
        list(cc.values()) + [C_OTHER], ["--pairs", "all"])
    for name, (cols, extra) in sets.items():
        if not VALIDATOR.exists():
            PALETTE_VALIDATION[name] = "validator not found: " + str(VALIDATOR)
            continue
        res = subprocess.run(["node", str(VALIDATOR), ",".join(cols), "--mode", "light", *extra],
                             capture_output=True, text=True, encoding="utf-8")
        lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
        PALETTE_VALIDATION[name] = {"colours": cols, "args": extra,
                                    "result": [ln for ln in lines if ln.startswith("[") or ln.startswith("→")]}
        log.info("palette %s: %s", name, " | ".join(PALETTE_VALIDATION[name]["result"]).encode("ascii", "replace")
                 .decode())
        # 2026-12-02: a stop, not only a record: categories must be told apart (normal and colour-blind vision)
        res_txt = " ".join(PALETTE_VALIDATION[name]["result"])
        if name.startswith(("verdict colours", "tree:")):
            for need in ("[PASS] CVD separation", "[PASS] Normal-vision floor"):
                if need not in res_txt:
                    raise SystemExit(f"palette check failed ({name}): {need!r} not in {res_txt}")
            PALETTE_VALIDATION[name]["separation_checks_passed"] = True


# ----------------------------------------------------------------------------------------------------------------- #
# FIGURES
# ----------------------------------------------------------------------------------------------------------------- #
PT_FIG, PT_TICK, PT_SMALL = 7.5, 7.0, 6.5
ROW_PT, MARGIN, GAP_PT = 8.6, 8.0, 12.0
TRI_MM, TRI_HALO_PT = 1.35, 0.6           # gain triangles on the tree (small: USER rejected markers that hide data)
CARRIER_R, TRAIT_R = (85.0, 86.6), (87.4, 88.6)
TRAIT_MIN_LEAVES = 8                      # trait-gain arcs drawn at least this many leaves wide (0.5 mm), centred
GAIN_GROUP_MM, GAIN_LABEL_PT = 6.0, 6.0
DAGGER, BORDER_MARK = "†", "‡"


def _fk():
    from lib import figure_kit as fk
    return fk


def ax_pt(fig, W, H, x, y, w, h):
    return fig.add_axes((x / W, 1 - (y + h) / H, w / W, h / H))


def overlay(fig, W, H):
    ov = fig.add_axes((0, 0, 1, 1), zorder=10)
    ov.set_xlim(0, W)
    ov.set_ylim(H, 0)
    ov.set_axis_off()
    ov.patch.set_alpha(0)
    return ov


def style_rows(fk, ax, n, xlabel, grid=True):
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_yticks([])
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(fk.INK2)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.tick_params(axis="x", length=2.5, width=0.5, color=fk.INK2, labelsize=PT_TICK, labelcolor=fk.INK, pad=2)
    ax.set_xlabel(xlabel, fontsize=PT_FIG, color=fk.INK, labelpad=3)
    if grid:
        ax.grid(axis="x", color=C_GRID, linewidth=0.4)
    ax.set_axisbelow(True)
    ax.patch.set_alpha(0)


def style_xy(fk, ax, xlabel, ylabel):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("bottom", "left"):
        ax.spines[sp].set_color(fk.INK2)
        ax.spines[sp].set_linewidth(0.5)
    ax.tick_params(length=2.5, width=0.5, color=fk.INK2, labelsize=PT_TICK, labelcolor=fk.INK, pad=2)
    ax.set_xlabel(xlabel, fontsize=PT_FIG, color=fk.INK, labelpad=3)
    ax.set_ylabel(ylabel, fontsize=PT_FIG, color=fk.INK, labelpad=3)
    ax.grid(color=C_GRID, linewidth=0.4)
    ax.set_axisbelow(True)
    ax.patch.set_alpha(0)


def panel_title(fk, ov, ax, W, H, letter, text, dy=10.0):
    x = ax.get_position().x0 * W
    y = (1 - ax.get_position().y1) * H - dy
    ov.text(x, y, letter, fontsize=8, fontweight="bold", color=fk.INK, ha="left", va="baseline")
    ov.text(x + 8, y, text, fontsize=PT_FIG, color=fk.INK, ha="left", va="baseline")


def key_row(fk, font, ov, x, y, entries) -> float:
    """entries: (kind, colour, label); kind dot | diamond | triangle | bar | band | line | dash | square."""
    for kind, col, label in entries:
        yc = y - 2.6
        if kind in ("dot", "diamond", "triangle"):
            mk = {"dot": "o", "diamond": "D", "triangle": "^"}[kind]
            ov.scatter([x + 4.5], [yc], s=(3.8 if kind == "dot" else 3.4) ** 2, marker=mk, color=col,
                       edgecolors="#ffffff", linewidths=0.35, zorder=3)
        elif kind == "bar":
            ov.plot([x, x + 9], [yc] * 2, color=col, linewidth=2.4, solid_capstyle="butt")
        elif kind == "band":
            ov.add_patch(fk.Rectangle((x, yc - 3.2), 9, 6.4, facecolor=col, edgecolor="none"))
        elif kind == "square":
            ov.add_patch(fk.Rectangle((x + 1, yc - 3.5), 7, 7, facecolor=col, edgecolor=fk.INK2, linewidth=0.25))
        elif kind == "line":
            ov.plot([x, x + 9], [yc] * 2, color=col, linewidth=0.8, solid_capstyle="butt")
        elif kind == "dash":
            ov.plot([x, x + 9], [yc] * 2, color=col, linewidth=0.8, linestyle=(0, (2, 1.5)), solid_capstyle="butt")
        elif kind == "tick":
            ov.plot([x + 4.5, x + 4.5], [y - 5.4, y + 0.2], color=col, linewidth=0.9, solid_capstyle="butt")
        ov.text(x + 12, y, label, fontsize=PT_TICK, color=fk.INK, ha="left", va="baseline")
        x += 12 + font.width(label, PT_TICK) + 10
    return x


class FigWriter:
    def __init__(self, fk, outputs: list, fstats: dict, out_dir: Path = FIG_DIR):
        self.fk, self.outputs, self.fstats, self.out_dir = fk, outputs, fstats, out_dir

    def save(self, fig, W, H, name, title, expected, legend):
        base = FIG_PREFIX + name
        out = {"svg": self.out_dir / f"{base}.svg", "png": self.out_dir / f"{base}.png"}
        px = self.fk.save_outputs(fig, out, W, H, title, STEP)
        ver = self.fk.verify_outputs(out, W, H, px, expected)
        if "foldseek" not in CLUSTER_METHOD_WORDING.lower():     # 2026-12-02: wording only from the constant
            assert "foldseek" not in legend.lower(), f"{base}: legend names Foldseek"
        leg = self.out_dir / f"{base}_legend.txt"
        leg.write_text(legend, encoding="utf-8")
        self.outputs.extend([out["svg"], out["png"], leg])
        self.fstats[base] = {"page_mm": [round(W / self.fk.MM, 1), round(H / self.fk.MM, 1)], "png_px": list(px),
                             "svg_text_elements": ver["svg_text_elements"], "png": str(rel(out["png"]))}
        log.info("figure %s: %.0f x %.0f mm", base, W / self.fk.MM, H / self.fk.MM)
        return out


def cluster_colours() -> dict:
    m = json.loads(P["m14d"].read_text(encoding="utf-8"))
    return {str(k): v for k, v in m["stats"]["structural_clusters"]["colour_assignment"]["colours"].items()}


def size_label(r) -> str:
    cov = int(r.n_carriers_covered)
    return f"{int(r.n_on_tree)}" + (f"+{cov}" if cov else "") + f" / {int(r.n_in_cluster_file)}"


def make_figures(ctx) -> tuple[list, dict]:
    fk = _fk()
    font = fk.Font(log)
    fk.setup_matplotlib(font, STEP)
    outputs, fstats = [], {"palette_validation": PALETTE_VALIDATION}
    fw = FigWriter(fk, outputs, fstats)
    fig_tree(fk, font, ctx, fw)
    fig_verdicts(fk, font, ctx, fw)
    fig_gain_clades(fk, font, ctx, fw)
    # 2026-12-10 cleanup: fig_congruence(fk, font, ctx, fw) no longer called (superseded by step 33's figure;
    # see FIGURES_REMOVED); the function is kept
    fig_trait(fk, font, ctx, fw)
    if ctx["step20_fresh"]:
        fig_insertion(fk, font, ctx, fw)
    else:
        fstats["insertion_sites_supp"] = "not drawn: step 20 older than the cut-off"
    return outputs, fstats


# ---------------------------------------------------------------- Figure 1: the origin tree ---------------------- #
def fig_tree(fk, font, ctx, fw):
    n_settings, n_roots, n_leaves = ctx["n_settings"], ctx["n_roots"], ctx["n_leaves"]
    from matplotlib.markers import MarkerStyle
    from matplotlib.transforms import Affine2D
    s14d = load_module("step14d_for_27", P["s14d"], ["14d_annotated_tree_circular", "14_supp_archaellin_tree_circular"])
    s14 = s14d.s14
    fk.setup_matplotlib(font, STEP)                        # step 14's import of pyCirclize changes savefig settings
    colours = cluster_colours()
    colour_of = {int(c): h for c, h in colours.items()}
    ST, events, va, dist = ctx["ST"], ctx["events"], ctx["va"], ctx["dist"]
    S, cidx, li = ST["S"], ST["cidx"], ST["li"]
    circos, tv, order, sector = s14.init_tree(P["tree_mid"])
    lc = {x: int(c) for x, c in ST["cut_cluster"].items()}
    out_all = s14d.strict_categories(tv.tree, lc, order)
    rule = s14d.branch_rule(tv.tree, lc, out_all, set(colour_of))
    s14d.colour_lines(tv, rule, colour_of)
    clusters = [c for c in ST["chars"] if c != "any"]
    # carrier ring
    rows, n_car = {}, Counter()
    for x in order:
        i = li[x]
        pres = [c for c in clusters if S[i, cidx[c]] == 1]
        if pres:
            col = colour_of.get(int(pres[0]), C_OTHER)
            rows[x] = (col, pres[0])
            n_car[col] += 1
        elif S[i, cidx["any"]] == 1:
            rows[x] = (C_OTHER, "unresolved")
            n_car[C_OTHER] += 1
        else:
            rows[x] = ("none", "")
    track = sector.add_track(CARRIER_R)
    track.rect(0, len(order), fc="none", ec="#cccccc", lw=0.25, zorder=0.99)
    car_runs = [r for r in s14.runs(order, rows) if r["colour"] != "none"]
    for r in car_runs:
        track.rect(r["start"], r["end"], fc=r["colour"].lower(), ec="none", lw=0)
    assert sum(n_car.values()) == int((S[:, cidx["any"]] == 1).sum())
    # trait gain clades
    pos = {x: i for i, x in enumerate(order)}
    ttrack = sector.add_track(TRAIT_R)
    trait = ctx["trait"].set_index("event_id")
    n_arcs = Counter()
    for e in events[("any", "main")]:
        ps = sorted(pos[x] for x in e["below"])
        multi = int(trait.at[e["event_id"], "n_clusters"]) >= 2
        runs_, start = [], ps[0]
        for a, b in zip(ps, ps[1:] + [None]):
            if b is None or b != a + 1:
                runs_.append((start, a + 1))
                start = b
        for s0, s1 in runs_:
            if s1 - s0 < TRAIT_MIN_LEAVES:
                mid_ = (s0 + s1) / 2
                s0, s1 = max(0, mid_ - TRAIT_MIN_LEAVES / 2), min(len(order), mid_ + TRAIT_MIN_LEAVES / 2)
            ttrack.rect(s0, s1, fc=(TRAIT_ARC_MULTI if multi else TRAIT_ARC_SINGLE).lower(), ec="none", lw=0)
            n_arcs["multi" if multi else "single"] += 1
    # page
    cfg = load_config()
    W = float(cfg["figures"]["supp_width_mm"]) * fk.MM
    M = s14.MARGIN_MM * fk.MM
    D = W - 2 * M
    unit = (D / 2) / s14.R_OUTER
    sl = fk.scalebar_layout(font, (s14.TREE_R[1] - s14.TREE_R[0]) / tv.max_tree_depth * unit, W)
    gains_of = {c: len(events[(c, "main")]) for c in ctx["analysed"]}
    ranked = sorted(colour_of, key=lambda c: (-int(dist.at[str(c), "n_carriers"]), c))
    entries = [{"label": f"Cluster {c} ({gains_of.get(str(c), 1)} {'gain' if gains_of.get(str(c), 1) == 1 else 'gains'})",
                "colour": colour_of[c].lower(), "n": n_car[colour_of[c]], "swatch": "square"} for c in ranked]
    n_other_cl = len([c for c in clusters if int(dist.at[c, "n_carriers"]) >= 1 and int(c) not in colour_of])
    entries.append({"label": f"other clusters ({n_other_cl})", "colour": C_OTHER.lower(), "n": n_car[C_OTHER],
                    "swatch": "square"})
    for ncol in (3, 2):
        kl = fk.key_layout(font, "Carrier ring and branch colour: structural cluster", entries,
                           int(sum(n_car.values())), ncol=ncol, count_header="carriers")
        if kl["w"] <= W - 2 * M:
            break
    mk_lines = ["Small triangle on a branch: a gain of the cluster's domain",
                "(clusters with ≥ 2 carriers; main reconstruction 2:1, midpoint, < 0.70 collapsed)",
                "Outer ring: clades of the trait 'any inserted domain' (one per trait gain)",
                "Black: the clade holds ≥ 2 structural clusters; grey: one cluster"]
    mk_w = max(font.width(t, PT_TICK) for t in mk_lines) + 14
    MK_GAP = 12.0
    band_h = kl["h"] + MK_GAP + max(len(mk_lines) * 10 + 2, sl["h"])
    y_band = M + D + 5 * fk.MM
    H = y_band + band_h + M
    g = {"W": W, "H": H, "M": M, "D": D, "unit_pt": unit}
    p = s14.place_circle(circos, g)
    ax, to_page, cx, cy = p["ax"], p["to_page"], p["cx"], p["cy"]
    if kl["w"] > W - 2 * M or mk_w + sl["w"] + 16 > W - 2 * M:
        raise SystemExit("tree key band too wide")
    fk.draw_key(ax, kl, M, y_band)
    # marker key (below the cluster key), scale bar on its right
    xk = M
    yk = y_band + kl["h"] + MK_GAP + font.cap()
    tri_s = (TRI_MM * fk.MM) ** 2
    ax.scatter([xk + 4], [yk + 0 - 2.5], s=tri_s * 1.6, marker="^", color=C_OTHER, edgecolors="#ffffff",
               linewidths=0.3, zorder=6)
    ax.text(xk + 12, yk, mk_lines[0], fontsize=PT_TICK, color=fk.INK, va="baseline")
    ax.text(xk + 12, yk + 9, mk_lines[1], fontsize=PT_SMALL, color=fk.INK2, va="baseline")
    ax.add_patch(fk.Rectangle((xk, yk + 21 - 5), 8, 3.5, facecolor=TRAIT_ARC_MULTI, edgecolor="none"))
    ax.add_patch(fk.Rectangle((xk, yk + 31 - 5), 8, 3.5, facecolor=TRAIT_ARC_SINGLE, edgecolor="none"))
    ax.text(xk + 12, yk + 21, mk_lines[2], fontsize=PT_TICK, color=fk.INK, va="baseline")
    ax.text(xk + 12, yk + 31, mk_lines[3], fontsize=PT_SMALL, color=fk.INK2, va="baseline")
    fk.draw_scalebar(ax, W - M - sl["w"], y_band + kl["h"] + MK_GAP, sl)
    # gain triangles at the gained branch (midpoint of the branch above the gain node)
    leaves_of = {}
    for cl in tv.tree.find_clades(order="postorder"):
        leaves_of[id(cl)] = [cl.name] if cl.is_terminal() else [n for k in cl.clades for n in leaves_of[id(k)]]
    id2clade = {tp.node_id(v): cl for cl in tv.tree.find_clades() for v in [leaves_of[id(cl)]]}
    parent = {id(k): cl for cl in tv.tree.find_clades() for k in cl.clades}
    ev26 = read_csv_table(P["events"]).set_index("event_id")
    tri_pts, used_mrca = [], 0
    for c in ctx["analysed"]:
        for e in events[(c, "main")]:
            cl = id2clade.get(e["node_id"])
            if cl is None:
                cl = id2clade[ev26.at[e["event_id"], "uncollapsed_mrca_node_id"]]
                used_mrca += 1
            x, r = tv.name2xr[str(cl.name)]
            pr_ = parent.get(id(cl))
            r_par = tv.name2xr[str(pr_.name)][1] if pr_ is not None else s14.TREE_R[0]
            xp, yp = to_page(tv.track.x_to_rad(x), (r + r_par) / 2)
            tri_pts.append((xp, yp, c, colour_of.get(int(c), C_OTHER)))
    for halo in (True, False):
        for xp, yp, c, col in tri_pts:
            ang = math.degrees(math.atan2(-(yp - cy), xp - cx)) - 90.0
            mstyle = MarkerStyle("^", transform=Affine2D().rotate_deg(ang))
            ax.scatter([xp], [yp], s=((TRI_MM * fk.MM + (2 * TRI_HALO_PT if halo else 0)) ** 2), marker=mstyle,
                       color="#ffffff" if halo else col, edgecolors="none", linewidths=0, zorder=6 if halo else 7)
    # labels: cluster number next to its gain triangles (groups closer than GAIN_GROUP_MM)
    segs = []
    for v, fc_, alpha in s14.drawn_patches(p["pax"]):
        if alpha == 0 and v[:, 1].max() <= s14.TREE_R[1] + 1e-9:
            q = np.array([to_page(th, rr) for th, rr in v])
            segs.append(np.column_stack([q[:-1], q[1:]]))
    occ_soft = fk.occupancy(np.vstack(segs), np.zeros((0, 3)), W, H)
    r_tri = TRI_MM * fk.MM / 2 + TRI_HALO_PT
    occ_hard = fk.occupancy(np.zeros((0, 4)), np.array([(x_, y_, r_tri + 0.4) for x_, y_, _, _ in tri_pts]), W, H)
    yy, xx = np.mgrid[0:occ_hard.shape[0], 0:occ_hard.shape[1]]
    occ_hard |= np.hypot(xx + 0.5 - cx, yy + 0.5 - cy) >= (CARRIER_R[0] - 0.6) * unit
    items = []
    for c in ctx["analysed"]:
        pts = np.array([(x_, y_) for x_, y_, cc, _ in tri_pts if cc == c])
        for grp in fk.group_points(pts, GAIN_GROUP_MM * fk.MM):
            items.append({"text": c, "pts": [tuple(pts[k]) for k in grp], "r": r_tri, "box": True,
                          "leader_after": 3.0, "cluster": c})
    labels = fk.place_labels(items, occ_hard, occ_soft, font, W, H, M, (cx, cy), GAIN_LABEL_PT)
    fk.draw_labels(ax, labels, GAIN_LABEL_PT, weight=lambda lb: "bold", z=9.0)
    n_tri = len(tri_pts)
    assert n_tri == sum(len(events[(c, "main")]) for c in ctx["analysed"])
    # legend
    vcount = ctx["vcount"]
    T_ = ctx["TRAIT"]
    legend = (
        "Where the cut insertion domains arose on the archaellin tree (step 27). The circular tree is the midpoint-"
        f"rooted FastTree tree of all {n_leaves:,} archaellins, drawn exactly as in Fig_archaellin_tree_circular_annotated "
        f"(same leaf order, scale and branch-colour rule; steps 14/14d). Branch colours: the {len(colours)} largest "
        f"{CLUSTER_METHOD_WORDING} (colours of step 14d); a branch is coloured only when every "
        "leaf below it carries the same cluster. Inner ring: carrier leaves (a coloured block = the leaf carries that "
        "cluster's domain, cut by the lab or covered by a near-identical cut protein; grey = another cluster; nothing = "
        f"no domain or not inspected): {int(sum(n_car.values())):,} carriers. Small triangles: the "
        f"{n_tri} gains of the {len(ctx['analysed'])} clusters with at least two carriers in the main parsimony "
        "reconstruction of step 26 (gain:loss cost 2:1, midpoint root, branches with SH-like support < 0.70 "
        "collapsed; fewest gains among the equally parsimonious reconstructions), placed half-way along the gained "
        f"branch and pointing outwards; {used_mrca} gains that exist only in the resolution of a collapsed polytomy "
        "are drawn at the last common ancestor of their leaves on the uncollapsed tree. Numbers: the cluster of the "
        "nearest triangles. Single-carrier clusters (one gain by definition) are not marked. Outer ring: the "
        f"{T_['gains_main']} gains of the trait 'the archaellin carries any inserted domain' (same reconstruction), "
        f"each drawn over the leaves of its clade (at least {TRAIT_MIN_LEAVES} leaves wide so that one-leaf clades stay "
        "visible); "
        f"black = the clade holds two or more structural clusters ({T_['n_gain_clades_several_clusters']} clades), "
        "grey = one cluster. Scale bar: substitutions per site. Verdicts per cluster: "
        f"Fig_cut_domain_origin_verdicts; {vcount[V_FOUNDER] + vcount[V_DIVERGED]} clusters arose once, "
        f"{vcount[V_SPREAD]} arose once and spread, {vcount[V_CONVERGENT]} arose independently, "
        f"{vcount[V_UNDECIDED]} undecided. Tables: results/tables/cut_domain_gain_events.csv, "
        "cut_domain_origin_trait_clades.csv, cut_domain_origin_verdicts.csv.\n")
    exp = fk.key_texts(kl) + mk_lines + [sl["label"]] + [lb["text"] for lb in labels]
    fw.save(p["fig"], W, H, "tree", "Origins of the cut domains on the archaellin tree", exp, legend)
    fw.fstats["tree_details"] = {"gain_triangles": n_tri, "drawn_at_uncollapsed_mrca": used_mrca,
                                 "trait_arcs": dict(n_arcs), "carrier_runs": len(car_runs),
                                 "labels": len(labels), "label_crossings": sum(lb.get("crossings", 0) for lb in labels),
                                 "carriers_per_colour": {k: int(v) for k, v in n_car.items()},
                                 "coloured_clusters": list(colours), "triangle_mm": TRI_MM}


# ---------------------------------------------------------------- Figure 2: verdict summary --------------------- #
def fig_verdicts(fk, font, ctx, fw):
    n_settings, n_roots, n_leaves = ctx["n_settings"], ctx["n_roots"], ctx["n_leaves"]
    va = ctx["va"].copy()
    va["_n"] = va.n_carriers.astype(int)
    va["_c"] = va.structural_cluster.astype(int)
    va = va.sort_values(["_n", "_c"], ascending=[False, True]).reset_index(drop=True)
    n = len(va)
    W = 196 * fk.MM
    LAB_W = 70.0
    widths = [62, 50, 62, 52, 52]
    GAPV = 14.0
    top, bottom = 64.0, 34.0
    H = top + n * ROW_PT + bottom
    fig = fk.plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    x0 = MARGIN + LAB_W + 6
    axes = []
    x = x0
    for w in widths:
        axes.append(ax_pt(fig, W, H, x, top, w, n * ROW_PT))
        x += w + GAPV
    vx = x
    ov = overlay(fig, W, H)
    lab = ax_pt(fig, W, H, MARGIN, top, LAB_W, n * ROW_PT)
    lab.set_xlim(0, LAB_W)
    lab.set_ylim(n - 0.5, -0.5)
    lab.set_axis_off()
    kw = {"fontsize": PT_TICK, "color": fk.INK, "va": "center"}
    lab.text(0, -1.1, "Cluster", ha="left", **{**kw, "color": fk.INK2})
    lab.text(LAB_W - 1, -1.1, "on tree / in file", ha="right", **{**kw, "color": fk.INK2})
    labels_txt = []
    for i, r in va.iterrows():
        t = r.structural_cluster + (DAGGER if r.partial_cluster_on_tree else "")
        lab.text(0, i, t, ha="left", **kw)
        lab.text(LAB_W - 1, i, size_label(r), ha="right", **kw)
        labels_txt.append(t)
    yy = np.arange(n)
    # a: gains
    ax = axes[0]
    for i, r in va.iterrows():
        ax.plot([r.gains_min_all_settings, r.gains_max_all_settings], [i, i], color=C_NULL, linewidth=2.0,
                solid_capstyle="butt", zorder=1)
        if r.gains_main_max_tied != r.gains_main:
            ax.plot([r.gains_main_max_tied] * 2, [i - 0.3, i + 0.3], color=fk.INK2, linewidth=0.8, zorder=2)
    ax.scatter(va.gains_main, yy, s=3.6 ** 2, color=C_LINK, edgecolors="#ffffff", linewidths=0.3, zorder=3)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.8, 32)
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8, 16, 32]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v))}"))
    ax.xaxis.set_minor_locator(NullLocator())
    style_rows(fk, ax, n, "Gains (log scale)")
    # b: SES
    ax = axes[1]
    ax.axvline(0, color=fk.INK2, linewidth=0.5)
    ax.scatter(va.mpd_ses_inspected, yy, s=3.6 ** 2, color=fk.INK, edgecolors="#ffffff", linewidths=0.3, zorder=3)
    lo = min(va.mpd_ses_inspected.min(), -2) * 1.05
    ax.set_xlim(lo, 1.5)
    style_rows(fk, ax, n, "SES (MPD)")
    # c: identity
    BG = ctx["BG"]
    ax = axes[2]
    ax.axvspan(BG["median"], BG["p95"], color=C_BAND, zorder=0)
    ax.axvline(BG["p95"], color=C_NULL, linewidth=0.7, linestyle=(0, (2, 1.5)), zorder=0.5)
    ax.scatter(va.within_mean_aa_identity, yy, s=3.6 ** 2, color=fk.INK, edgecolors="#ffffff", linewidths=0.3,
               zorder=3)
    ax.set_xlim(-0.03, 1.03)                       # 2026-12-02: points at 0% / 100% no longer clipped
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "50%", "100%"])
    style_rows(fk, ax, n, "Mean aa identity")
    # d: profile connectivity
    ax = axes[3]
    ax.axvline(MOSTLY_CONNECTED, color=C_NULL, linewidth=0.7, linestyle=(0, (2, 1.5)), zorder=0.5)
    ax.scatter(va.within_frac_profile_linked, yy - 0.15, s=3.4 ** 2, color=C_LINK, edgecolors="#ffffff",
               linewidths=0.3, zorder=3)
    ax.scatter(va.largest_profile_component_share, yy + 0.15, s=3.0 ** 2, marker="D", color=C_NOLINK,
               edgecolors="#ffffff", linewidths=0.3, zorder=3)
    ax.set_xlim(-0.03, 1.03)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "50%", "100%"])
    style_rows(fk, ax, n, "Share")
    # e: Mantel
    ax = axes[4]
    ax.axvline(0, color=fk.INK2, linewidth=0.5)
    for i, r in va.iterrows():
        if pd.isna(r.mantel_r_backbone):
            ax.text(-0.08, i, "n < 4" if int(r.mantel_n) < MANTEL_MIN_N else "–", fontsize=PT_SMALL,
                    color=fk.INK2, ha="right", va="center")
            continue
        sig = r.mantel_q_backbone < 0.05
        ax.scatter([r.mantel_r_backbone], [i], s=3.6 ** 2, color=fk.INK if sig else C_NULL, edgecolors="#ffffff",
                   linewidths=0.3, zorder=3)
    ax.set_xlim(-1.06, 1.06)                       # 2026-12-02: r = +-1 no longer clipped
    ax.set_xticks([-1, 0, 1])
    style_rows(fk, ax, n, "Mantel r")
    # f: verdict
    vax = ax_pt(fig, W, H, vx, top, W - MARGIN - vx, n * ROW_PT)
    vax.set_xlim(0, W - MARGIN - vx)
    vax.set_ylim(n - 0.5, -0.5)
    vax.set_axis_off()
    vtexts = []
    for i, r in va.iterrows():
        vax.add_patch(fk.Rectangle((0, i - 0.36), 6.5, 0.72, facecolor=VERDICT_COLOURS[r.verdict], edgecolor="none"))
        t = VERDICT_SHORT[r.verdict] + (" " + DAGGER if r.partial_cluster_on_tree else "") + \
            (" " + BORDER_MARK if r.borderline else "")
        vax.text(9.5, i, t, fontsize=PT_TICK, color=fk.INK, va="center", ha="left")
        vtexts.append(t)
    for ax_ in axes + [lab, vax]:
        ax_.axhline(-0.5, color=C_RULE, linewidth=0.5)
    titles = ["Gains", "Clustering", "Identity", "Profile links", "With gene", "Verdict"]
    for k, (ax_, t) in enumerate(zip(axes + [vax], titles)):
        panel_title(fk, ov, ax_, W, H, "abcdef"[k], t)
    key1 = [("dot", C_LINK, "main setting"), ("bar", C_NULL, f"range over {n_settings} settings"),
            ("tick", fk.INK2, "most gains among tied reconstructions")]
    key2 = [("band", C_BAND, "background median–P95"), ("dot", C_LINK, "share of pairs linked"),
            ("diamond", C_NOLINK, "share in largest linked group"), ("dot", fk.INK, "Mantel q < 0.05"),
            ("dot", C_NULL, "q ≥ 0.05")]
    key_row(fk, font, ov, MARGIN, 13, key1)
    key_row(fk, font, ov, MARGIN, 25, key2)
    vk = [("square", VERDICT_COLOURS[v], VERDICT_SHORT[v]) for v in VERDICTS]
    key_row(fk, font, ov, MARGIN, 37, vk)
    BGt = f"{100 * BG['p95']:.1f}%"
    any_partial = bool(va.partial_cluster_on_tree.any())
    legend = (
        f"Verdict per structural cluster (step 27; {CLUSTER_METHOD_WORDING}). One row per cluster with at least two "
        f"carrier leaves ({n}), largest first. Left: cluster number and members on the tree (+ near-identical covered "
        "leaves used as carriers) / members in the cluster list"
        + (f"; {DAGGER} = at least 25% of the members are not on the tree (the tree evidence covers part of the "
           "cluster). " if any_partial else " (every member of the list is a leaf of the tree). "
           if ctx["n_off_tree"] == 0 else ". ")
        + "(a) Number of gains of the domain on the tree (Sankoff parsimony, "
        "step 26): blue dot = main setting (gain:loss 2:1, midpoint root, SH-like support < 0.70 collapsed), grey "
        f"bar = range over the {n_settings} settings ({n_roots} roots x 3 support collapses x 4 cost ratios), tick = most gains among "
        "the equally parsimonious reconstructions of the main setting. (b) Phylogenetic clustering of the carriers: "
        "standardised effect size of the mean pairwise tree distance against random sets of inspected long leaves "
        "(negative = closer together than random). (c) Mean amino-acid identity between the cluster's domains (step "
        f"19, all members); grey band = between-cluster background from its median ({100 * BG['median']:.1f}%) to "
        f"its 95th percentile ({BGt}, dashed). (d) PSI-BLAST profile links (step 21): blue = share of domain pairs "
        "linked; orange diamond = share of the domains in the largest linked group (dashed line: 80%, 'mostly "
        "connected'). (e) Mantel correlation (Spearman) between domain distance and the distance of the archaellin "
        "backbone with the domain masked; black = BH q < 0.05 (the domain changed along with its gene), grey = not "
        "significant; n < 4 = too few domains on the tree. (f) Verdict from the pre-specified rules (manifest "
        f"params.verdict_rules); colour and text. {BORDER_MARK} = borderline: decided by the identity criterion "
        "alone, within 2 percentage points of the background 95th percentile. Single origin: one gain and "
        "homologous domains (profile-connected, mostly connected, or mean identity above the background 95th "
        "percentile); single origin, diverged: one gain, weak homology; one origin, spread: two or more gains but "
        "the gain clades are homologous; independent origins: two or more gains, no profile link and background "
        "identity across gain clades, at least three carriers and fewer gains than random; undecided: the rest, "
        "including clusters analysed only through a near-identical covered leaf. Table: "
        "results/tables/cut_domain_origin_verdicts.csv.\n")
    exp = ["Gains", "Verdict", "Cluster", "on tree / in file"] + labels_txt + vtexts + [k[2] for k in key1 + key2 + vk]
    fw.save(fig, W, H, "verdicts", "Verdict per structural cluster", exp, legend)


# ---------------------------------------------------------------- Figure 3: homology across gain clades -------- #
def fig_gain_clades(fk, font, ctx, fw):
    n_settings, n_roots, n_leaves = ctx["n_settings"], ctx["n_roots"], ctx["n_leaves"]
    gch, pr, clade_of, BG = ctx["gch"], ctx["pr"], ctx["clade_of"], ctx["BG"]
    blocks = []
    for recon in ("main", "max_gains_setting"):
        sub = gch[gch.reconstruction == recon].copy()
        if recon == "max_gains_setting":
            main_multi = set(gch[gch.reconstruction == "main"].structural_cluster)
            sub = sub[~sub.structural_cluster.isin(main_multi)]
        sub["_g"] = sub.gains.astype(int)
        sub["_c"] = sub.structural_cluster.astype(int)
        blocks.append((recon, sub.sort_values(["_g", "_c"], ascending=[False, True])))
    pairs_by = {}
    idx = {(a, b): k for k, (a, b) in enumerate(zip(pr.domain_id_1, pr.domain_id_2))}
    for (c, recon), dmap in clade_of.items():
        doms = sorted(dmap)
        same, diff = [], []
        for a, b in itertools.combinations(doms, 2):
            k = idx.get((a, b), idx.get((b, a)))
            (same if dmap[a] == dmap[b] else diff).append(k)
        pairs_by[(c, recon)] = (same, diff)
    W = 180 * fk.MM
    LAB_W, TXT_W = 96.0, 132.0
    n_rows = [2 * len(b) for _, b in blocks]
    head, gap_b, bottom = 46.0, 44.0, 30.0
    H = head + n_rows[0] * ROW_PT + gap_b + n_rows[1] * ROW_PT + bottom
    fig = fk.plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    ov = overlay(fig, W, H)
    pw = W - 2 * MARGIN - LAB_W - TXT_W - 12
    rng = np.random.default_rng(SEED)
    exp = []
    y_top = head
    idv, lkv = pr.aa_identity.to_numpy(), pr.link.to_numpy()
    for bi, (recon, sub) in enumerate(blocks):
        n = 2 * len(sub)
        ax = ax_pt(fig, W, H, MARGIN + LAB_W + 6, y_top, pw, n * ROW_PT)
        lab = ax_pt(fig, W, H, MARGIN, y_top, LAB_W, n * ROW_PT)
        txt = ax_pt(fig, W, H, W - MARGIN - TXT_W, y_top, TXT_W, n * ROW_PT)
        for a_ in (lab, txt):
            a_.set_xlim(0, 1)
            a_.set_ylim(n - 0.5, -0.5)
            a_.set_axis_off()
        ax.axvspan(BG["median"], BG["p95"], color=C_BAND, zorder=0)
        ax.axvline(BG["p95"], color=C_NULL, linewidth=0.7, linestyle=(0, (2, 1.5)), zorder=0.5)
        for k, r in enumerate(sub.itertuples()):
            same, diff = pairs_by[(r.structural_cluster, recon)]
            for j, ks in enumerate((same, diff)):
                y = 2 * k + j
                ks = np.array(ks, int)
                if len(ks):
                    jit = rng.uniform(-0.3, 0.3, len(ks))
                    cols = np.where(lkv[ks], C_LINK, C_NOLINK)
                    ax.scatter(idv[ks], y + jit, s=2.2 ** 2, c=cols, edgecolors="none", alpha=0.85, zorder=3)
                else:
                    ax.text(0.01, y, "no pairs", fontsize=PT_SMALL, color=fk.INK2, va="center")
            t1 = f"Cluster {r.structural_cluster}"
            lab.text(0, 2 * k, t1, fontsize=PT_TICK, color=fk.INK, va="center", fontweight="bold")
            lab.text(1, 2 * k, "same gain", fontsize=PT_SMALL, color=fk.INK2, va="center", ha="right")
            lab.text(1, 2 * k + 1, "other gains", fontsize=PT_SMALL, color=fk.INK2, va="center", ha="right")
            exp.append(t1)
            t2 = f"{int(r.gains)} gains → {r.across_class}"
            t3 = (f"{int(r.across_clade_n_linked)}/{int(r.across_clade_n_pairs)} pairs, "
                  f"{int(r.gain_clade_pairs_linked)}/{int(r.gain_clade_pairs)} clade pairs linked")
            txt.text(0, 2 * k, t2, fontsize=PT_SMALL, color=fk.INK, va="center", fontweight="bold")
            txt.text(0, 2 * k + 1, t3, fontsize=PT_SMALL, color=fk.INK2, va="center")
            if recon != "main":
                lab.text(0, 2 * k + 1, r.setting.replace(", collapse", ","), fontsize=5.5, color=fk.INK2,
                         va="center")
            ax.axhline(2 * k - 0.5, color=C_RULE, linewidth=0.4, zorder=0.2)
        ax.set_xlim(0, 1.02)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        ax.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
        style_rows(fk, ax, n, "Amino-acid identity of a domain pair (step 19)")
        ttl = ("Clusters with ≥ 2 gains in the main setting" if recon == "main" else
               "Clusters with 1 gain in the main setting but ≥ 2 in another setting (that setting's reconstruction)")
        panel_title(fk, ov, ax, W, H, "ab"[bi], ttl, dy=8)
        exp.append(ttl)
        y_top += n * ROW_PT + gap_b
    k1 = [("dot", C_LINK, "profile-linked pair (step 21)"), ("dot", C_NOLINK, "not linked"),
          ("band", C_BAND, f"between-cluster background, median–P95 ({100 * BG['p95']:.1f}%)")]
    key_row(fk, font, ov, MARGIN, 14, k1)
    exp += [k[2] for k in k1]
    legend = (
        "Are the domains of separate gains of one cluster related? (step 27). For each cluster with two or more gains "
        "of its domain on the tree, every pair of its cut domains on the tree is shown: upper row of a cluster = "
        "both domains descend from the same gain (same gain clade), lower row = from different gains. "
        "x = amino-acid identity of the pair (step 19, overlap alignment); blue = the pair is linked by a PSI-BLAST "
        "profile (step 21, E <= 1e-3 in either direction), orange = not linked. Grey band: the between-cluster "
        f"background (pairs of domains of different clusters) from its median ({100 * BG['median']:.1f}%) to its 95th "
        f"percentile ({100 * BG['p95']:.1f}%, dashed); background profile-link rate {100 * BG['link_rate']:.2f}%. "
        "Right: pairs linked across gain clades, gain-clade pairs with at least one link, and the reading: "
        "homologous = every gain clade linked to the others (directly or through another clade) or mean identity "
        "across clades above the background 95th percentile (one origin, spread by transfer or loss); background = no "
        "link and mean identity at or below it (consistent with independent origins); mixed = some clades linked, "
        "others not. (a) Main reconstruction (2:1, midpoint, < 0.70 collapsed). (b) Clusters with one gain in the "
        f"main setting but at least two in another of the {n_settings} settings: the reconstruction of the setting with the "
        "most gains (ties: closest to the main setting); shown for completeness, not used in the verdict. Points "
        "are jittered vertically. Tables: cut_domain_origin_gain_clade_homology.csv, "
        "cut_domain_origin_gain_clade_pairs.csv.\n")
    fw.save(fig, W, H, "gain_clade_homology", "Homology across gain clades", exp, legend)


# ---------------------------------------------------------------- Figure 4: congruence ------------------------- #
def fig_congruence(fk, font, ctx, fw):
    n_settings, n_roots, n_leaves = ctx["n_settings"], ctx["n_roots"], ctx["n_leaves"]
    cong, mt, cross, va = ctx["cong"], ctx["mt"], ctx["cross"], ctx["va"]
    W = 180 * fk.MM
    SC = 236.0
    head = 80.0
    mrows = mt[mt.r_backbone.notna()].copy()
    mrows["_c"] = mrows.structural_cluster.astype(int)
    mrows = mrows.sort_values("_c")
    nm = len(mrows)
    nc = len(cross)
    yb = head + max(SC, nm * ROW_PT) + 62
    H = yb + nc * ROW_PT + 40
    fig = fk.plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    ov = overlay(fig, W, H)
    # a: scatter (colour = host relation; flagged pairs larger with an ink edge, labelled with the cluster)
    ax = ax_pt(fig, W, H, MARGIN + 30, head, SC, SC)
    rel_col = dict(zip(RELATION_ORDER, REL_RAMP))
    d = cong[cong.backbone_identity.notna()]
    for relname in RELATION_ORDER:
        s_ = d[d.host_relation == relname]
        if len(s_):
            ax.scatter(s_.backbone_identity, s_.domain_aa_identity, s=2.0 ** 2, color=rel_col[relname],
                       edgecolors="none", alpha=0.8, zorder=3)
    ax.plot([0, 1], [0, 1], color=fk.INK2, linewidth=0.6, zorder=2)
    ax.plot([0, 1 - FLAG_EXCESS], [FLAG_EXCESS, 1], color=fk.INK2, linewidth=0.6, linestyle=(0, (2, 1.5)), zorder=2)
    fl = d[d.flag_domain_much_more_similar]
    ax.scatter(fl.backbone_identity, fl.domain_aa_identity, s=3.8 ** 2, c=[rel_col[x] for x in fl.host_relation],
               edgecolors=fk.INK, linewidths=0.7, zorder=4)
    done = []
    for r in fl.itertuples():
        if any(abs(r.backbone_identity - a) < 0.04 and abs(r.domain_aa_identity - b) < 0.04 and r.structural_cluster == c
               for a, b, c in done):
            continue
        ax.annotate(r.structural_cluster, (r.backbone_identity, r.domain_aa_identity), xytext=(-6, 3),
                    textcoords="offset points", fontsize=PT_SMALL, color=fk.INK, ha="right", fontweight="bold")
        done.append((r.backbone_identity, r.domain_aa_identity, r.structural_cluster))
    ax.set_xlim(0.15, 1.01)
    ax.set_ylim(0.1, 1.01)
    style_xy(fk, ax, "Backbone identity (archaellin, domain masked)", "Domain identity")
    panel_title(fk, ov, ax, W, H, "a", f"Within-cluster pairs on the tree ({len(d):,})")
    # relation key (counts), two rows at the top
    rel_entries = [("square", rel_col[r_], f"{r_} ({int((d.host_relation == r_).sum()):,})")
                   for r_ in RELATION_ORDER if (d.host_relation == r_).any()]
    ov.text(MARGIN, 26, "Hosts of the pair:", fontsize=PT_TICK, color=fk.INK, fontweight="bold", va="baseline")
    x_after = MARGIN + font.width("Hosts of the pair:", PT_TICK, "bold") + 8
    key_row(fk, font, ov, x_after, 26, rel_entries[:4])
    key_row(fk, font, ov, x_after, 38, rel_entries[4:])
    ov.scatter([x_after + 4.5], [50 - 2.6], s=3.8 ** 2, color=REL_RAMP[2], edgecolors=fk.INK, linewidths=0.7)
    t_fl = (f"ink edge: domain identity ≥ backbone identity + {FLAG_EXCESS:.2f} ({len(fl)} pairs; dashed "
            "line), labelled with the cluster")
    ov.text(x_after + 12, 50, t_fl, fontsize=PT_TICK, color=fk.INK, va="baseline")
    rel_texts = ["Hosts of the pair:", t_fl] + [e_[2] for e_ in rel_entries]
    # b: Mantel
    bx = W - MARGIN - 120
    axm = ax_pt(fig, W, H, bx, head, 120, nm * ROW_PT)
    labm = ax_pt(fig, W, H, bx - 26, head, 22, nm * ROW_PT)
    labm.set_xlim(0, 1)
    labm.set_ylim(nm - 0.5, -0.5)
    labm.set_axis_off()
    axm.axvline(0, color=fk.INK2, linewidth=0.5)
    mtexts = []
    for i, r in enumerate(mrows.itertuples()):
        labm.text(1, i, r.structural_cluster, fontsize=PT_TICK, color=fk.INK, ha="right", va="center")
        mtexts.append(r.structural_cluster)
        axm.scatter([r.r_backbone], [i - 0.15], s=3.6 ** 2, color=fk.INK if r.q_backbone < 0.05 else C_NULL,
                    edgecolors="#ffffff", linewidths=0.3, zorder=3)
        if pd.notna(r.r_patristic):
            axm.scatter([r.r_patristic], [i + 0.18], s=3.0 ** 2, marker="D",
                        color=C_NOLINK if r.q_patristic < 0.05 else "#f3c7b2", edgecolors="#ffffff", linewidths=0.3,
                        zorder=3)
    axm.set_xlim(-1.06, 1.06)                      # 2026-12-02: r = +-1 no longer clipped
    axm.set_xticks([-1, -0.5, 0, 0.5, 1])
    style_rows(fk, axm, nm, "Mantel r (Spearman)")
    panel_title(fk, ov, axm, W, H, "b", "Domain distance vs gene distance")
    labm.text(1, -1.1, "Cluster", fontsize=PT_TICK, color=fk.INK2, ha="right", va="center")
    # c: cross-phylum gain clades
    axc = ax_pt(fig, W, H, MARGIN + 170, yb, W - 2 * MARGIN - 170 - 60, nc * ROW_PT)
    labc = ax_pt(fig, W, H, MARGIN, yb, 166, nc * ROW_PT)
    labc.set_xlim(0, 1)
    labc.set_ylim(nc - 0.5, -0.5)
    labc.set_axis_off()
    ctexts = []
    rngj = np.random.default_rng(SEED)
    for i, r in enumerate(cross.itertuples()):
        t = f"{r.event_id}: {r.phyla.replace('Candidatus ', 'Ca. ').replace(';', ' × ')}"
        labc.text(0, i, t, fontsize=PT_SMALL, color=fk.INK, va="center")
        ctexts.append(t)
        bg = cross.iloc[i]["_bg"]
        if len(bg):
            q1, q2, med = np.quantile(bg, 0.025), np.quantile(bg, 0.975), np.median(bg)
            axc.plot([q1, q2], [i, i], color=C_NULL, linewidth=2.4, solid_capstyle="butt", zorder=1)
            axc.plot([np.quantile(bg, 0.95)] * 2, [i - 0.32, i + 0.32], color=fk.INK2, linewidth=0.8, zorder=2)
        else:
            axc.text(1.0, i, "no background", fontsize=PT_SMALL, color=fk.INK2, va="center", ha="right")
        car = cross.iloc[i]["_car"]
        if len(car):
            axc.scatter(car, i + rngj.uniform(-0.22, 0.22, len(car)), s=2.4 ** 2, color=fk.INK, edgecolors="none",
                        alpha=0.85, zorder=3)
    axc.set_xlim(0, 1)
    axc.set_xticks([0, 0.25, 0.5, 0.75, 1])
    axc.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    style_rows(fk, axc, nc, "Backbone identity of cross-phylum pairs")
    panel_title(fk, ov, axc, W, H, "c", "Gain clades whose carriers span two phyla")
    k3 = [("dot", fk.INK, "carrier pairs"), ("bar", C_NULL, "background 2.5–97.5%"),
          ("tick", fk.INK2, "background P95")]
    key_row(fk, font, ov, MARGIN + 170, yb - 22, k3)
    k2 = [("dot", fk.INK, "backbone, q < 0.05"), ("dot", C_NULL, "q ≥ 0.05"),
          ("diamond", C_NOLINK, "tree distance, q < 0.05"), ("diamond", "#f3c7b2", "q ≥ 0.05")]
    key_row(fk, font, ov, MARGIN, 14, k2)
    n_flag = len(fl)
    legend = (
        "Did the domain travel with its host gene? (step 27). (a) Every pair of cut domains of the same cluster whose "
        f"proteins are both on the tree ({len(d):,} pairs): x = identity of the archaellin backbone (1 - p-distance "
        f"over the columns of the MUSCLE alignment of all {n_leaves:,} archaellins where both have a residue, after masking "
        "the domain span of each protein), y = amino-acid identity of the two domains (step 19). Colour: the deepest "
        "NCBI rank shared by the two hosts (genus ... kingdom). Solid line y = x; dashed line y = x + "
        f"{FLAG_EXCESS:.2f}: pairs above it ({n_flag}, drawn larger with a dark edge and labelled with the cluster) have "
        "domains much more alike "
        "than the genes that carry them (domain transfer or recombination between archaellin genes). Domain identity "
        "counts internal gaps and backbone identity does not, so the comparison leans towards backbone > domain. (b) "
        "Mantel test per cluster with at least four domains on the tree: Spearman correlation between domain "
        "distance (1 - identity) and backbone distance (dots), or patristic distance on the tree (diamonds; "
        f"sensitivity only: the tree was built from full-length sequences, domains included); "
        f"{ctx['args'].n_perm:,} permutations, or all permutations when n! <= {EXACT_MAX:,}; one-sided; "
        "Benjamini-Hochberg across clusters; full colour = q < 0.05. "
        "A positive correlation means the domain diverged along with its gene. (c) Gain clades of the main "
        "reconstruction whose cut carriers lie in two phyla: dots = backbone identity of their cross-phylum carrier "
        "pairs; grey bar = 2.5-97.5% and tick = 95th percentile of random cross-phylum pairs of the same two phyla "
        f"({CROSS_BG_PAIRS:,} pairs per phylum pair; leaves < {LEN_CUT} aa, inspected without cut, or with a cut domain "
        "masked; the "
        "cluster's carriers excluded; for a phylum with no other leaf, the other phyla of its kingdom). Carriers "
        "above the background 95th percentile point to the whole archaellin gene moving between hosts (or to "
        "mis-assigned host taxonomy). Tables: cut_domain_origin_congruence.csv, cut_domain_origin_mantel.csv, "
        "cut_domain_origin_cross_taxon_gains.csv.\n")
    exp = rel_texts + mtexts + ctexts + [k[2] for k in k2 + k3]
    fw.save(fig, W, H, "congruence", "Domain versus host-gene divergence", exp, legend)


# ---------------------------------------------------------------- Figure 5: trait level ------------------------ #
def fig_trait(fk, font, ctx, fw):
    T_, BG, null_any, pr, trait = ctx["TRAIT"], ctx["BG"], ctx["null_any"], ctx["pr"], ctx["trait"]
    W = 180 * fk.MM
    head = 40.0
    pw = (W - 2 * MARGIN - 40) / 2
    ph = 110.0
    multi = trait[trait.n_clusters >= 2].copy()
    multi["_n"] = multi.n_clusters.astype(int)
    multi = multi.sort_values(["_n", "event_id"], ascending=[False, True])
    nf = len(multi)
    y2 = head + ph + 50
    y3 = y2 + ph + 50
    H = y3 + max(110, nf * ROW_PT) + 40
    fig = fk.plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    ov = overlay(fig, W, H)
    exp = []
    for k, (pn, ttl) in enumerate((("inspected", "Null: carriers placed among inspected long leaves"),
                                   ("all_leaves", "Null: carriers placed among all leaves"))):
        ax = ax_pt(fig, W, H, MARGIN + 30 + k * (pw + 10), head, pw - 30, ph)
        g = null_any[pn]
        bins = np.arange(min(g.min(), T_["gains_main"]) - 0.5, g.max() + 1.5, 1 if pn == "inspected" else 4)
        ax.hist(g, bins=bins, color=C_NULL, edgecolor="none", zorder=2)
        ax.axvspan(T_["gains_main"], T_["gains_main_max_tied"], color="#cde2fb", zorder=1)
        ax.axvline(T_["gains_main"], color=C_LINK, linewidth=1.2, zorder=3)
        pv = T_["p_fewer_inspected"] if pn == "inspected" else T_["p_fewer_all_leaves"]
        med = T_["null_median_inspected"] if pn == "inspected" else T_["null_median_all_leaves"]
        t = f"observed {T_['gains_main']} (tied up to {T_['gains_main_max_tied']}); null median {med:.0f}; p = {pv:.3g}"
        ax.text(0.02 if pn == "inspected" else 0.98, 0.97, t.replace("; null", ";\nnull") if pn == "inspected" else t,
                transform=ax.transAxes, fontsize=PT_SMALL, color=fk.INK, ha="left" if pn == "inspected" else "right",
                va="top", bbox={"boxstyle": "square,pad=0.15", "facecolor": "#ffffff", "edgecolor": "none",
                                "alpha": 0.85})
        ax.set_ylim(0, ax.get_ylim()[1] * 1.22)
        if pn == "all_leaves":
            ax.set_xlim(0, g.max() + 10)
        style_xy(fk, ax, "Trait gains (main setting)", "Random placements")
        panel_title(fk, ov, ax, W, H, "ab"[k], ttl)
        exp += [ttl]
    within, between = pr[pr.same], pr[~pr.same]
    bins = np.linspace(0, 1, 41)
    for k, (dd, ttl) in enumerate(((within, f"Pairs within a cluster ({len(within):,})"),
                                   (between, f"Pairs between clusters ({len(between):,})"))):
        ax = ax_pt(fig, W, H, MARGIN + 30 + k * (pw + 10), y2, pw - 30, ph)
        v = dd.aa_identity.dropna().to_numpy()
        ax.hist(v, bins=bins, weights=np.full(len(v), 100 / len(v)), color=C_LINK if k == 0 else C_NULL,
                edgecolor="none", zorder=2)
        ax.axvline(np.mean(v), color=fk.INK, linewidth=0.8, zorder=3)
        t = f"mean {100 * np.mean(v):.1f}%; profile-linked {100 * dd.link.mean():.1f}%"
        ax.text(0.98, 0.97, t, transform=ax.transAxes, fontsize=PT_SMALL, color=fk.INK, ha="right", va="top")
        ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        ax.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
        style_xy(fk, ax, "Amino-acid identity of the domain pair", "Share of pairs (%)")
        panel_title(fk, ov, ax, W, H, "cd"[k], ttl)
        exp += [ttl, t]
    # e: link rates
    ax = ax_pt(fig, W, H, MARGIN + 30, y3, pw - 30, 110)
    bars = [("within a cluster", BG["within_link_rate"], BG["within_n_linked"], BG["within_n_pairs"]),
            ("between clusters, same trait clade", T_["between_same_trait_clade_link_rate"],
             None, T_["between_pairs_same_trait_clade"]),
            ("between clusters, other trait clades", T_["between_other_trait_clade_link_rate"], None, None)]
    ys = np.arange(len(bars))
    ax.barh(ys + 0.12, [b[1] * 100 for b in bars], height=0.42, color=[C_LINK, C_LINK, C_NULL], zorder=2)
    for y, b in zip(ys, bars):
        ax.text(b[1] * 100 + 1.5, y + 0.12, f"{100 * b[1]:.2f}%", fontsize=PT_SMALL, color=fk.INK, va="center")
        ax.text(0.8, y - 0.26, b[0], fontsize=PT_SMALL, color=fk.INK, va="center", ha="left")
    ax.set_yticks([])
    ax.set_ylim(len(bars) - 0.35, -0.6)
    ax.set_xlim(0, 100)
    style_xy(fk, ax, "Domain pairs linked by a profile (%)", "")
    ax.grid(axis="y", visible=False)
    t_e = f"permutation p = {T_['perm_p_link']:.4f} ({T_['n_perm']:,} shuffles of the trait-clade labels)"
    ax.text(0.98, 0.04, t_e, transform=ax.transAxes, fontsize=PT_SMALL, color=fk.INK2, ha="right", va="bottom")
    panel_title(fk, ov, ax, W, H, "e", "Are clusters that share a trait clade related?")
    exp += [b[0] for b in bars] + [t_e]
    # f: clusters vs profile families per multi-cluster trait clade
    axf = ax_pt(fig, W, H, MARGIN + 30 + pw + 10 + 40, y3, pw - 70, nf * ROW_PT)
    labf = ax_pt(fig, W, H, MARGIN + 30 + pw + 10, y3, 38, nf * ROW_PT)
    labf.set_xlim(0, 1)
    labf.set_ylim(nf - 0.5, -0.5)
    labf.set_axis_off()
    for i, r in enumerate(multi.itertuples()):
        labf.text(1, i, r.event_id.replace("any_", ""), fontsize=PT_SMALL, color=fk.INK, ha="right", va="center")
        axf.plot([r.n_profile_families, r.n_clusters], [i, i], color=C_NULL, linewidth=1.0, zorder=1)
        axf.scatter([r.n_clusters], [i], s=3.6 ** 2, color=fk.INK, edgecolors="#ffffff", linewidths=0.3, zorder=3)
        axf.scatter([r.n_profile_families], [i], s=3.2 ** 2, marker="D", color=C_LINK, edgecolors="#ffffff",
                    linewidths=0.3, zorder=4)
    axf.set_xlim(0, max(multi.n_clusters.astype(int).max(), multi.n_profile_families.astype(int).max()) + 1)
    from matplotlib.ticker import MaxNLocator
    axf.xaxis.set_major_locator(MaxNLocator(integer=True))
    style_rows(fk, axf, nf, "Count in the trait clade")
    panel_title(fk, ov, axf, W, H, "f", "Trait clades with ≥ 2 clusters")
    kf = [("dot", fk.INK, "structural clusters"), ("diamond", C_LINK, "profile-linked families")]
    key_row(fk, font, ov, MARGIN, 14, kf + [("band", "#cde2fb", "tied reconstructions (a, b)"),
                                            ("line", C_LINK, "observed (a, b)")])
    exp += [k[2] for k in kf]
    legend = (
        "The trait 'the archaellin carries any inserted domain' (step 27). (a, b) Number of gains of the trait on the "
        f"tree in the main parsimony setting (blue line, {T_['gains_main']}; light blue = up to "
        f"{T_['gains_main_max_tied']} among equally parsimonious reconstructions) against the same number of carriers "
        f"({T_['n_carriers']}) placed at random (grey, {len(null_any['inspected']):,} "
        "draws re-drawn with step 26's seeds; summary identical to step 26): (a) among the inspected leaves of at "
        "least 280 residues (the domain search looked only at those), (b) among all leaves. One-sided p = share of "
        "random placements with as few gains or fewer. (c, d) Amino-acid identity of domain pairs (step 19) within "
        "one structural cluster and between clusters; vertical line = mean. (e) Share of domain pairs linked by a "
        "PSI-BLAST profile (step 21): within clusters; between clusters whose domains descend from the same trait "
        f"gain; between clusters in different trait gains. The permutation shuffles the trait-gain labels of the "
        f"{len(ctx['dom_leaf'])} domains on the tree. (f) Each trait gain whose clade holds two or more structural "
        "clusters: number of clusters (black) and number of profile-linked families their domains form (blue diamonds; "
        f"families are connected groups of profile links over all {len(ctx['mem'])} domains). Fewer families than "
        "clusters = clusters of one "
        "trait clade that are related by sequence; more families than clusters = a cluster whose domains are not "
        "all linked (clusters split over several families: "
        + (", ".join(ctx["stats"]["sequence_families"]["clusters_split_over_several_families"]) or "none")
        + "). Tables: cut_domain_tree_distribution.csv (row any), "
        "cut_domain_origin_trait_clades.csv, cut_domain_origin_summary.csv.\n")
    fw.save(fig, W, H, "trait", "Trait level: any inserted domain", exp, legend)


# ---------------------------------------------------------------- Figure 6: insertion sites (supplementary) ---- #
def fig_insertion(fk, font, ctx, fw):
    ins, clade_of, gch = ctx["ins"], ctx["clade_of"], ctx["gch"]
    hot = read_csv_table(P["ins_hotspots"])
    refN = {d: (float(v) if v != "" else np.nan) for d, v in zip(ins.domain_id, ins.ref_idx_N)}
    main = gch[gch.reconstruction == "main"].copy()
    main["_g"] = main.gains.astype(int)
    main["_c"] = main.structural_cluster.astype(int)
    main = main.sort_values(["_g", "_c"], ascending=[False, True])
    rows = []
    for r in main.itertuples():
        dmap = clade_of[(r.structural_cluster, "main")]
        for evid in sorted(set(dmap.values())):
            rows.append((r.structural_cluster, evid, [refN[d] for d, e in dmap.items() if e == evid]))
    n = len(rows)
    W = 180 * fk.MM
    head, LAB_W, TXT_W = 56.0, 92.0, 70.0
    H = head + n * ROW_PT + 36
    fig = fk.plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    ov = overlay(fig, W, H)
    ax = ax_pt(fig, W, H, MARGIN + LAB_W + 6, head, W - 2 * MARGIN - LAB_W - 6 - TXT_W, n * ROW_PT)
    lab = ax_pt(fig, W, H, MARGIN, head, LAB_W, n * ROW_PT)
    txt = ax_pt(fig, W, H, W - MARGIN - TXT_W + 6, head, TXT_W - 6, n * ROW_PT)
    for a_ in (lab, txt):
        a_.set_xlim(0, 1)
        a_.set_ylim(n - 0.5, -0.5)
        a_.set_axis_off()
    for h in hot.itertuples():
        ax.axvspan(float(h.ref_idx_min) - 0.5, float(h.ref_idx_max) + 0.5, color=C_BAND, zorder=0)
        ax.text((float(h.ref_idx_min) + float(h.ref_idx_max)) / 2, -0.9, h.site_id, fontsize=PT_SMALL, color=fk.INK2,
                ha="center", va="bottom")
    rng = np.random.default_rng(SEED)
    prev = None
    exp = []
    for i, (c, evid, vals) in enumerate(rows):
        v = np.array([x for x in vals if not np.isnan(x)])
        if len(v):
            ax.scatter(v, i + rng.uniform(-0.22, 0.22, len(v)), s=2.6 ** 2, color=fk.INK, edgecolors="none",
                       alpha=0.85, zorder=3)
        t = f"Cluster {c}" if c != prev else ""
        lab.text(0, i, t, fontsize=PT_TICK, color=fk.INK, va="center", fontweight="bold")
        lab.text(1, i, evid.split("_")[-1], fontsize=PT_SMALL, color=fk.INK2, va="center", ha="right")
        if c != prev:
            ax.axhline(i - 0.5, color=C_RULE, linewidth=0.4, zorder=0.2)
            cls = ctx["ins_by_clade"].get(c, {}).get("class", "")
            txt.text(0, i, cls, fontsize=PT_SMALL, color=fk.INK, va="center")
            exp.append(f"Cluster {c}")
        prev = c
    ref20 = ctx["m20"]["stats"]["reference"]                     # 2026-12-02: from step 20's record (was fixed text)
    ref_len = int(ref20["reference_sequence_len"])
    ref_org = next((r_["organism"].split(" (")[0] for r_ in ref20.get("reference_structures_rows", [])
                    if r_.get("organism")), "")
    ax.set_xlim(0, ref_len + 3)                    # the last reference residue is not drawn on the axis edge
    style_rows(fk, ax, n, f"Insertion point (N-junction, reference index of the {ref_len}-residue ArlB1 frame)")
    ttl = "Insertion sites of the gain clades — NOT used in the verdict; reference frame pending the user's choice"
    panel_title(fk, ov, ax, W, H, "", ttl, dy=26)
    exp.append(ttl)
    legend = (
        "SUPPLEMENTARY - not used in the verdict; the reference frame for insertion positions is pending the user's "
        "choice (step 27, insertion-site rule). For each cluster with two or more gains in the main reconstruction, "
        "one row per gain clade (g001, g002, ... = event IDs of step 26): the N-terminal junction of each cut domain "
        f"on the canonical ArlB1 frame of step 20 ({ref_org} ArlB1 without its own "
        f"insertion, {ref_len} reference residues, rebuilt from {ref20['pdb']} chain {ref20['chain']}; step 20 run "
        f"{ctx['m20']['run_utc']}). Grey bands: step 20's {len(hot)} insertion hotspots "
        f"{hot.site_id.iloc[0]}-{hot.site_id.iloc[-1]} (single-linkage groups of N-junctions <= "
        f"{ctx['m20']['params']['site_tolerance']} residues apart over all domains). Right: whether the gain clades' "
        "median N-junctions lie "
        f"within {SAME_SITE_RES} residues (same site), more than {DISTINCT_SITE_RES} apart (distinct sites) or in "
        "between (adjacent sites). Gain clades of one cluster at the same site would argue for one origin; distinct "
        "sites for separate insertions. Tables: cut_domain_insertion_sites.csv (step 20), "
        "cut_domain_origin_gain_clade_homology.csv (columns insertion_*).\n")
    fw.save(fig, W, H, "insertion_sites_supp", "Insertion sites of the gain clades (supplementary)", exp, legend)


# ----------------------------------------------------------------------------------------------------------------- #
# HTML report (self-contained; every number from the tables / ctx, inserted by code)
# ----------------------------------------------------------------------------------------------------------------- #
def _img_b64(png: Path, width_px: int) -> str:
    from PIL import Image
    im = Image.open(png)
    if im.width > width_px:
        im = im.resize((width_px, round(im.height * width_px / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.convert("RGB").save(buf, format="PNG", optimize=True)
    return base64.b64encode(buf.getvalue()).decode()


def write_report(ctx, fig_out) -> dict:
    n_settings, n_roots, n_leaves = ctx["n_settings"], ctx["n_roots"], ctx["n_leaves"]
    E = html.escape
    va, T_, BG, vcount, vlists, vpartial = ctx["va"], ctx["TRAIT"], ctx["BG"], ctx["vcount"], ctx["vlists"], \
        ctx["vpartial"]
    gch, mt, cross, cong, stats = ctx["gch"], ctx["mt"], ctx["cross"], ctx["cong"], ctx["stats"]
    FAM = stats["sequence_families"]
    pngs = {p.stem.replace(FIG_PREFIX, ""): p for p in fig_out if p.suffix == ".png"}
    legends = {p.stem.replace(FIG_PREFIX, "").replace("_legend", ""): p.read_text(encoding="utf-8")
               for p in fig_out if p.name.endswith("_legend.txt")}
    n_an = len(va)
    one = vcount[V_FOUNDER] + vcount[V_DIVERGED]
    pc = lambda v, nd=1: "–" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{100 * v:.{nd}f}%"  # noqa: E731,E501
    cl = lambda lst: ", ".join(lst) if lst else "none"  # noqa: E731
    n_not_in = int(ctx["dist"].at["any", "n_in_cluster_file"]) - int(ctx["dist"].at["any", "n_on_tree"])
    partial = sorted(va[va.partial_cluster_on_tree].structural_cluster, key=int)
    border = va[va.borderline]
    nconv = vcount[V_CONVERGENT]
    mt_ok = mt[mt.r_backbone.notna()]
    n_cong = int((mt_ok.q_backbone < 0.05).sum())
    nflag = int(cong.flag_domain_much_more_similar.sum())
    hint = cross[cross.whole_gene_transfer_hint] if len(cross) else cross
    conv_same_site = [c for c in vlists[V_CONVERGENT]
                      if ctx["ins_by_clade"].get(c, {}).get("class") == "same site"] if ctx["step20_fresh"] else []
    # 2026-12-02: every sentence of the answer follows the numbers (headline by HEADLINE_RULE; trait sentences by the
    # pre-specified trait reading); nothing in it is fixed text about the result
    s_ = lambda k: "" if k == 1 else "s"  # noqa: E731
    head_txt = headline(vcount, n_an)
    lst = lambda v: f": {cl(vlists[v])}" if vlists[v] else ""  # noqa: E731
    answer = [
        f"<b>{E(head_txt)}.</b> Of the {n_an} structural clusters with at least two carriers on the archaellin tree, "
        f"{one} arose once and were inherited ({vcount[V_FOUNDER]} with clearly related domain sequences, "
        f"{vcount[V_DIVERGED]} whose sequences have drifted apart{lst(V_DIVERGED)}), and {vcount[V_SPREAD]} arose "
        f"once but now sit in several separate places on the tree with related domains in every place (spread by "
        f"horizontal transfer or by repeated loss{lst(V_SPREAD)}).",
        (f"{nconv} cluster{s_(nconv)} ({cl(vlists[V_CONVERGENT])}) look{'s' if nconv == 1 else ''} like independent "
         "origins of the same kind of domain (convergence)" if nconv else
         "No cluster looks like independent origins of the same kind of domain (convergence)")
        + (f"; in {cl(conv_same_site)}, however, every gain clade inserts at the same site of the archaellin, which "
           "argues for one origin (insertion sites are supplementary and not used in the verdict)"
           if conv_same_site else "")
        + f". {vcount[V_UNDECIDED]} cannot be decided{lst(V_UNDECIDED)}.",
        (f"For the trait \"carries any inserted domain\" the answer is different: it arose many separate times "
         f"({T_['gains_main']} gains on the tree, as many as random placement of the same carriers among long "
         f"archaellins gives: median {T_['null_median_inspected']:.0f}, p = {T_['p_fewer_inspected']:.2f}), and "
         f"domains from different lineages share no detectable sequence ancestry (profile links in "
         f"{pc(T_['between_other_trait_clade_link_rate'], 2)} of pairs)."
         if T_["separate_insertions_across_lineages"] else
         f"For the trait \"carries any inserted domain\": {T_['gains_main']} gains on the tree (random placement of "
         f"the same carriers among long archaellins: median {T_['null_median_inspected']:.0f}, p = "
         f"{T_['p_fewer_inspected']:.2f}); domains of different lineages are profile-linked in "
         f"{pc(T_['between_other_trait_clade_link_rate'], 2)} of pairs. The pre-specified reading across lineages "
         f"is: {E(T_['reading_across_lineages'])}."),
        (f"Within one lineage, however, different structural clusters are often related "
         f"({pc(T_['between_same_trait_clade_link_rate'])} of their domain pairs are profile-linked, permutation "
         f"p = {T_['perm_p_link']:.4f}), so there one insertion seems to have diversified into several structural "
         f"clusters." if T_["related_clusters_within_lineages"] else
         f"Clusters that share a lineage are no more related than chance "
         f"({pc(T_['between_same_trait_clade_link_rate'])} of their domain pairs are profile-linked, permutation "
         f"p = {T_['perm_p_link']:.4f})."),
        f"In {n_cong} of {len(mt_ok)} testable clusters the domain diverged in step with its host gene, as expected "
        f"for vertical inheritance."]
    gloss = [
        ("Structural cluster", f"one of the {CLUSTER_METHOD_WORDING}; the verdicts are given per cluster."),
        ("Founder effect (single origin)", "the domain was inserted once, in one ancestral archaellin, and all "
         "present carriers inherited it from that ancestor."),
        ("Convergence (independent origins)", "the same kind of domain (here: a domain of the same structural "
         "cluster) was inserted several times independently in unrelated archaellins."),
        ("Horizontal transfer", "a gene or a piece of a gene moved between organisms (or between archaellin genes) "
         "other than from parent to offspring. It can make one origin look like several on the tree."),
        ("Gain", "a branch of the tree on which, in the most parsimonious reconstruction, the domain appears. One "
         "gain = everything below inherited it (minus later losses). Counted with Sankoff parsimony; a gain costs "
         "twice a loss in the main setting."),
        ("Null model", "what the numbers would look like by chance: here, the same number of carriers placed at "
         "random among the archaellins that were inspected for domains (at least 280 residues)."),
        ("SES (standardised effect size)", "(observed - mean of the null) / standard deviation of the null. Negative "
         "values for tree distances mean that the carriers sit closer together on the tree than random sets."),
        ("Profile link", "a PSI-BLAST profile built from one domain finds the other (E <= 1e-3): evidence of common "
         "ancestry even when the identity is below 30%."),
        ("Gain clade", "the carriers that descend from one gain."),
        ("Background", f"pairs of domains from different structural clusters: median identity "
         f"{pc(BG['median'])}, 95th percentile {pc(BG['p95'])}, {pc(BG['link_rate'], 2)} profile-linked.")]
    vt_rows = []
    vv = va.copy()
    vv["_n"] = vv.n_carriers.astype(int)
    vv["_c"] = vv.structural_cluster.astype(int)
    for r in vv.sort_values(["_n", "_c"], ascending=[False, True]).itertuples():
        col = VERDICT_COLOURS[r.verdict]
        mant = "–" if pd.isna(r.mantel_r_backbone) else (f"{r.mantel_r_backbone:.2f}"
                                                          + ("*" if r.mantel_q_backbone < 0.05 else ""))
        vt_rows.append(
            f"<tr><td>{E(r.structural_cluster)}{DAGGER if r.partial_cluster_on_tree else ''}</td>"
            f"<td>{E(size_label(r))}</td><td>{int(r.gains_main)} ({int(r.gains_min_all_settings)}–"
            f"{int(r.gains_max_all_settings)})</td><td>{pc(r.share_settings_1_gain, 0)}</td>"
            f"<td>{r.mpd_ses_inspected:.1f}</td><td>{pc(r.within_mean_aa_identity)}</td>"
            f"<td>{pc(r.within_frac_profile_linked, 0)} / {pc(r.largest_profile_component_share, 0)}</td>"
            f"<td>{E(str(r.across_class_main) or '–')}</td><td>{mant}</td>"
            f"<td><span class='sw' style='background:{col}'></span>{E(r.verdict)}"
            f"{' ' + BORDER_MARK if r.borderline else ''}</td><td class='why'>{E(r.verdict_reason)}</td></tr>")
    vtable = ("<table class='vt'><thead><tr><th>Cluster</th><th>on tree / in file</th><th>Gains main (range)</th>"
              "<th>Settings with 1 gain</th><th>SES</th><th>Mean identity</th><th>Linked pairs / largest group</th>"
              "<th>Across gain clades</th><th>Mantel r</th><th>Verdict</th><th>Why (generated by the rules)</th></tr>"
              "</thead><tbody>" + "".join(vt_rows) + "</tbody></table>")
    mg = gch[gch.reconstruction == "main"]
    mg_txt = "; ".join(f"cluster {r.structural_cluster}: {int(r.gains)} gains, {r.across_class} "
                       f"({int(r.gain_clade_pairs_linked)}/{int(r.gain_clade_pairs)} clade pairs linked, across-clade "
                       f"identity {pc(r.across_clade_mean_aa_identity)})"
                       for r in mg.sort_values("gains", ascending=False).itertuples())
    xg = gch[(gch.reconstruction == "max_gains_setting") & ~gch.structural_cluster.isin(mg.structural_cluster)]
    xg_counts = Counter(xg.across_class)

    def fig_block(key, title, shows, caveats, width=1800):
        if key not in pngs:
            if key in FIGURES_REMOVED:     # 2026-12-10 cleanup: note + the section's text, no figure
                return (f"<p class='miss'>{E(FIGURES_REMOVED[key])}</p>"
                        f"<div class='two'><div><h4>What this shows</h4><ul>"
                        f"{''.join(f'<li>{s}</li>' for s in shows if s)}</ul></div><div><h4>Caveats</h4><ul>"
                        f"{''.join(f'<li>{s}</li>' for s in caveats if s)}</ul></div></div>")
            return f"<p class='miss'>Figure {E(key)} not drawn.</p>"
        return (f"<figure><img alt='{E(title)}' src='data:image/png;base64,{_img_b64(pngs[key], width)}'/>"
                f"<figcaption>{E(legends.get(key, ''))}</figcaption></figure>"
                f"<div class='two'><div><h4>What this shows</h4><ul>{''.join(f'<li>{s}</li>' for s in shows if s)}"
                f"</ul></div><div><h4>Caveats</h4><ul>{''.join(f'<li>{s}</li>' for s in caveats if s)}</ul></div></div>")
    hint_txt = "; ".join(f"cluster {r.structural_cluster} ({r.event_id}, {E(r.phyla)}: carriers' backbone identity "
                         f"{pc(r.carrier_backbone_identity_median)} vs background P95 "
                         f"{pc(r.background_backbone_identity_p95)})" for r in hint.itertuples()) if len(hint) else "none"
    # 2026-12-02: the narrative on the old cluster 1 (a cross-kingdom gain clade) generalised: every whole-gene-transfer
    # hint whose gain clade spans two kingdoms
    king_hint = hint[hint.kingdoms.str.contains(";")] if len(hint) else hint
    c1_txt = ("; ".join(f"cluster {r.structural_cluster}'s gain clade {r.event_id} spans "
                        f"{E(r.kingdoms.replace(';', ' and '))}: the carriers' cross-phylum backbone identity is "
                        f"{pc(r.carrier_backbone_identity_median)} (background P95 "
                        f"{pc(r.background_backbone_identity_p95)}, {E(r.background_level)})"
                        for r in king_hint.itertuples())
              + ": the whole archaellin gene, not only the domain, seems to have moved.") if len(king_hint) else ""
    SENS = ctx["SENS"]
    n_gain1 = int((va.gains_main.astype(int) == 1).sum())
    root_ch = SENS["clusters_whose_gains_change_with_the_root"]
    one_by_cost = SENS["clusters_one_gain_by_cost"]
    hi_cost = max(one_by_cost)
    sections = []
    sections.append(("tree", "1. Where the domains arose on the tree", fig_block(
        "tree", "Origin tree",
        [f"{n_gain1} of {n_an} clusters need a single gain in the main setting: all their carriers descend from that "
         "one gain.",
         f"Multi-gain clusters: {cl(sorted(va[va.gains_main.astype(int) >= 2].structural_cluster, key=int))}"
         + ("; " + "; ".join(f"cluster {r.structural_cluster} has {int(r.gains_main)} gains among carriers of "
                             f"{E(str(r.phyla).replace(';', ' and '))}"
                             for r in va[va.gains_main.astype(int) >= 2].sort_values(
                                 "gains_main", ascending=False).head(2).itertuples())
            if (va.gains_main.astype(int) >= 2).any() else "") + ".",
         f"The trait 'any domain' has {T_['gains_main']} separate gain clades (outer ring); "
         f"{T_['n_gain_clades_several_clusters']} of them hold several clusters and "
         f"{T_['carriers_in_several_cluster_clades']} of the {T_['n_carriers']} carriers."],
        [f"The tree is unrooted; the midpoint root is used. "
         + (f"No alternative root ({n_roots} tested in step 26) changes any cluster's gains in the main setting."
            if not root_ch else
            f"Of the {n_roots} roots tested in step 26, some change the gains in the main setting for cluster"
            f"{s_(len(root_ch))} {cl(root_ch)}."),
         f"Parsimony depends on the gain:loss cost: at {hi_cost}:1 (midpoint, < 0.70 collapsed), "
         f"{one_by_cost[hi_cost]} of {n_an} clusters need one gain, at 2:1 {one_by_cost.get(2, 0)} "
         "(see the stability column).",
         f"Gains in collapsed polytomies are drawn at the last common ancestor on the full tree."],
        width=2400)))
    sections.append(("homology", "2. Are separate gains of one cluster related?", fig_block(
        "gain_clade_homology", "Homology across gain clades",
        [f"Main reconstruction: {mg_txt}.",
         f"Clusters with one gain in the main setting but more in another setting ({len(xg)}): "
         + ", ".join(f"{k} {v}" for k, v in sorted(xg_counts.items())) + " (not used in the verdict)."],
        ["No profile link does not prove independence: single-gain clusters can also drift to background "
         f"similarity (single origin, diverged: {cl(vlists[V_DIVERGED])}).",
         # 2026-12-02: how related the domains are INSIDE one gain clade of each independent-origin cluster (main
         # reconstruction); a low share means the cluster is heterogeneous in sequence even within one gain clade
         ("Pairs within one gain clade that are profile-linked, for the independent-origin clusters: "
          + "; ".join(f"cluster {r.structural_cluster} {pc(float(r.within_clade_frac_linked), 0)} of "
                      f"{int(r.within_clade_n_pairs)}" if r.within_clade_n_pairs and int(r.within_clade_n_pairs)
                      else f"cluster {r.structural_cluster} no pair"
                      for r in mg[mg.structural_cluster.isin(vlists[V_CONVERGENT])].assign(
                          _c=lambda x: x.structural_cluster.astype(int)).sort_values("_c").itertuples())
          + ". Where this share is low, the cluster's domains are unrelated by sequence even inside one gain "
          "clade, so the missing links across gain clades say less about separate origins."
          if vlists[V_CONVERGENT] else ""),
         "PSI-BLAST profiles were built from archaellin sequences only; HMM-HMM comparison would be more sensitive.",
         "Only domains whose protein is on the tree can be placed in a gain clade."])))
    sections.append(("congruence", "3. Did the domain travel with its gene?", fig_block(
        "congruence", "Congruence",
        [f"Mantel test (domain vs backbone distance): {n_cong} of {len(mt_ok)} clusters congruent (BH q < 0.05).",
         f"{nflag} of {len(cong):,} within-cluster pairs have a domain at least {FLAG_EXCESS:.2f} more identical than "
         "the gene that carries it: " + E("; ".join(
             f"cluster {c} ({n})" for c, n in sorted(stats['congruence']['flagged_by_cluster'].items(),
                                                       key=lambda kv: int(kv[0])))) + ".",
         f"Gain clades whose carriers' backbones are more alike than random pairs of the same two phyla (whole-gene "
         f"transfer hint): {hint_txt}.",
         c1_txt],
        [f"Backbone identity is computed on the full-length MUSCLE alignment ({ctx['aln_len']:,} columns) with only the cut span "
         "masked; uncut extra regions stay in.",
         "The patristic Mantel test is only a sensitivity check: the tree was built from full-length sequences, "
         "domains included.",
         "Cross-phylum hints can also come from mis-assigned host taxonomy of metagenome-assembled genomes or from "
         "phylum names that NCBI keeps for overlapping groups; phylum pairs involved: "
         + E("; ".join(sorted({r.phyla.replace(";", " x ") for r in cross.itertuples()}))) + "."])))
    sections.append(("trait", "4. The trait \"carries any inserted domain\"", fig_block(
        "trait", "Trait level",
        [f"{T_['gains_main']} gains in the main setting ({T_['gains_main']}–{T_['gains_main_max_tied']} among tied "
         f"reconstructions; {T_['gains_min_all_settings']}–{T_['gains_max_all_settings']} over all {n_settings} settings). "
         f"Random placement among inspected long leaves: median {T_['null_median_inspected']:.0f}, p = "
         f"{T_['p_fewer_inspected']:.2f}; among all leaves: median {T_['null_median_all_leaves']:.0f}. "
         + ("So the trait is as scattered as long archaellins themselves." if T_["p_fewer_inspected"] >= 0.05 else
            "So the trait needs fewer gains than random long archaellins: it is clustered beyond the length screen."),
         f"Within clusters {pc(BG['within_link_rate'])} of domain pairs are profile-linked, between clusters "
         f"{pc(BG['link_rate'], 2)}; mean identity {pc(BG['within_mean'])} vs {pc(BG['mean'])}.",
         f"Between clusters that share a trait gain clade: {pc(T_['between_same_trait_clade_link_rate'])} linked "
         f"(mean identity {pc(T_['between_same_trait_clade_mean_identity'])}); between clusters in different trait "
         f"clades: {pc(T_['between_other_trait_clade_link_rate'], 2)} "
         f"({pc(T_['between_other_trait_clade_mean_identity'])}); permutation p = {T_['perm_p_link']:.4f}.",
         f"The {len(ctx['mem'])} domains form {FAM['n_families']} profile-linked families; "
         f"{FAM['n_multi_cluster_families']} "
         f"families hold more than one structural cluster; {T_['trait_clades_several_clusters_one_family']} trait "
         f"clades with several clusters hold a single family. Only {T_['profile_families_in_several_trait_clades']} "
         "families occur in more than one trait clade.",
         f"Reading (pre-specified): {E(T_['reading'])}."],
        [f"The data cannot tell 'one ancestral insertion that was later replaced by an unrelated domain' from "
         "'separate insertions into a permissive lineage' when the domains are unrelated: both leave unrelated "
         "domains in one trait clade.",
         (f"Parsimony with very cheap losses can explain the trait by one ancient gain: {T_['settings_with_1_gain']} "
          f"of {n_settings} settings give 1 gain ({E(' / '.join(T_['settings_with_1_gain_list']))}; "
          f"{T_['settings_with_1_gain_rootings']} of {n_roots} roots), but with "
          f"{T_['losses_when_1_gain_min']}–{T_['losses_when_1_gain_max']} losses"
          + ("; that the domains of different trait clades are unrelated argues against one ancestral domain for "
             "all of them." if T_["between_other_trait_clade_link_rate"] < 0.05 else ".")
          if T_["settings_with_1_gain"] else
          f"None of the {n_settings} settings explains the trait by a single gain."),
         f"The clusters are {CLUSTER_METHOD_WORDING}; sequence-related clusters in one trait clade suggest that "
         "some clusters are variants of one domain family."])))
    sections.append(("verdicts", "5. Verdict per cluster", fig_block(
        "verdicts", "Verdict summary",
        [f"{vcount[V_FOUNDER]} single origin, {vcount[V_DIVERGED]} single origin with diverged sequence, "
         f"{vcount[V_SPREAD]} one origin spread, {vcount[V_CONVERGENT]} independent origins, "
         f"{vcount[V_UNDECIDED]} undecided; {len(ctx['singletons'])} single-carrier clusters and "
         f"{len(ctx['noleaf'])} clusters without a carrier on the tree are listed but not tested.",
         (f"Partial clusters ({DAGGER}, >= 25% of members off the tree): {cl(partial)}; their verdicts: "
          + E("; ".join(f"{c}: {VERDICT_SHORT[va.set_index('structural_cluster').at[c, 'verdict']]}" for c in partial))
          + ".") if partial else "",
         f"Borderline decisions ({BORDER_MARK}): " + E("; ".join(f"{r.structural_cluster} ({VERDICT_SHORT[r.verdict]})"
                                                                 for r in border.itertuples()) or "none") + "."],
        ["The rules are pre-specified (manifest params.verdict_rules) and applied by code; thresholds: background "
         f"P95 {pc(BG['p95'])}, mostly connected = largest linked group >= {MOSTLY_CONNECTED:.0%}, convergence needs "
         f">= {CONVERGENT_MIN_CARRIERS} carriers and q < {TREE_Q}.",
         "Insertion sites are not used (reference frame pending)."]) + vtable))
    if ctx["step20_fresh"]:
        sections.append(("insertion", "Supplementary: insertion sites (not used in the verdict; reference frame "
                                      "pending the user's choice)", fig_block(
            "insertion_sites_supp", "Insertion sites",
            ["For each multi-gain cluster: do its gain clades insert at the same place in the archaellin? "
             + E("; ".join(f"cluster {c}: {v['class']}" for c, v in sorted(ctx['ins_by_clade'].items(),
                                                                            key=lambda kv: int(kv[0])))) + ".",
             "If insertion sites were used (rule R5 with the site condition), these verdicts would change: "
             + E("; ".join(f"cluster {r.structural_cluster}: {VERDICT_SHORT[r.verdict]} -> "
                           f"{VERDICT_SHORT[r.verdict_if_insertion_sites_used]}" for r in va.itertuples()
                           if r.verdict_if_insertion_sites_used != r.verdict) or "none") + "."],
            ["The canonical frame was rebuilt from arlb1_unit.pdb; the user has not chosen the reference frame.",
             f"Positions in the variable part of the head are uncertain: the MSA and the pairwise mapping of step 20 "
             f"agree within 5 reference residues at every junction for {pc(ctx['ins_agree5'], 0)} of the domains "
             "(column max_abs_delta_all_junctions)."])))
    n_list = int(ctx["dist"].at["any", "n_in_cluster_file"])
    # 2026-12-02: the off-tree and partial-cluster sentences only when there are such proteins / clusters
    lim = [
        (f"{n_not_in} of the {n_list} cluster proteins are not on the tree "
         f"({rel(NOT_IN_DATA)}); their domains enter the sequence statistics but not the tree." if n_not_in else
         f"All {n_list} proteins of the cluster list are leaves of the tree, so the tree evidence covers every "
         "domain."),
        f"Partial clusters (>= 25% of members off the tree): {cl(partial)}." if partial else "",
        f"The tree is unrooted (midpoint root; {n_roots} roots tested) and parsimony depends on the gain:loss cost ratio; the "
        f"stability column gives the share of {n_settings} settings with one gain.",
        f"The clusters are {CLUSTER_METHOD_WORDING}: two clusters can be homologous, and the domains of one cluster "
        "need not share one origin.",
        "Only archaellins of at least 280 residues were inspected for domains; shorter ones count as 'no domain', "
        "unprocessed long ones as unknown.",
        "Absence of a profile link does not prove independent origin; the convergence verdict also needs the tree "
        "evidence.",
        "The insertion-site reference frame is pending the user's choice; insertion sites are not used in any "
        "verdict.",
        f"{ctx['n_cut_no_motility']} of the {len(ctx['dom_leaf'])} cut proteins on the tree have no motility "
        "criterion (FlaH locus, tandem archaellin or chemotaxis gene; tree_leaf_annotations.csv); nothing here "
        "assumes that the carriers are motility archaellins."]
    lim = [s for s in lim if s]
    # data points for the lab to check (steps 18/19; derived by data_caveats(), see manifest stats.data_caveats)
    CAV = ctx["CAV"]
    gene = [d for d in CAV["identical_between_clusters"] if d["same_gene"]]
    other = [d for d in CAV["identical_between_clusters"] if not d["same_gene"]]
    lab_check = []
    if gene:
        lab_check.append(
            f"{len(gene)} pair{s_(len(gene))} of clusters share a domain that is 100% identical and comes from the same "
            "gene of the same strain: " + "; ".join(
                f"clusters {d['cluster_a']} and {d['cluster_b']} ({d['domain_a']}, residues {d['span_a']}, and "
                f"{d['domain_b']}, residues {d['span_b']}; {d['organism_a']})" for d in gene)
            + ". The same domain may have been cut twice with different boundaries, or identical domains were put "
            "into different clusters. For the lab to check.")
    if other:
        lab_check.append(
            f"{len(other)} further pair{s_(len(other))} of domains from different clusters "
            f"{'is' if len(other) == 1 else 'are'} identical over the whole shorter domain but from different "
            "genomes: " + "; ".join(
                f"clusters {d['cluster_a']} and {d['cluster_b']} ({d['domain_a']}, residues {d['span_a']}, "
                f"{d['organism_a']}; {d['domain_b']}, residues {d['span_b']}, {d['organism_b']})" for d in other)
            + ". For the lab to check.")
    for d in CAV["structure_mismatches"]:
        lab_check.append(
            f"{d['domain']} (cluster {d['cluster']}): the model has {d['structure']} at residue {d['residue']} where "
            f"the protein has {d['protein']} (step 18 placed the domain by its residue numbers with this one "
            "mismatch).")
    for d in [d for d in CAV["stray_residue_models"] if d["at_edge"]]:
        lab_check.append(
            f"{d['domain']} (cluster {d['cluster']}): the model holds a stray residue "
            f"({', '.join(map(str, d['stray_residues']))}) apart from residues {d['rest'].replace(';', ', ')}. "
            "The domain span used "
            f"for identity (step 19) and for masking here is therefore {d['span']} instead of "
            f"{d['span_without_stray']}: it includes {d['extra_span_residues']} more residues that are not in the "
            "model.")
    inner = [d for d in CAV["stray_residue_models"] if not d["at_edge"]]
    if inner:
        lab_check.append(
            f"Single model residues between unmodelled stretches (span unchanged): " + "; ".join(
                f"{d['domain']} (cluster {d['cluster']}): residue {', '.join(map(str, d['stray_residues']))} "
                f"(the other model residues: {d['rest'].replace(';', ', ')})" for d in inner) + ".")
    nav ="".join(f"<a href='#{k}'>{E(t.split('(')[0].strip())}</a>" for k, t, _ in sections)
    css = """
:root{--bg:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;--rule:#e1e0d9;--card:#ffffff}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,-apple-system,
"Segoe UI",Arial,sans-serif}main{max-width:1180px;margin:0 auto;padding:24px 16px 64px}h1{font-size:26px;margin:0 0 4px}
h2{font-size:20px;margin:40px 0 8px;border-top:1px solid var(--rule);padding-top:20px}h3{font-size:16px;margin:16px 0 6px}
h4{font-size:14px;margin:8px 0 4px;color:var(--ink2)}.sub{color:var(--ink2);margin:0 0 16px}
.answer{background:var(--card);border:1px solid var(--rule);border-left:4px solid #2a78d6;padding:14px 18px;border-radius:6px}
.answer p{margin:6px 0}nav{display:flex;flex-wrap:wrap;gap:6px 14px;margin:14px 0 0;font-size:14px}nav a{color:#1c5cab}
dl.gl{display:grid;grid-template-columns:minmax(150px,240px) 1fr;gap:6px 16px}dl.gl dt{font-weight:600}dl.gl dd{margin:0}
figure{margin:12px 0;background:#fff;border:1px solid var(--rule);border-radius:6px;padding:8px}
figure img{width:100%;height:auto;display:block}figcaption{font-size:12.5px;color:var(--ink2);margin-top:8px}
.two{display:grid;grid-template-columns:1fr 1fr;gap:18px}@media(max-width:760px){.two{grid-template-columns:1fr}
dl.gl{grid-template-columns:1fr}}ul{padding-left:20px;margin:4px 0}li{margin:3px 0}
.tw{overflow-x:auto}table.vt{border-collapse:collapse;font-size:12.5px;width:100%;margin-top:14px}
table.vt th,table.vt td{border-bottom:1px solid var(--rule);padding:4px 6px;text-align:left;vertical-align:top}
table.vt th{position:sticky;top:0;background:var(--bg)}td.why{color:var(--ink2);min-width:260px}
.sw{display:inline-block;width:10px;height:10px;margin-right:6px;border-radius:2px;vertical-align:-1px}
.miss{color:#b00}footer{margin-top:40px;font-size:12.5px;color:var(--ink2)}code{font-size:12.5px}
"""
    run = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    body = [f"<main><h1>Cut-domain archaellins: founder effect or convergence?</h1>"
            f"<p class='sub'>Step 27 synthesis report · generated {run} by scripts/27_cut_domain_origin_synthesis.py "
            f"· every number below is read from the result tables by the script</p>",
            "<section class='answer'><h3>The answer</h3>" + "".join(f"<p>{s}</p>" for s in answer) + "</section>",
            f"<nav>{nav}<a href='#limits'>Limitations</a><a href='#methods'>Methods and files</a></nav>",
            "<h2 id='glossary'>Glossary</h2><dl class='gl'>"
            + "".join(f"<dt>{E(a)}</dt><dd>{E(b)}</dd>" for a, b in gloss) + "</dl>"]
    for k, t, content in sections:
        body.append(f"<h2 id='{k}'>{E(t)}</h2><div class='tw'>{content}</div>")
    body.append("<h2 id='limits'>Limitations</h2><ul>" + "".join(f"<li>{E(s)}</li>" for s in lim) + "</ul>"
                + ("<h3>Data points for the lab to check (steps 18 and 19)</h3><ul>"
                   + "".join(f"<li>{E(s)}</li>" for s in lab_check) + "</ul>" if lab_check else ""))
    rules = "".join(f"<li>{E(s)}</li>" for s in VERDICT_RULES["rules_in_order"])
    defs = "".join(f"<li><b>{E(k)}</b>: {E(v)}</li>" for k, v in VERDICT_RULES["definitions"].items())
    body.append(
        "<h2 id='methods'>Methods and files</h2><h3>Verdict rules (pre-specified, applied by code)</h3>"
        f"<ul>{defs}</ul><ol>{rules}</ol>"
        "<h3>Inputs</h3><ul><li>Step 26: cut_domain_tree_distribution.csv, cut_domain_gain_events.csv, "
        "cut_domain_origin_sensitivity.csv, cut_domain_interrupting_leaves.csv (parsimony: gain:loss 2:1, midpoint "
        "root, support < 0.70 collapsed).</li><li>Steps 18–21: cut_domain_nucleotides.csv, cut_domain_nt_pairs.csv "
        "(identity), cut_domain_profile_homology_pairs.csv (profile links); step 20 only for the supplementary "
        "figure.</li><li>Tree and alignment: results/tree/archaellin/archaellins_full.nwk, .midpoint.nwk, "
        "archaellins_full.afa.</li></ul><h3>Outputs</h3><ul>"
        + "".join(f"<li><code>{E(str(rel(OUT[k])))}</code></li>" for k in ("verdicts", "gch", "gcp", "cong", "mantel",
                                                                             "cross", "trait", "summary"))
        + "<li>Figures: <code>results/figures/Fig_cut_domain_origin_*.png/.svg/_legend.txt</code></li>"
        "<li>Record: <code>results/manifests/27_cut_domain_origin_synthesis.json</code> (sha256 of every input, "
        "parameters, rules, seed)</li></ul>")
    body.append(f"<footer>Insertion sites in the verdict: {'yes' if ctx['args'].use_insertion_sites else 'no'} · "
                f"step 20 run {E(ctx['m20']['run_utc'])} · seed {SEED}</footer></main>")
    page = ("<!doctype html><html lang='en'><head><meta charset='utf-8'/><meta name='viewport' "
            "content='width=device-width,initial-scale=1'/><title>Cut-domain origins</title>"
            f"<style>{css}</style></head><body>" + "".join(body) + "</body></html>")
    OUT["report"].parent.mkdir(parents=True, exist_ok=True)
    OUT["report"].write_text(page, encoding="utf-8")
    # check: every verdict count and the key numbers appear in the page
    for v in VERDICTS:
        assert f"{vcount[v]}" in page
    for s in (f"{T_['gains_main']} gains", pc(BG['p95'])):
        assert s in page, s
    # 2026-12-02: the cluster wording comes only from CLUSTER_METHOD_WORDING; no leftover text of the old list
    assert E(head_txt) in page and E(CLUSTER_METHOD_WORDING) in page
    if "foldseek" not in CLUSTER_METHOD_WORDING.lower():
        assert "foldseek" not in page.lower(), "the report names Foldseek although CLUSTER_METHOD_WORDING does not"
    if not partial:
        assert "Partial clusters" not in page and "partial clusters" not in page.lower()
    if not n_not_in:
        assert NOT_IN_DATA.name not in page and "off-tree" not in page.lower()
    for d in gene + other:
        assert f"clusters {d['cluster_a']} and {d['cluster_b']}" in page
    return {"path": str(rel(OUT["report"])), "bytes": OUT["report"].stat().st_size,
            "figures_embedded": sorted(pngs), "headline": head_txt, "lab_check_items": len(lab_check),
            "checks": "verdict counts, headline, wording constant, no Foldseek, no partial / off-tree text when none, "
                      "every identical-domain pair named"}


if __name__ == "__main__":
    main()
