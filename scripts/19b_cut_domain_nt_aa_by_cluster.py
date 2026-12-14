"""Step 19b: nucleotide vs amino-acid identity of the cut insertion domains, pairs coloured by structural cluster.

USER 2026-12-10: "I want a nt vs aa conservation plot (like you did before) but with the clusters annotated on these
dots to inspect how different these are from the rest." "Like before" = step 19's Figure 3
(results/figures/cut_domain_nt/Fig3_nt_vs_aa_identity): x = amino-acid identity, y = codon-guided nucleotide identity,
between-cluster pairs as grey hexagon density, within-cluster pairs as dots, y = x line. Here the clusters are the
"MMseqs2 -> Foldseek" clustering (config inputs.structure_clusterings_alternative.first_seq, read with
lib.cluster_list.load_clustering('first_seq'): 61 clusters, 389 of the lab's 430 cut domains), restricted to clusters
with at least MIN_MEMBERS = 4 domains (23 clusters, 324 domains). Nothing is re-aligned: every identity is read from
step 19's pairs table, and step 19 is not changed.

Inputs (read only)
  results/tables/cut_domain_nt_pairs.csv          step 19: all 92,235 pairs of the 430 domains (aa_identity,
                                                   nt_identity_codon, aa_coverage_shorter, low_overlap, ...)
  results/tables/cut_domain_nucleotides.csv       step 18: species / organism / phylum per domain_id (hover text)
  results/tables/structural_cluster_colours_first_seq_ge4.csv
                                                   THE colour source of the 23 clusters (written by the cluster-tree
                                                   step; columns cluster, n_members, colour_hex, ...). This step stops
                                                   if it is missing; it never invents colours. For development only,
                                                   --dev-colours PATH reads a provisional table instead and then writes
                                                   every output to data/interim/19b_dev/out/ (never to results/, no
                                                   step manifest).
  config inputs.structure_clusterings_alternative.first_seq (input/first_seq.xlsx) and the lab list (loader check)
  results/manifests/19_cut_domain_nt_similarity.json   provenance of the pairs table (checksummed only)

Pair classes (each unordered pair of the 430 domains once; the pairs table holds i < j)
  within_ge4          both domains in the same first_seq cluster with >= 4 domains -> coloured by that cluster
  everything else = "the rest" (BACKGROUND, grey density), reported separately as
    within_small      both in the same first_seq cluster with < 4 domains
    between_clusters  both in first_seq, different clusters
    not_in_first_seq  at least one domain is not in the first_seq clustering (41 lab domains)
  Pairs plotted, exactly as step 19's Figure 3: every pair with a finite aa_identity AND nt_identity_codon. Pairs whose
  alignment has no overlap (identity undefined, NaN) are not plotted and enter no statistic (counted per class). Pairs
  with a short overlap (low_overlap: overlap < 50% of the shorter domain) ARE plotted and used, as in Figure 3
  (counted per class and per cluster, column n_pairs_low_overlap).

Background trend (descriptive; how a cluster differs from the rest at the same amino-acid identity)
  Fitted over the background pairs WITH ADEQUATE OVERLAP only (low_overlap False, i.e. the overlap holds >= 50% of the
  shorter domain; step 19's threshold). Reason (found on the first run, 2026-12-10): below 12% and above 50% amino-acid
  identity most background pairs are short-overlap pairs (99% of the pairs below 10%, 87% between 50 and 60%; e.g.
  100% amino-acid identity over a few residues), so a trend over all pairs zig-zags there and drops to 67% nucleotide
  identity at 100% amino-acid identity. Those pairs are still plotted and summarised, as in Figure 3.
  aa identity is cut into bins of TREND_BIN_WIDTH (0.025) from 0 to 1 (the last bin includes 1); going from low to
  high aa, consecutive bins are merged until a merged bin holds >= TREND_MIN_PAIRS (25) fitted pairs (a remainder at
  the top with fewer pairs is merged into the last merged bin). In each merged bin: the median aa identity (x), and the
  median, 5th and 95th percentile (numpy linear interpolation) of nt_identity_codon. The trend at any aa identity =
  linear interpolation between the bins' (x, value) points (np.interp; constant beyond the first and the last point,
  i.e. below 12% / above 96% aa identity; the lines are drawn over the bins' range only). Per pair: residual =
  nt_identity_codon - median trend(aa_identity); above_p95 = nt > the 95th-percentile curve; below_p05 = nt < the
  5th-percentile curve. The fitted pairs therefore have a median residual near 0 and about 5% of pairs above / below
  the curves (checked: |median| <= 0.01, shares 3-7%; the step stops otherwise). The 'background' row of the table is
  over ALL plotted background pairs (as the figure), so its shares are a little above 5%.

Outputs
  results/tables/cut_domain_nt_aa_by_cluster_first_seq_ge4.csv  one row per cluster (cluster number order) + one
      'background' row (columns in docs/RESULT_TABLES.md); quantiles = numpy percentile, linear interpolation
  results/figures/cut_domain_nt/Fig_nt_vs_aa_by_cluster_first_seq_ge4.{svg,png}         A: overview
  results/figures/cut_domain_nt/Fig_nt_vs_aa_by_cluster_first_seq_ge4_panels.{svg,png}  B: one panel per cluster
      (two files so that each fits an A4 page legibly), + Fig_nt_vs_aa_by_cluster_first_seq_ge4_legend.txt (A and B)
  results/figures/cut_domain_nt/Fig_nt_vs_aa_by_cluster_first_seq_ge4.html  interactive (plotly.js embedded, works
      offline): background = 1% x 1% heat map of pair counts; cluster pairs as points (hover: both domain IDs,
      species and phylum, cluster, identities, coverage); click a legend entry to hide / show a cluster
  results/manifests/19b_cut_domain_nt_aa_by_cluster.json

Checks (the step stops on failure): 23 clusters / 324 domains (n >= 4), every first_seq member in the pairs table; the
pairs table holds each unordered pair once and all C(430, 2); the classes partition the pairs; the colour table has
exactly the 23 clusters with the loader's n_members, valid and unique hex colours; every cluster's markers in the SVGs
and the HTML have the colour table's hex, in the expected number; the summary numbers of several clusters and of the
background recomputed independently (plain Python, pair look-up by member combinations); the table reads back
unchanged; figure page and pixel sizes (lib.figure_kit).
Deterministic: no random numbers; figure metadata without dates; fixed SVG hash salt and plotly div id.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FuncFormatter, MultipleLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, RESULTS, ROOT, get_logger, load_config, read_csv_table, write_csv,  # noqa: E402
                        write_step_manifest)
from lib.cluster_list import load_clustering  # noqa: E402
from lib.figure_kit import (MM, Font, draw_labels, place_labels, save_outputs, setup_matplotlib,  # noqa: E402
                            svg_use_colours, verify_outputs)

STEP = "19b_cut_domain_nt_aa_by_cluster"

# --------------------------------------------------------------------------- #
# Parameters
# --------------------------------------------------------------------------- #
CLUSTERING = "first_seq"
MIN_MEMBERS = 4                      # USER 2026-12-10: clusters with >= 4 domains
EXPECTED_N_CLUSTERS, EXPECTED_N_DOMAINS = 23, 324
EXPECTED_N_LAB_DOMAINS = 430
TREND_BIN_WIDTH = 0.025              # base bin width of the background trend (fraction identity)
TREND_MIN_PAIRS = 25                 # background pairs per merged bin
UPPER_Q, LOWER_Q = 95.0, 5.0         # percentile curves of the background
N_INDEPENDENT_CHECK = 5              # clusters re-computed independently (largest, smallest and evenly in between)
HTML_BIN = 1.0                       # % bin of the interactive background heat map
HTML_DIV_ID = "nt_vs_aa_by_cluster_first_seq_ge4"

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
IN_PAIRS = RESULTS / "tables" / "cut_domain_nt_pairs.csv"
IN_NUC = RESULTS / "tables" / "cut_domain_nucleotides.csv"
IN_COLOURS = RESULTS / "tables" / "structural_cluster_colours_first_seq_ge4.csv"
IN_MANIFEST19 = RESULTS / "manifests" / "19_cut_domain_nt_similarity.json"
OUT_TABLE = RESULTS / "tables" / "cut_domain_nt_aa_by_cluster_first_seq_ge4.csv"
OUT_FIG_DIR = RESULTS / "figures" / "cut_domain_nt"
FIG_BASE = "Fig_nt_vs_aa_by_cluster_first_seq_ge4"
DEV_DIR = INTERIM / "19b_dev"

# --------------------------------------------------------------------------- #
# Figure style (step 19's Figure 3)
# --------------------------------------------------------------------------- #
PT_TICK, PT_LABEL, PT_NOTE = 8, 9, 8
PT_SMALL = 6.5                        # small-multiple ticks and titles
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"
AXIS_PT, REF_PT, TREND_PT = 0.6, 0.8, 0.8
SEQ_GRAY = ["#e8e7e2", "#c3c2b7", "#a3a29a", "#8a8a85", "#6b6a66", "#52514e", "#2f2e2c"]   # step 19 Figure 3
SEQ_GRAY_LIGHT = ["#f3f2ee", "#e3e2dc", "#d0cfc7", "#bdbcb3", "#a8a79f"]                   # panels B (lighter)
YX_STYLE = (0, (4, 2.5))              # dashed y = x (as Figure 3)
P_STYLE = (0, (1, 1.6))               # dotted percentile curves
PCT = FuncFormatter(lambda v, _: f"{v:.0f}")
HEX_RE = re.compile(r"^#[0-9a-fA-F]{6}$")


# =========================================================================== #
# Data
# =========================================================================== #
def to_bool(s: pd.Series) -> np.ndarray:
    bad = sorted(set(s) - {"True", "False"})
    if bad:
        raise SystemExit(f"unexpected boolean values {bad[:5]}")
    return (s == "True").to_numpy()


def load_colours(path: Path, clusters: list[dict], log) -> tuple[dict, dict]:
    """{cluster: '#RRGGBB'} of the clusters with >= MIN_MEMBERS from the colour table; stops on any mismatch."""
    if not path.is_file():
        raise SystemExit(f"colour table missing: {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}. "
                         "It is written by the cluster-tree step (one colour per first_seq cluster with >= 4 domains); "
                         "this step does not create colours. Re-run when the table exists.")
    df = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    need = ["cluster", "n_members", "colour_hex"]
    miss = [c for c in need if c not in df.columns]
    if miss:
        raise SystemExit(f"{path.name}: columns {miss} missing (found {list(df.columns)})")
    # optional identity columns of the table: must name this clustering and cut-off when present
    if "clustering" in df.columns and set(df["clustering"]) != {CLUSTERING}:
        raise SystemExit(f"{path.name}: clustering {sorted(set(df['clustering']))}, expected {CLUSTERING}")
    if "min_cluster_size" in df.columns and set(df["min_cluster_size"]) != {str(MIN_MEMBERS)}:
        raise SystemExit(f"{path.name}: min_cluster_size {sorted(set(df['min_cluster_size']))}, expected {MIN_MEMBERS}")
    df = df[df["colour_hex"].str.strip() != ""].copy()
    df["cluster_i"] = df["cluster"].astype(int)
    df["n_i"] = df["n_members"].astype(int)
    want = {c["cluster"]: c["n_members"] for c in clusters}
    sel = df[df["cluster_i"].isin(want)]
    problems = []
    if sorted(sel["cluster_i"]) != sorted(want):
        problems.append(f"clusters in the table {sorted(sel['cluster_i'])} != expected {sorted(want)}")
    extra = df[~df["cluster_i"].isin(want)]
    for _, r in sel.iterrows():
        if r["n_i"] != want[r["cluster_i"]]:
            problems.append(f"cluster {r['cluster_i']}: n_members {r['n_i']} in the colour table, "
                            f"{want[r['cluster_i']]} in the clustering")
        if not HEX_RE.match(r["colour_hex"].strip()):
            problems.append(f"cluster {r['cluster_i']}: colour {r['colour_hex']!r} is not #RRGGBB")
    hexes = [h.strip().upper() for h in sel["colour_hex"]]
    dup = [h for h, n in Counter(hexes).items() if n > 1]
    if dup:
        problems.append(f"colours used by more than one cluster: {dup}")
    if problems:
        raise SystemExit(f"colour table {path.name} check failed:\n  " + "\n  ".join(problems))
    colours = {int(r["cluster_i"]): r["colour_hex"].strip().upper() for _, r in sel.iterrows()}
    facts = {"file": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path),
             "columns": list(df.columns[:-2]), "n_rows_with_colour": int(len(df)),
             "n_rows_used": int(len(sel)), "n_rows_ignored_other_clusters": int(len(extra)),
             "colours": {str(k): v for k, v in sorted(colours.items())}}
    log.info("colours: %d clusters from %s", len(colours), path.name)
    return colours, facts


def _oklab(hx: str) -> np.ndarray:
    """sRGB hex -> OKLab (Ottosson 2020), as the dataviz validator; distances x 100 = its Delta E."""
    rgb = np.array([int(hx[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    lin = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    m1 = np.array([[0.4122214708, 0.5363325363, 0.0514459929], [0.2119034982, 0.6806995451, 0.1073969566],
                   [0.0883024619, 0.2817188376, 0.6299787005]])
    m2 = np.array([[0.2104542553, 0.7936177850, -0.0040720468], [1.9779984951, -2.4285922050, 0.4505937099],
                   [0.0259040371, 0.7827717662, -0.8086757660]])
    return m2 @ np.cbrt(m1 @ lin)


def colour_separation(colours: dict) -> dict:
    """Descriptive record of the colour table (the colours are given, not chosen here): normal-vision OKLab Delta E
    (x 100) of every pair of cluster colours and of each colour against the grey background ramp."""
    ks = sorted(colours)
    lab = {k: _oklab(colours[k]) for k in ks}
    pairs = sorted(((float(np.linalg.norm(lab[a] - lab[b]) * 100), a, b) for a, b in combinations(ks, 2)))
    greys = SEQ_GRAY + SEQ_GRAY_LIGHT
    to_grey = {k: min(float(np.linalg.norm(lab[k] - _oklab(g)) * 100) for g in greys) for k in ks}
    return {"n_pairs": len(pairs), "n_pairs_deltaE_below_15": sum(d < 15 for d, _, _ in pairs),
            "n_pairs_deltaE_below_8": sum(d < 8 for d, _, _ in pairs),
            "closest_pairs": [{"clusters": [a, b], "colours": [colours[a], colours[b]], "deltaE": round(d, 1)}
                              for d, a, b in pairs[:8]],
            "min_deltaE_to_background_greys": {str(k): round(v, 1) for k, v in sorted(to_grey.items(),
                                                                                       key=lambda kv: kv[1])[:5]},
            "note": "the colours come from the colour table and are not changed here; direct labels (cluster "
                    "numbers at the medians), the small multiples and the HTML hover carry identity"}


def load_data(cfg, log):
    cl = load_clustering(CLUSTERING, cfg)
    big = [c for c in cl.clusters if c["n_members"] >= MIN_MEMBERS]
    n_dom = sum(c["n_members"] for c in big)
    if len(big) != EXPECTED_N_CLUSTERS or n_dom != EXPECTED_N_DOMAINS:
        raise SystemExit(f"{CLUSTERING}: {len(big)} clusters / {n_dom} domains with >= {MIN_MEMBERS} members; "
                         f"expected {EXPECTED_N_CLUSTERS} / {EXPECTED_N_DOMAINS}")
    pairs = read_csv_table(IN_PAIRS)
    ids = sorted(set(pairs["domain_id_1"]) | set(pairs["domain_id_2"]))
    if len(ids) != EXPECTED_N_LAB_DOMAINS:
        raise SystemExit(f"pairs table: {len(ids)} domains, expected {EXPECTED_N_LAB_DOMAINS}")
    key = [frozenset((a.lower(), b.lower())) for a, b in zip(pairs["domain_id_1"], pairs["domain_id_2"])]
    n_exp = EXPECTED_N_LAB_DOMAINS * (EXPECTED_N_LAB_DOMAINS - 1) // 2
    if len(set(key)) != len(key) or len(key) != n_exp or any(len(k) != 2 for k in key):
        raise SystemExit(f"pairs table: {len(key)} rows, {len(set(key))} distinct unordered pairs, expected {n_exp} "
                         "(each pair once, no self pairs)")
    low_ids = {i.lower() for i in ids}
    missing = [m for m in cl.members if m.lower() not in low_ids]
    if missing:
        raise SystemExit(f"{len(missing)} {CLUSTERING} members not in the pairs table: {missing[:5]}")
    nuc = read_csv_table(IN_NUC)
    log.info("pairs %d, domains %d, %s: %d clusters (%d with >= %d, %d domains)", len(pairs), len(ids), CLUSTERING,
             len(cl.clusters), len(big), MIN_MEMBERS, n_dom)
    return cl, big, pairs, nuc


def classify(pairs: pd.DataFrame, cl, big_ids: set) -> pd.DataFrame:
    c1 = pairs["domain_id_1"].str.lower().map(cl.cluster_of)
    c2 = pairs["domain_id_2"].str.lower().map(cl.cluster_of)
    both = c1.notna() & c2.notna()
    same = both & (c1 == c2)
    big = same & c1.isin(big_ids)
    cls = np.where(big, "within_ge4", np.where(same, "within_small",
                                               np.where(both, "between_clusters", "not_in_first_seq")))
    out = pd.DataFrame({
        "domain_id_1": pairs["domain_id_1"], "domain_id_2": pairs["domain_id_2"],
        "fs_cluster_1": c1, "fs_cluster_2": c2, "pair_class": cls,
        "cluster": np.where(big, c1, np.nan),
        "aa": pd.to_numeric(pairs["aa_identity"].replace("", np.nan)).to_numpy(float),
        "nt": pd.to_numeric(pairs["nt_identity_codon"].replace("", np.nan)).to_numpy(float),
        "cov": pd.to_numeric(pairs["aa_coverage_shorter"].replace("", np.nan)).to_numpy(float),
        "low_overlap": to_bool(pairs["low_overlap"]),
        "lab_same_cluster": to_bool(pairs["same_cluster"]),
    })
    out["finite"] = np.isfinite(out["aa"]) & np.isfinite(out["nt"])
    out["background"] = out["pair_class"] != "within_ge4"
    return out


# =========================================================================== #
# Background trend
# =========================================================================== #
def background_trend(x: np.ndarray, y: np.ndarray) -> dict:
    """Merged-bin medians / percentiles of y over x (see the module text)."""
    nb = int(round(1.0 / TREND_BIN_WIDTH))
    idx = np.minimum((x / TREND_BIN_WIDTH).astype(int), nb - 1)          # last bin includes 1.0
    counts = np.bincount(idx, minlength=nb)
    groups, cur, n = [], [], 0
    for b in range(nb):
        cur.append(b)
        n += counts[b]
        if n >= TREND_MIN_PAIRS:
            groups.append(cur)
            cur, n = [], 0
    if cur:
        if n and groups:
            groups[-1] += cur
        elif n:
            groups.append(cur)
    bins = []
    for g in groups:
        m = np.isin(idx, g)
        if not m.any():
            continue
        bins.append({"aa_from": g[0] * TREND_BIN_WIDTH, "aa_to": (g[-1] + 1) * TREND_BIN_WIDTH,
                     "n_pairs": int(m.sum()), "x": float(np.median(x[m])), "median": float(np.median(y[m])),
                     "p_low": float(np.percentile(y[m], LOWER_Q)), "p_high": float(np.percentile(y[m], UPPER_Q))})
    xs = np.array([b["x"] for b in bins])
    if not (np.diff(xs) > 0).all():
        raise SystemExit("background trend: bin x positions not strictly increasing")
    if sum(b["n_pairs"] for b in bins) != x.size or min(b["n_pairs"] for b in bins) < TREND_MIN_PAIRS:
        raise SystemExit("background trend: bins do not cover the background or hold too few pairs")
    return {"bins": bins, "x": xs, "median": np.array([b["median"] for b in bins]),
            "p_low": np.array([b["p_low"] for b in bins]), "p_high": np.array([b["p_high"] for b in bins])}


def trend_at(tr: dict, what: str, x: np.ndarray) -> np.ndarray:
    return np.interp(x, tr["x"], tr[what])


# =========================================================================== #
# Summary table
# =========================================================================== #
def q(v, p):
    return float(np.percentile(v, p)) if len(v) else float("nan")


def summarise(sub: pd.DataFrame, tr: dict) -> dict:
    f = sub[sub["finite"]]
    aa, nt = f["aa"].to_numpy(), f["nt"].to_numpy()
    res = nt - trend_at(tr, "median", aa)
    above = nt > trend_at(tr, "p_high", aa)
    below = nt < trend_at(tr, "p_low", aa)
    doms = set(f["domain_id_1"]) | set(f["domain_id_2"])
    return {"n_domains_with_pairs": len(doms), "n_pairs": int(len(f)),
            "n_pairs_no_overlap": int((~sub["finite"]).sum()), "n_pairs_low_overlap": int(f["low_overlap"].sum()),
            "aa_identity_median": q(aa, 50), "aa_identity_q1": q(aa, 25), "aa_identity_q3": q(aa, 75),
            "nt_identity_codon_median": q(nt, 50), "nt_identity_codon_q1": q(nt, 25), "nt_identity_codon_q3": q(nt, 75),
            "nt_minus_aa_median": q(nt - aa, 50),
            "residual_median": q(res, 50), "residual_q1": q(res, 25), "residual_q3": q(res, 75),
            "n_pairs_above_background_p95": int(above.sum()),
            "share_above_background_p95": float(above.mean()) if len(f) else float("nan"),
            "n_pairs_below_background_p05": int(below.sum()),
            "share_below_background_p05": float(below.mean()) if len(f) else float("nan")}


TABLE_COLS = ["clustering", "cluster", "colour_hex", "n_members", "n_domains_with_pairs", "n_pairs",
              "n_pairs_no_overlap", "n_pairs_low_overlap", "aa_identity_median", "aa_identity_q1", "aa_identity_q3",
              "nt_identity_codon_median", "nt_identity_codon_q1", "nt_identity_codon_q3", "nt_minus_aa_median",
              "residual_median", "residual_q1", "residual_q3", "n_pairs_above_background_p95",
              "share_above_background_p95", "n_pairs_below_background_p05", "share_below_background_p05"]


def fmt(v) -> str:
    if isinstance(v, str):
        return v
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return ""
    return f"{v:.6f}"


def independent_check(table: pd.DataFrame, pairs: pd.DataFrame, cl, big: list[dict], tr: dict, log) -> dict:
    """Re-compute n_pairs, n_domains_with_pairs, the aa / nt / nt-aa medians and the shares of several clusters from
    the RAW pairs table by member combinations (plain Python statistics), and compare with the written table."""
    look = {}
    for a, b, x, y in zip(pairs["domain_id_1"], pairs["domain_id_2"], pairs["aa_identity"], pairs["nt_identity_codon"]):
        look[frozenset((a.lower(), b.lower()))] = (float(x) if x else float("nan"), float(y) if y else float("nan"))
    k = len(big)
    pick = sorted({round(i * (k - 1) / (N_INDEPENDENT_CHECK - 1)) for i in range(N_INDEPENDENT_CHECK)})
    rows = {r["cluster"]: r for _, r in table.iterrows()}
    out = {}
    for i in pick:
        c = big[i]
        vals = [look[frozenset((a.lower(), b.lower()))] for a, b in combinations(c["members"], 2)]
        if len(vals) != c["n_members"] * (c["n_members"] - 1) // 2:
            raise SystemExit(f"independent check: cluster {c['cluster']} pairs missing")
        fin = [(x, y) for x, y, in vals if math.isfinite(x) and math.isfinite(y)]
        doms = {m.lower() for a, b in combinations(c["members"], 2)
                if all(map(math.isfinite, look[frozenset((a.lower(), b.lower()))])) for m in (a, b)}
        aa_med = statistics.median(x for x, _ in fin)
        nt_med = statistics.median(y for _, y in fin)
        d_med = statistics.median(y - x for x, y in fin)
        hi = [y > float(np.interp(x, tr["x"], tr["p_high"])) for x, y in fin]
        r = rows[str(c["cluster"])]
        got = {"n_pairs": len(fin), "n_domains_with_pairs": len(doms), "aa_identity_median": aa_med,
               "nt_identity_codon_median": nt_med, "nt_minus_aa_median": d_med,
               "share_above_background_p95": sum(hi) / len(fin)}
        for col, v in got.items():
            w = float(r[col])
            if abs(w - v) > 1.5e-6:
                raise SystemExit(f"independent check: cluster {c['cluster']} {col}: table {w}, recomputed {v}")
        out[str(c["cluster"])] = {kk: (round(v, 6) if isinstance(v, float) else v) for kk, v in got.items()}
    log.info("independent check passed for clusters %s", list(out))
    return out


# =========================================================================== #
# Figures
# =========================================================================== #
def mm_axes(fig, W, H, left, bottom, width, height):
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


def style_axes(ax, size=PT_TICK):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(AXIS_PT)
        ax.spines[side].set_color(INK2)
    ax.tick_params(axis="both", which="major", direction="out", length=3.0, width=AXIS_PT, color=INK2,
                   labelsize=size, labelcolor=INK, pad=2.0)
    ax.tick_params(axis="both", which="minor", direction="out", length=1.6, width=AXIS_PT, color=INK2)


def unit_axes(ax, major=20, minor=10):
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(MultipleLocator(major))
        a.set_minor_locator(MultipleLocator(minor))
        a.set_major_formatter(PCT)


def cmap_of(colors, name):
    return LinearSegmentedColormap.from_list(name, colors, N=256)


def draw_reference(ax, tr, lw_scale=1.0):
    xs = tr["x"] * 100                                   # drawn over the fitted range only (no extrapolation)
    ax.plot([0, 100], [0, 100], color=INK2, linewidth=REF_PT * lw_scale, linestyle=YX_STYLE, zorder=2)
    ax.plot(xs, trend_at(tr, "median", xs / 100) * 100, color=INK, linewidth=TREND_PT * lw_scale,
            solid_capstyle="butt", zorder=2.5)
    ax.plot(xs, trend_at(tr, "p_high", xs / 100) * 100, color=INK, linewidth=0.7 * lw_scale, linestyle=P_STYLE,
            zorder=2.5)


def fig_overview(df, big, colours, tr, summ, font, W):
    """A: background density + within-cluster pairs coloured by cluster, median labels."""
    S, L, Bm, T = 125.0, 20.0, 16.0, 5.0
    H = Bm + S + T
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    ax = mm_axes(fig, W, H, L, Bm, S, S)
    style_axes(ax)
    bg = df[df["background"] & df["finite"]]
    hb = ax.hexbin(bg["aa"] * 100, bg["nt"] * 100, gridsize=60, extent=(0, 100, 0, 100), mincnt=1, norm=LogNorm(),
                   cmap=cmap_of(SEQ_GRAY, "seq_gray"), linewidths=0, zorder=1, rasterized=True)
    draw_reference(ax, tr)
    n_markers = Counter()
    # largest cluster first (underneath), smallest on top
    for c in sorted(big, key=lambda c: (-c["n_members"], c["cluster"])):
        sub = df[(df["cluster"] == c["cluster"]) & df["finite"]]
        ax.scatter(sub["aa"] * 100, sub["nt"] * 100, s=5, color=colours[c["cluster"]], alpha=0.8,
                   edgecolors="white", linewidths=0.2, zorder=3)
        n_markers[colours[c["cluster"]]] += len(sub)
    unit_axes(ax)
    ax.set_xlabel("Amino-acid identity (%)", fontsize=PT_LABEL, color=INK, labelpad=3)
    ax.set_ylabel("Codon-guided nucleotide identity (%)", fontsize=PT_LABEL, color=INK, labelpad=4)

    # medians (filled, dark ring) and their labels (lib.figure_kit.place_labels on a pt grid, y down)
    Wpt, Hpt = W * MM, H * MM
    ov = fig.add_axes((0, 0, 1, 1))
    ov.set_xlim(0, Wpt)
    ov.set_ylim(Hpt, 0)
    ov.set_axis_off()
    ov.set_zorder(10)

    def to_pt(x, y):          # identity (%) -> page pt (y down)
        return (L + x / 100 * S) * MM, Hpt - (Bm + y / 100 * S) * MM

    occ_hard = np.ones((int(Hpt) + 3, int(Wpt) + 3), bool)
    x0p, y1p = to_pt(0, 0)
    x1p, y0p = to_pt(100, 100)
    occ_hard[int(y0p) + 2:int(y1p) - 2, int(x0p) + 2:int(x1p) - 2] = False      # labels inside the plot only
    occ_soft = np.zeros(occ_hard.shape, float)
    fin = df[(df["pair_class"] == "within_ge4") & df["finite"]]
    for x, y in zip(fin["aa"] * 100, fin["nt"] * 100):
        px, py = to_pt(x, y)
        occ_soft[max(int(py) - 1, 0):int(py) + 2, max(int(px) - 1, 0):int(px) + 2] += 1.0
    # the reference lines are soft too (a label may cross them, but preferably not)
    for xs in np.linspace(0, 100, 400):
        for ys in (xs, trend_at(tr, "median", np.array([xs / 100]))[0] * 100):
            px, py = to_pt(xs, ys)
            occ_soft[int(py) - 1:int(py) + 2, int(px) - 1:int(px) + 2] += 3.0
    R_MED = 2.6                                                                   # median marker radius (pt)
    items = []
    for c in big:
        r = summ[c["cluster"]]
        px, py = to_pt(r["aa_identity_median"] * 100, r["nt_identity_codon_median"] * 100)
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
        n_markers[colours[it["cluster"]]] += 1
    draw_labels(ov, labels, PT_NOTE)

    # right: key, cluster key, colour bar
    kx = L + S + 7.0
    top = Bm + S
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=3.2, markerfacecolor=INK2,
                      markeredgecolor="white", markeredgewidth=0.2,
                      label=f"Pair in the same cluster\n(colour = cluster; n = {len(fin):,})"),
               Line2D([], [], marker="o", linestyle="none", markersize=2 * R_MED, markerfacecolor=INK2,
                      markeredgecolor=INK, markeredgewidth=0.6, label="Cluster median\n(label = cluster number)"),
               Patch(facecolor=SEQ_GRAY[3], edgecolor="none", label=f"All other pairs (n = {len(bg):,}),\ndensity"),
               Line2D([], [], color=INK, linewidth=TREND_PT, label="Median of other pairs*"),
               Line2D([], [], color=INK, linewidth=0.7, linestyle=P_STYLE, label="95th percentile of other pairs*"),
               Line2D([], [], color=INK2, linewidth=REF_PT, linestyle=YX_STYLE, label="y = x")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(kx / W, top / H), frameon=False,
                     fontsize=PT_NOTE, handlelength=1.8, borderaxespad=0, labelspacing=0.75, handletextpad=0.6)
    for t in leg.get_texts():
        t.set_color(INK)
    # cluster key: 2 columns, swatch + "N  (n)"
    ky0 = top - 45.0
    fig.text(kx / W, ky0 / H, "Cluster (domains)", ha="left", va="bottom", fontsize=PT_NOTE, color=INK,
             fontweight="bold")
    kov = fig.add_axes((0, 0, 1, 1))
    kov.set_xlim(0, W)
    kov.set_ylim(0, H)
    kov.set_axis_off()
    kov.set_zorder(9)
    nrow = math.ceil(len(big) / 3)
    row_mm, col_mm = 3.9, 18.5
    for k, c in enumerate(big):
        col, row = divmod(k, nrow)
        x, y = kx + col * col_mm, ky0 - 2.8 - row * row_mm
        kov.scatter([x + 1.2], [y], s=16, color=colours[c["cluster"]], edgecolors="white", linewidths=0.3)
        n_markers[colours[c["cluster"]]] += 1
        kov.text(x + 3.4, y, f"{c['cluster']}", ha="left", va="center", fontsize=PT_NOTE, color=INK)
        kov.text(x + 14.5, y, f"({c['n_members']})", ha="right", va="center", fontsize=PT_NOTE, color=INK2)
    cb_h = 30.0
    fig.text(kx / W, (Bm + cb_h + 9.0) / H, "* over the other pairs whose overlap\n   covers ≥ 50% of the shorter domain",
             ha="left", va="bottom", fontsize=PT_NOTE - 1, color=INK2, linespacing=1.15)
    cax = mm_axes(fig, W, H, kx, Bm, 3.5, cb_h)
    cb = fig.colorbar(hb, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(labelsize=PT_TICK, width=AXIS_PT, length=2.5, color=INK2, labelcolor=INK, which="both")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cb.set_label("Other pairs per hexagon", fontsize=PT_NOTE, color=INK, labelpad=4)
    fig.text(0.0, (H - 0.5) / H, "A", ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    lab_facts = [{"cluster": lb["cluster"], "leader": bool(lb["leader"]), "crossings": int(lb["crossings"])}
                 for lb in labels]
    return fig, H, n_markers, lab_facts


def fig_panels(df, big, colours, tr, summ, font, W):
    """B: one panel per cluster (cluster number order = size order), background of all other pairs."""
    ncol = 5
    nrow = math.ceil((len(big) + 2) / ncol)        # +2 slots: key and colour bar
    L, R, Bm, Tm = 17.0, 3.0, 13.0, 4.0
    pitch_x = (W - L - R) / ncol
    S = pitch_x - 6.0
    title_mm = 9.0
    pitch_y = title_mm + S + 5.0
    H = Bm + Tm + nrow * pitch_y - 5.0
    fig = plt.figure(figsize=(W / 25.4, H / 25.4), facecolor="white")
    bg = df[df["background"] & df["finite"]]
    norm = LogNorm(vmin=1, vmax=None)
    cm = cmap_of(SEQ_GRAY_LIGHT, "seq_gray_light")
    n_markers = Counter()
    hb_last = None
    # one shared density for every panel (same hexagons, same scale)
    counts_max = None
    axes = {}
    for k, c in enumerate(big):
        row, col = divmod(k, ncol)
        left = L + col * pitch_x
        bottom = H - Tm - title_mm - S - row * pitch_y
        ax = mm_axes(fig, W, H, left, bottom, S, S)
        axes[c["cluster"]] = (ax, row, col)
        style_axes(ax, PT_SMALL)
        hb = ax.hexbin(bg["aa"] * 100, bg["nt"] * 100, gridsize=40, extent=(0, 100, 0, 100), mincnt=1, norm=norm,
                       cmap=cm, linewidths=0, zorder=1, rasterized=True)
        if counts_max is None:
            counts_max = float(np.max(hb.get_array()))
            norm.vmax = counts_max
        hb_last = hb
        draw_reference(ax, tr, 0.75)
        sub = df[(df["cluster"] == c["cluster"]) & df["finite"]]
        col_hex = colours[c["cluster"]]
        ax.scatter(sub["aa"] * 100, sub["nt"] * 100, s=7, color=col_hex, alpha=0.9, edgecolors="white",
                   linewidths=0.15, zorder=3)
        r = summ[c["cluster"]]
        ax.scatter([r["aa_identity_median"] * 100], [r["nt_identity_codon_median"] * 100], s=28, color=col_hex,
                   edgecolors=INK, linewidths=0.6, zorder=5)
        n_markers[col_hex] += len(sub) + 1
        unit_axes(ax, 50, 10)
        ax.tick_params(axis="both", which="major", length=2.2)
        ax.tick_params(axis="both", which="minor", length=1.2)
        below_free = (k + ncol) >= len(big)            # nothing under this panel -> x tick labels
        if not below_free:
            ax.tick_params(axis="x", labelbottom=False)
        if col != 0:
            ax.tick_params(axis="y", labelleft=False)
        t1 = f"Cluster {c['cluster']}"
        t2 = f"{c['n_members']} domains · {r['n_pairs']:,} pairs"
        t3 = (f"median aa {r['aa_identity_median'] * 100:.0f}% / nt {r['nt_identity_codon_median'] * 100:.0f}%")
        for t, w in ((t1, "bold"), (t2, "normal"), (t3, "normal")):
            if font.width(t, PT_SMALL, w) > pitch_x * MM - 4:
                raise SystemExit(f"panel title too wide: {t!r}")
        ytop = bottom + S + title_mm
        fig.text(left / W, (ytop - 0.6) / H, t1, ha="left", va="top", fontsize=PT_SMALL + 0.5, fontweight="bold",
                 color=INK)
        fig.text(left / W, (ytop - 3.5) / H, t2, ha="left", va="top", fontsize=PT_SMALL, color=INK)
        fig.text(left / W, (ytop - 6.2) / H, t3, ha="left", va="top", fontsize=PT_SMALL, color=INK2)
    # shared axis titles
    fig.text((L + (W - L - R) / 2) / W, 3.0 / H, "Amino-acid identity (%)", ha="center", va="bottom",
             fontsize=PT_LABEL, color=INK)
    fig.text(3.0 / W, (Bm + (H - Bm - Tm) / 2) / H, "Codon-guided nucleotide identity (%)", ha="left", va="center",
             rotation=90, fontsize=PT_LABEL, color=INK)
    # key in the free slots of the last row
    k0 = len(big)
    row, col = divmod(k0, ncol)
    left = L + col * pitch_x + 2.0
    top = H - Tm - row * pitch_y - 1.0
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=2.6, markerfacecolor=INK2,
                      markeredgecolor="white", markeredgewidth=0.15, label="Pair in this cluster\n(cluster colour)"),
               Line2D([], [], marker="o", linestyle="none", markersize=5.3, markerfacecolor=INK2, markeredgecolor=INK,
                      markeredgewidth=0.6, label="Median of the cluster"),
               Patch(facecolor=SEQ_GRAY_LIGHT[2], edgecolor="none", label="All other pairs, density"),
               Line2D([], [], color=INK, linewidth=TREND_PT * 0.75, label="Median of other pairs*"),
               Line2D([], [], color=INK, linewidth=0.7 * 0.75, linestyle=P_STYLE,
                      label="95th percentile of other\npairs* (* overlap ≥ 50%\nof the shorter domain)"),
               Line2D([], [], color=INK2, linewidth=REF_PT * 0.75, linestyle=YX_STYLE, label="y = x")]
    leg = fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left / W, top / H), frameon=False,
                     fontsize=PT_SMALL + 0.5, handlelength=1.8, borderaxespad=0, labelspacing=0.6,
                     handletextpad=0.6)
    for t in leg.get_texts():
        t.set_color(INK)
    cx = left + pitch_x + 2.0
    cax = mm_axes(fig, W, H, cx, top - 6.0 - 30.0, 2.8, 30.0)
    cb = fig.colorbar(hb_last, cax=cax)
    cb.outline.set_linewidth(AXIS_PT)
    cb.outline.set_edgecolor(INK2)
    cb.ax.tick_params(labelsize=PT_SMALL, width=AXIS_PT, length=2.0, color=INK2, labelcolor=INK, which="both")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    cb.set_label("Other pairs per hexagon", fontsize=PT_SMALL + 0.5, color=INK, labelpad=3)
    fig.text(0.0, (H - 0.5) / H, "B", ha="left", va="top", fontsize=11, fontweight="bold", color=INK)
    return fig, H, n_markers, {"ncol": ncol, "nrow": nrow, "panel_mm": round(S, 2), "hexbin_gridsize": 40,
                               "density_max_per_hexagon": counts_max}


def save_checked(fig, base: str, W_mm: float, H_mm: float, expected_text: list[str], n_markers: Counter,
                 colours: dict, out_dir: Path) -> dict:
    out = {"svg": out_dir / f"{base}.svg", "png": out_dir / f"{base}.png"}
    Wpt, Hpt = W_mm * MM, H_mm * MM
    px = save_outputs(fig, out, Wpt, Hpt, base, STEP)
    ver = verify_outputs(out, Wpt, Hpt, px, expected_text)
    used = svg_use_colours(out["svg"])
    # every cluster colour drawn with exactly the expected number of markers, and with the colour table's hex
    for cid, hx in colours.items():
        if used.get(hx.upper(), 0) != n_markers[hx]:
            raise SystemExit(f"{base}: cluster {cid} colour {hx}: {used.get(hx.upper(), 0)} markers in the SVG, "
                             f"expected {n_markers[hx]}")
    ver["svg_marker_colours_checked"] = {str(c): n_markers[h] for c, h in sorted(colours.items())}
    return {"files": out, "verification": ver}


# =========================================================================== #
# Interactive HTML
# =========================================================================== #
def write_html(df, big, colours, tr, summ, nuc, path: Path) -> dict:
    import plotly
    import plotly.graph_objects as go

    meta = nuc.set_index(nuc["domain_id"].str.lower())

    def sp(d):
        r = meta.loc[d.lower()]
        return r["species"] or r["organism"] or "unknown"

    def ph(d):
        return meta.loc[d.lower()]["phylum"] or "unknown"

    fig = go.Figure()
    bg = df[df["background"] & df["finite"]]
    edges = np.arange(0, 100 + HTML_BIN, HTML_BIN)
    cnt, _, _ = np.histogram2d(bg["aa"] * 100, bg["nt"] * 100, bins=[edges, edges])
    z = np.where(cnt > 0, np.log10(np.maximum(cnt, 1)), np.nan).T          # rows = nt, cols = aa
    centres = (edges[:-1] + edges[1:]) / 2
    zmax = float(np.nanmax(z))
    ticks = [v for v in (1, 3, 10, 30, 100, 300, 1000, 3000) if math.log10(v) <= zmax + 1e-9]
    fig.add_trace(go.Heatmap(
        x=centres, y=centres, z=np.round(z, 4), customdata=cnt.T.astype(int), zmin=0, zmax=zmax,
        colorscale=[[0, "#ecebe6"], [0.5, "#a3a29a"], [1, "#3d3c39"]], hoverongaps=False,
        colorbar=dict(title=dict(text="Other pairs per 1% × 1% cell", side="top"), tickvals=[math.log10(v) for v in ticks],
                      ticktext=[str(v) for v in ticks], orientation="h", len=0.5, x=0.0, xanchor="left",
                      y=-0.1, yanchor="top", thickness=10),
        hovertemplate=("All other pairs<br>aa %{x:.1f} ± 0.5%, nt %{y:.1f} ± 0.5%<br>%{customdata:,} pairs"
                       "<extra></extra>"),
        name=f"All other pairs (n = {len(bg):,})", showlegend=False))
    xs = tr["x"]
    fig.add_trace(go.Scatter(x=[0, 100], y=[0, 100], mode="lines", name="y = x",
                             line=dict(color=INK2, width=1, dash="dash"), hoverinfo="skip"))
    fig.add_trace(go.Scatter(x=np.round(xs * 100, 3), y=np.round(trend_at(tr, "median", xs) * 100, 3), mode="lines",
                             name="Median of other pairs (overlap ≥ 50%)", line=dict(color=INK, width=1.5),
                             hovertemplate="Median of other pairs (overlap ≥ 50% of the shorter domain)<br>aa %{x:.1f}%: nt %{y:.1f}%<extra></extra>"))
    fig.add_trace(go.Scatter(x=np.round(xs * 100, 3), y=np.round(trend_at(tr, "p_high", xs) * 100, 3), mode="lines",
                             name="95th percentile of other pairs", line=dict(color=INK, width=1, dash="dot"),
                             hovertemplate="95th percentile of other pairs (overlap ≥ 50%)<br>aa %{x:.1f}%: nt %{y:.1f}%"
                                           "<extra></extra>"))
    html_colours = {}
    for c in big:
        sub = df[(df["cluster"] == c["cluster"]) & df["finite"]]
        hx = colours[c["cluster"]]
        cd = np.array([[a, b, sp(a), sp(b), ph(a), ph(b), f"{v:.2f}", "yes" if lo else "no"]
                       for a, b, v, lo in zip(sub["domain_id_1"], sub["domain_id_2"], sub["cov"], sub["low_overlap"])],
                      dtype=object)
        grp = f"c{c['cluster']}"
        name = f"Cluster {c['cluster']} ({c['n_members']} domains)"
        fig.add_trace(go.Scatter(
            x=np.round(sub["aa"] * 100, 2), y=np.round(sub["nt"] * 100, 2), mode="markers", name=name,
            legendgroup=grp, marker=dict(color=hx, size=6, opacity=0.85, line=dict(color="white", width=0.5)),
            customdata=cd,
            hovertemplate=(f"<b>Cluster {c['cluster']}</b><br>%{{customdata[0]}} — %{{customdata[2]}} "
                           "(%{customdata[4]})<br>%{customdata[1]} — %{customdata[3]} (%{customdata[5]})<br>"
                           "aa identity %{x:.1f}% · nt identity (codon-guided) %{y:.1f}%<br>"
                           "overlap covers %{customdata[6]} of the shorter domain"
                           " (short overlap: %{customdata[7]})<extra></extra>")))
        r = summ[c["cluster"]]
        fig.add_trace(go.Scatter(
            x=[round(r["aa_identity_median"] * 100, 2)], y=[round(r["nt_identity_codon_median"] * 100, 2)],
            mode="markers+text", text=[str(c["cluster"])], textposition="top right",
            textfont=dict(color=INK, size=11), legendgroup=grp, showlegend=False, name=f"{name}: median",
            marker=dict(color=hx, size=12, line=dict(color=INK, width=1.2)),
            hovertemplate=(f"<b>Cluster {c['cluster']}: median</b> of {r['n_pairs']:,} pairs<br>"
                           f"aa {r['aa_identity_median'] * 100:.1f}% · nt {r['nt_identity_codon_median'] * 100:.1f}%"
                           f"<br>median nt − trend of other pairs: {r['residual_median'] * 100:+.1f} points<br>"
                           f"pairs above the 95th percentile of other pairs: "
                           f"{r['share_above_background_p95'] * 100:.0f}%<extra></extra>")))
        html_colours[c["cluster"]] = hx
    fig.update_layout(
        template="simple_white", width=1150, height=960, font=dict(family="Arial, sans-serif", size=12, color=INK),
        title=dict(text=(f"Nucleotide vs amino-acid identity of cut-domain pairs, coloured by structural cluster "
                         f"(MMseqs2 → Foldseek, clusters with ≥ {MIN_MEMBERS} domains)"), font=dict(size=14)),
        xaxis=dict(title="Amino-acid identity (%)", range=[0, 100], dtick=10, constrain="domain"),
        yaxis=dict(title="Codon-guided nucleotide identity (%)", range=[0, 100], dtick=10, scaleanchor="x",
                   scaleratio=1, constrain="domain"),
        legend=dict(title=dict(text="Click: hide / show · double-click: only this"), itemsizing="constant",
                    font=dict(size=11), x=1.02, y=1.0, yanchor="top", tracegroupgap=0),
        margin=dict(l=70, r=30, t=60, b=130))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(path, include_plotlyjs=True, full_html=True, div_id=HTML_DIV_ID,
                   config={"displaylogo": False, "toImageButtonOptions": {"format": "svg"}})
    # check: the cluster traces carry exactly the colour table's hex
    got = {}
    for tr_ in fig.data:
        if tr_.legendgroup and tr_.legendgroup.startswith("c"):
            got.setdefault(int(tr_.legendgroup[1:]), set()).add(str(tr_.marker.color).upper())
    for cid, hx in colours.items():
        if got.get(cid) != {hx.upper()}:
            raise SystemExit(f"HTML: cluster {cid} drawn with {got.get(cid)}, colour table {hx}")
    return {"bytes": path.stat().st_size, "plotly": plotly.__version__, "n_cluster_points": int(
        df[(df["pair_class"] == "within_ge4") & df["finite"]].shape[0]), "background_cells_nonempty": int((cnt > 0).sum()),
        "colours_checked": len(colours)}


# =========================================================================== #
# Legend text
# =========================================================================== #
def legend_text(stats, big, summ, tr) -> str:
    c = stats["pair_classes"]
    nb = stats["background"]
    pct = lambda v: f"{100 * v:.0f}%"  # noqa: E731
    n_bins = len(tr["bins"])
    common = (
        "Each point is a pair of cut insertion domains; identities are those of step 19 (Figure 3): amino-acid identity "
        "over the overlap of a semi-global BLOSUM62 protein alignment (end gaps free) and codon-guided nucleotide "
        "identity over the same overlap (codons threaded onto the protein alignment). Clusters: the MMseqs2 → Foldseek "
        f"structural clustering of the lab (first_seq; {stats['clustering']['n_clusters']} clusters of "
        f"{stats['clustering']['n_members']} of the 430 domains); shown in colour are the "
        f"{len(big)} clusters with at least {MIN_MEMBERS} domains ({EXPECTED_N_DOMAINS} domains), one colour per "
        f"cluster (the colour key of the cluster trees). Coloured points: the {c['within_ge4']['n_plotted']:,} pairs "
        f"of two domains of the same such cluster. Grey: all other {nb['n_plotted']:,} pairs (between clusters, "
        f"{c['between_clusters']['n_plotted']:,}; within the smaller clusters, {c['within_small']['n_plotted']:,}; "
        f"involving one of the {stats['clustering']['n_lab_not_in_clustering']} domains outside this clustering, "
        f"{c['not_in_first_seq']['n_plotted']:,}). As in Figure 3, pairs whose alignment has no overlap (identity "
        f"undefined; {stats['n_pairs_no_overlap']}) are not shown, and pairs whose overlap covers less than half of "
        "the shorter domain are included. Solid line, median nucleotide identity of the grey pairs whose overlap "
        f"covers at least half of the shorter domain ({stats['trend_fitted_on']['n_pairs']:,} pairs; short overlaps "
        "dominate below 12% and above 50% amino-acid identity and would distort the trend) as a function of "
        f"amino-acid identity (medians in {n_bins} amino-acid-identity bins of at least {TREND_MIN_PAIRS} pairs, "
        f"{TREND_BIN_WIDTH * 100:g}-point base width, joined by straight lines and drawn over the range of the bins, "
        f"{stats['trend_range_aa'][0] * 100:.0f}–{stats['trend_range_aa'][1] * 100:.0f}% amino-acid identity); "
        "dotted line, their 95th percentile; dashed line, y = x.")
    stand = stats["stand_out"]
    up = ", ".join(f"{k}" for k in stand["above_trend"]) or "none"
    dn = ", ".join(f"{k}" for k in stand["below_trend"]) or "none"
    A = (f"Figure {FIG_BASE} (A). Nucleotide versus amino-acid identity of domain pairs, coloured by structural "
         f"cluster.\n{common} Grey hexagons, density of the other pairs (logarithmic scale). Large circles, median "
         "amino-acid and median nucleotide identity of each cluster's pairs, labelled with the cluster number. "
         "Clusters whose pairs lie above the trend of the other pairs by a median of more than "
         f"{stats['stand_out']['threshold_points']:g} percentage points of nucleotide identity (median vertical "
         f"distance from the solid line): {up}; below it by more than {stats['stand_out']['threshold_points']:g} "
         f"points: {dn} (descriptive; per-cluster values in "
         "cut_domain_nt_aa_by_cluster_first_seq_ge4.csv). Interactive version with domain IDs and species: "
         f"{FIG_BASE}.html.")
    B = (f"Figure {FIG_BASE}_panels (B). The same pairs, one panel per cluster.\n{common} Panels in order of cluster "
         "number (the clustering numbers its clusters by size, largest first). Each panel shows the pairs of one "
         "cluster in its colour over the density of all other pairs (light grey hexagons, logarithmic scale, same "
         "scale in every panel); large circle, the cluster's median amino-acid and median nucleotide identity. Panel "
         "title: cluster number, number of domains, number of pairs shown, and the two medians.")
    return A + "\n\n" + B + "\n"


# =========================================================================== #
# Main
# =========================================================================== #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dev-colours", type=Path, default=None,
                    help="DEVELOPMENT ONLY: provisional colour table; all outputs then go to data/interim/19b_dev/out/ "
                         "and no step manifest is written")
    args = ap.parse_args()
    log = get_logger(STEP)
    cfg = load_config()
    dev = args.dev_colours is not None
    colour_path = args.dev_colours.resolve() if dev else IN_COLOURS
    out_fig_dir = (DEV_DIR / "out") if dev else OUT_FIG_DIR
    out_table = (DEV_DIR / "out" / OUT_TABLE.name) if dev else OUT_TABLE
    out_fig_dir.mkdir(parents=True, exist_ok=True)
    if dev:
        log.warning("DEVELOPMENT RUN with provisional colours %s -> outputs in %s", colour_path, out_fig_dir)

    cl, big, pairs, nuc = load_data(cfg, log)
    colours, colour_facts = load_colours(colour_path, big, log)
    big_ids = {c["cluster"] for c in big}
    df = classify(pairs, cl, big_ids)
    W = float(cfg["figures"]["supp_width_mm"])

    # ---- pair classes ----
    classes = {}
    for k in ("within_ge4", "within_small", "between_clusters", "not_in_first_seq"):
        s = df[df["pair_class"] == k]
        classes[k] = {"n_pairs": int(len(s)), "n_no_overlap_not_plotted": int((~s["finite"]).sum()),
                      "n_plotted": int(s["finite"].sum()), "n_low_overlap_plotted": int((s["finite"] & s["low_overlap"]).sum()),
                      "n_same_lab_cluster": int(s["lab_same_cluster"].sum()),
                      "colour": "by cluster" if k == "within_ge4" else "background (grey)"}
    if sum(v["n_pairs"] for v in classes.values()) != len(pairs):
        raise SystemExit("pair classes do not partition the pairs")
    n_within_expected = sum(c["n_members"] * (c["n_members"] - 1) // 2 for c in big)
    if classes["within_ge4"]["n_pairs"] != n_within_expected:
        raise SystemExit(f"within_ge4 pairs {classes['within_ge4']['n_pairs']} != sum C(n,2) {n_within_expected}")
    n_small_expected = sum(c["n_members"] * (c["n_members"] - 1) // 2 for c in cl.clusters
                           if c["n_members"] < MIN_MEMBERS)
    if classes["within_small"]["n_pairs"] != n_small_expected:
        raise SystemExit("within_small pairs != sum C(n,2) of the small clusters")
    for k, v in classes.items():
        log.info("class %-17s %6d pairs (plotted %6d, no overlap %d, low overlap %d)", k, v["n_pairs"], v["n_plotted"],
                 v["n_no_overlap_not_plotted"], v["n_low_overlap_plotted"])

    # ---- background trend and summary ----
    bgf = df[df["background"] & df["finite"]]
    bgfit = bgf[~bgf["low_overlap"]]
    tr = background_trend(bgfit["aa"].to_numpy(), bgfit["nt"].to_numpy())
    s_fit = summarise(bgfit, tr)
    summ, rows = {}, []
    for c in big:
        s = summarise(df[df["cluster"] == c["cluster"]], tr)
        summ[c["cluster"]] = s
        rows.append({"clustering": CLUSTERING, "cluster": str(c["cluster"]), "colour_hex": colours[c["cluster"]],
                     "n_members": c["n_members"], **s})
    sb = summarise(df[df["background"]], tr)
    rows.append({"clustering": CLUSTERING, "cluster": "background", "colour_hex": "", "n_members": "", **sb})
    if abs(s_fit["residual_median"]) > 0.01 or not (0.03 <= s_fit["share_above_background_p95"] <= 0.07)             or not (0.03 <= s_fit["share_below_background_p05"] <= 0.07):
        raise SystemExit(f"background trend does not describe the pairs it was fitted on: residual median "
                         f"{s_fit['residual_median']:.4f}, share above p95 {s_fit['share_above_background_p95']:.4f}")
    for c in big:
        if summ[c["cluster"]]["n_domains_with_pairs"] != c["n_members"] or summ[c["cluster"]]["n_pairs"] != \
                c["n_members"] * (c["n_members"] - 1) // 2 - summ[c["cluster"]]["n_pairs_no_overlap"]:
            raise SystemExit(f"cluster {c['cluster']}: domains / pairs do not add up")
    table = pd.DataFrame(rows)[TABLE_COLS]
    table_s = table.apply(lambda col: col.map(fmt))
    write_csv(table_s, out_table)
    back = read_csv_table(out_table)
    if list(back.columns) != TABLE_COLS or not back.equals(table_s.reset_index(drop=True)):
        raise SystemExit("summary table does not read back unchanged")
    indep = independent_check(back, pairs, cl, big, tr, log)
    # background row independently: plain-Python medians over the raw table
    raw_bg = [(float(a), float(b)) for a, b, k in zip(pairs["aa_identity"], pairs["nt_identity_codon"],
                                                      df["pair_class"]) if k != "within_ge4" and a and b]
    for col, v in (("n_pairs", len(raw_bg)), ("aa_identity_median", statistics.median(a for a, _ in raw_bg)),
                   ("nt_identity_codon_median", statistics.median(b for _, b in raw_bg))):
        if abs(float(back.iloc[-1][col]) - v) > 1.5e-6:
            raise SystemExit(f"independent check: background {col}")
    indep["background"] = {"n_pairs": len(raw_bg)}

    # clusters that stand out (descriptive): median residual beyond +- STAND_OUT_POINTS
    STAND_OUT_POINTS = 5.0
    stand = {"threshold_points": STAND_OUT_POINTS,
             "above_trend": [c["cluster"] for c in big if summ[c["cluster"]]["residual_median"] * 100 > STAND_OUT_POINTS],
             "below_trend": [c["cluster"] for c in big
                             if summ[c["cluster"]]["residual_median"] * 100 < -STAND_OUT_POINTS]}

    # ---- figures ----
    font = Font(log)
    mpl_facts = setup_matplotlib(font, STEP)
    figs = {}
    fig, h, nm, lab_facts = fig_overview(df, big, colours, tr, summ, font, W)
    exp_text = ["Amino-acid identity (%)", "Codon-guided nucleotide identity (%)"] + [str(c["cluster"]) for c in big]
    figs[FIG_BASE] = save_checked(fig, FIG_BASE, W, h, exp_text, nm, colours, out_fig_dir)
    figs[FIG_BASE]["labels"] = lab_facts
    fig, h, nm, pf = fig_panels(df, big, colours, tr, summ, font, W)
    exp_text = ["Amino-acid identity (%)"] + [f"Cluster {c['cluster']}" for c in big]
    figs[FIG_BASE + "_panels"] = save_checked(fig, FIG_BASE + "_panels", W, h, exp_text, nm, colours, out_fig_dir)
    figs[FIG_BASE + "_panels"]["layout"] = pf
    html_path = out_fig_dir / f"{FIG_BASE}.html"
    html_facts = write_html(df, big, colours, tr, summ, nuc, html_path)

    stats = {
        "clustering": {"key": CLUSTERING, "label": cl.label, "file": cl.facts["file"], "sha256": cl.facts["sha256"],
                       "n_clusters": len(cl.clusters), "n_members": len(cl.members),
                       "numbered_by_size": cl.facts["numbered_by_size"],
                       "n_lab_not_in_clustering": cl.facts["n_lab_members_not_in_clustering"],
                       "n_clusters_ge_min": len(big), "n_domains_ge_min": sum(c["n_members"] for c in big),
                       "clusters_ge_min": {str(c["cluster"]): c["n_members"] for c in big}},
        "pair_classes": classes, "n_pairs_total": int(len(pairs)),
        "n_pairs_no_overlap": int((~df["finite"]).sum()),
        "background": {"n_pairs": int(df["background"].sum()), "n_plotted": int(len(bgf))},
        "trend_bins": [{k: (round(v, 6) if isinstance(v, float) else v) for k, v in b.items()} for b in tr["bins"]],
        "trend_fitted_on": {"what": "background pairs with finite identities and low_overlap False",
                            "n_pairs": int(len(bgfit)),
                            "residual_median": round(s_fit["residual_median"], 6),
                            "share_above_p95": round(s_fit["share_above_background_p95"], 6),
                            "share_below_p05": round(s_fit["share_below_background_p05"], 6)},
        "background_all_plotted": {"residual_median": round(sb["residual_median"], 6),
                                  "share_above_p95": round(sb["share_above_background_p95"], 6),
                                  "share_below_p05": round(sb["share_below_background_p05"], 6)},
        "trend_range_aa": [round(float(tr["x"][0]), 6), round(float(tr["x"][-1]), 6)],
        "within_ge4_pairs_outside_trend_range": {
            "n_below": int(((df["pair_class"] == "within_ge4") & df["finite"] & (df["aa"] < tr["x"][0])).sum()),
            "n_above": int(((df["pair_class"] == "within_ge4") & df["finite"] & (df["aa"] > tr["x"][-1])).sum()),
            "rule": "trend held constant beyond the first / last bin point (np.interp)"},
        "stand_out": stand,
        "independent_check": indep,
        "colour_table": colour_facts,
        "colour_separation": colour_separation(colours),
        "figures": {k: {"files": [str(p.relative_to(ROOT)) for p in v["files"].values()],
                        "verification": v["verification"], **{kk: vv for kk, vv in v.items()
                                                              if kk not in ("files", "verification")}}
                    for k, v in figs.items()},
        "html": html_facts, "matplotlib": mpl_facts, "font": font.family,
    }
    stats["stand_out"] = stand
    leg_path = out_fig_dir / f"{FIG_BASE}_legend.txt"
    leg_path.write_text(legend_text(stats, big, summ, tr), encoding="utf-8")
    for c in big:
        s = summ[c["cluster"]]
        log.info("cluster %2d n=%2d pairs=%4d aa %.3f nt %.3f nt-aa %.3f resid %+.3f >p95 %.2f <p05 %.2f",
                 c["cluster"], c["n_members"], s["n_pairs"], s["aa_identity_median"], s["nt_identity_codon_median"],
                 s["nt_minus_aa_median"], s["residual_median"], s["share_above_background_p95"],
                 s["share_below_background_p05"])
    log.info("background: pairs %d aa %.3f nt %.3f resid %+.4f >p95 %.3f", sb["n_pairs"], sb["aa_identity_median"],
             sb["nt_identity_codon_median"], sb["residual_median"], sb["share_above_background_p95"])
    outputs = [out_table, leg_path, html_path] + [p for v in figs.values() for p in v["files"].values()]
    if dev:
        (DEV_DIR / "out" / "dev_stats.json").write_text(json.dumps(stats, indent=2, default=str), encoding="utf-8")
        log.warning("DEVELOPMENT RUN: no manifest written; outputs in %s", out_fig_dir)
        return
    params = {"clustering": CLUSTERING, "min_members": MIN_MEMBERS, "expected": [EXPECTED_N_CLUSTERS,
                                                                                  EXPECTED_N_DOMAINS],
              "pairs_plotted": "finite aa_identity and nt_identity_codon (as step 19 Figure 3; low-overlap included)",
              "trend": {"bin_width": TREND_BIN_WIDTH, "min_pairs": TREND_MIN_PAIRS, "upper_q": UPPER_Q,
                        "lower_q": LOWER_Q, "interpolation": "np.interp, constant beyond the end points"},
              "stand_out_points": STAND_OUT_POINTS, "quantiles": "numpy percentile, linear",
              "html_bin_pct": HTML_BIN, "figure_width_mm": W}
    lab_path = ROOT / cfg["inputs"]["structure_clusters"]
    write_step_manifest(STEP, params=params,
                        inputs=[IN_PAIRS, IN_NUC, IN_COLOURS, cl.path, lab_path, IN_MANIFEST19, ROOT / "config" /
                                "config.yaml"],
                        outputs=outputs, stats=stats,
                        notes=["USER 2026-12-10: nt vs aa conservation plot with the clusters annotated on the dots "
                               "(first_seq clustering, clusters with >= 4 domains).",
                               "Identities from step 19's pairs table; nothing re-aligned; step 19 unchanged.",
                               "Colours from results/tables/structural_cluster_colours_first_seq_ge4.csv only."])
    log.info("done")


if __name__ == "__main__":
    main()
