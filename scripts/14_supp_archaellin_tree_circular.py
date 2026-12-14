"""Step 14: supplementary figure of the archaellin tree, circular, with three motility tracks and a phylum ring (pyCirclize).

USER 2026-11-24: ONE tree of all 6,943 archaellin-class sequences (no redundancy reduction); "the 'motility'
annotation is just annotation on top of that tree". The former inner ring (protein class) would now be one colour, so
it was replaced by a motility-context ring.
USER 2026-11-29 ("yes" to the proposal): that ring showed the ~10 combinations of the three step-11 criteria in the
Tol-muted CRITERIA_COLOURS, the same hues as the phylum ring (e.g. 'tandem only' = the Methanobacteriota red). It is
replaced by three thin binary tracks, one per criterion, outer -> inner FlaH locus (FlaH within +/-window_bp), tandem
archaellin, chemotaxis gene (within +/-window_bp). First drawn dark ink = present, empty = absent, light grey = not
assessable; USER 2026-11-29 (same day): "the motility box annotation is misleading with the gray. we should have
green/red/white or something of that sort" -> TRACK_GREEN where the criterion is met, TRACK_RED where it is not met
and the absence was checked, nothing (page background, inside a hairline TRACK_FRAME outline) where it could not be
assessed; colour choice and numbers at TRACK_GREEN. The state definitions did not change. State per leaf and track, from the step-09 leaf table (checked leaf by leaf against step 11's table; nothing is
recomputed):
  present         has_<criterion> = True;
  absent          False and the absence was checked: the +/-window_bp window lies inside the contig (window_status
                  'full window'), as step 11's <criterion>_status, for all three criteria;
  not assessable  otherwise: a contig end inside the window ('partial context'); no genomic location; a genome region
                  without any annotated gene (no CDS in the window; all three, although step 11 lists these as 'none
                  (full window examined)'; found from results/annotation/neighbourhood_genes.tsv, the gene list the
                  tandem table was made from, SHA-256 = step 09's input).
  Until 2026-11-29 the tandem track had its own gene-count rule (absent when step 05's gene list held >= max_gap + 1
  genes on each side of the leaf's gene, even in a truncated window); team-lead brief 2026-11-29 (after USER "I want a
  prior step that splits the data to full and partial context"): tandem follows step 11's window rule like FlaH and
  Che, so the figures match step 11, the tables, the histogram and the funnel's genomic-context stage.
CRITERIA_COLOURS (lib.tree_helpers) is no longer used here; step 14c keeps its combination view (step 14b does not
show motility).
(Until 2026-11-24: scripts/14_supp_protein_class_tree.py, helix_all tree, protein-class + phylum rings,
results/figures/SuppFig_protein_class_tree.*; deleted, logs/single_tree_2026-11-24_deleted_paths.tsv.)
History: until 2026-11-23 this step post-processed a manual iTOL SVG export; an unrooted native drawing made on
2026-11-23 was replaced the same day by this circular figure (user: approved circular style with annotation rings).

Input:  results/tree/<tree>/archaellins_full.midpoint.nwk (drawn; midpoint-rooted copy made by step 08, for display
        only) and archaellins_full.nwk (the unrooted FastTree tree: same leaves and total branch length, checked),
        leaf_map.tsv; <tree> = config motility_annotation.tree (archaellin)
        results/tables/tree_leaf_annotations.csv (step 09): motility tracks = columns has_FlaH_locus /
        has_tandem_archaellin / has_chemotaxis_gene, window_status and the *_status columns (checked leaf by leaf
        against step 11's table, config motility_annotation.table), outer ring = column phylum (categories and
        colours by lib.leaf_annotations.leaf_views, colours lib.tree_helpers), solved-structure circles =
        structure_status / structure_label (since 2026-11-24, no iTOL files)
        results/annotation/neighbourhood_genes.tsv (step 05; genes on each side of the leaf's gene, tandem track)
        data/interim/reference_neighbourhood_proteins.tsv/.fasta, reference_structures.tsv;
        results/funnel/funnel_counts.tsv; manifests 07_funnel_filter.json, 08_msa_tree_<tree>.json,
        03b_local_psiblast.json, 11_archaellin_motility_table.json (legend numbers, track checks),
        09_tree_annotations_<tree>.json (neighbourhood file checksum); config figures.supp_width_mm
Output: results/figures/SuppFig_archaellin_tree_circular.{svg,png} (live SVG text; PNG 600 dpi; no PDF since USER
        2026-11-24 "stop exporting images as PDF. png and svg is sufficient")
        and SuppFig_archaellin_tree_circular_legend.txt; results/manifests/14_supp_archaellin_tree_circular.json; log

Drawing (pyCirclize Circos.initialize_from_tree): ladderized, leaves evenly spaced over START..END degrees (a small gap
at the top), branch lengths to scale in the radial direction (node radius = TREE_R[0] + depth / max depth *
(TREE_R[1] - TREE_R[0]) in pyCirclize radius units, 0..R_AXES across the polar axes); no leaf labels, no alignment
lines (they made a solid grey disc). Three thin motility tracks (TRACKS, separated by small gaps) inside the phylum
ring, each outlined by a hairline (TRACK_FRAME, behind the blocks); one rectangle per run of adjacent leaves of the
same colour (not-assessable leaves: nothing drawn). Each track is named
in the opening of the ring (TRACK_LABEL_PT). Page: figures.supp_width_mm wide, the outer ring fills the width minus the
margins; a band below holds the keys (motility tracks: leaves per state and track; solved structures; phylum; Arial
8 pt) and the scale bar. Solved-structure circles (lib.leaf_annotations.structure_leaves: yellow = this study, yellow
with a black ring = this study and published independently, black = published elsewhere) at the leaf tips, labelled
with protein + PDB ID / 'this study' inside the tree disc (not on the rings).
Checks (the script stops if one fails): drawn and unrooted Newick have the same leaves (= leaf_map.tsv = both dataset
table) and the same total branch length; every leaf appears exactly once in the ring order; the phylum ring: leaves
covered by the drawn rectangles per colour = table counts = key, adding up to the leaves; motility tracks: the leaf
table equals step 11's table leaf by leaf (criteria, statuses, window status, combination), every leaf has exactly one
state per track, 'present' per track = step 11's manifest (n_by_criterion) and >= 1 criterion = its n_listed, the
leaves meeting no criterion without a genomic location are not assessable on all three tracks, every state change
against step 11's status is one of the allowed ones (listed in the manifest), the drawn rectangles reproduce the state
of every leaf in ring order (not assessable = not covered; no overlaps) and the key, one hairline frame per track;
colours (track_colour_checks): green and red >= MIN_CONTRAST_TRACK_BG on the page, red vs green OKLab dE >=
MIN_DE_NORMAL (normal vision) and >= MIN_DE_CVD (protan and deutan), each >= MIN_DE_NORMAL from every phylum-ring
colour, frame a light neutral; in the PNG, one-leaf green and red slivers between empty leaves reach
MIN_PNG_SLIVER_CONTRAST and empty leaves stay page background; the track labels fit the ring opening; the scale bar equals the radius per substitution measured on the drawn branches
(root to deepest leaf vs the tree depth) times the pt per radius unit measured on the polar axes; SVG and PNG page
size, text in the SVG; page height <= A4.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

import Bio
import fontTools
import matplotlib
import numpy as np
import pandas as pd
import pycirclize
from Bio import Phylo
from matplotlib.collections import PatchCollection
from matplotlib.colors import to_hex
from pycirclize import Circos
from pycirclize import config as pcc_config

sys.path.insert(0, str(Path(__file__).parent))
from PIL import Image  # noqa: E402  (pillow: a matplotlib dependency; PNG check of the thin tracks)

from lib.common import (CONFIG_PATH, INTERIM, MANIFESTS, RESULTS, ROOT, get_logger, load_config,  # noqa: E402
                        nterm_region_length, sha256_file, write_step_manifest)
from lib.figure_kit import (COL_GAP_PT, DPI, INK, INK2, MM, PT_TEXT, ROW_PT, STRUCT_HALO_PT, STRUCT_MM,  # noqa: E402
                            SWATCH_GAP_PT, SWATCH_PT, Font, draw_key, draw_labels, draw_scalebar,
                            draw_structure_circles, draw_swatch, key_layout, key_texts, new_page, occupancy,
                            place_labels, save_outputs, scalebar_layout, setup_matplotlib, structure_key_entries,
                            structure_sentence, svg_use_colours, verify_outputs)
import lib.leaf_annotations as la  # noqa: E402
from lib.tree_helpers import (CRIT_ABSENT, CRIT_YES, CRITERIA, WINDOW_FULL, WINDOW_NONE,  # noqa: E402
                              WINDOW_TRUNCATED, rel, tree_base)

STEP = "14_supp_archaellin_tree_circular"
log = get_logger(STEP)

BASENAME = "SuppFig_archaellin_tree_circular"
MARGIN_MM = 3.0
PAGE_MAX_H_MM = 297.0
START_DEG, END_DEG = -355.0, 0.0      # pyCirclize angles (0 = north, clockwise): 5-degree gap at the top
TREE_R = (3.0, 84.0)                  # pyCirclize radius units
RING_PHYLUM_R = (91.0, 97.0)
R_OUTER = 97.0                        # outer edge of the outermost ring = half the page width minus the margins: sets the
                                      # scale (pt per radius unit) of every circular figure of this tree (also step 14d)
R_AXES = pcc_config.MAX_R + pcc_config.R_PLOT_MARGIN   # radius at the edge of pyCirclize's polar axes (105)
BRANCH_PT, BRANCH_COLOUR = 0.12, INK2
BAND_GAP_MM = 5.0                     # circle -> key band
BLOCK_GAP_PT = 12.0                   # vertical gap between key and scale bar, horizontal gap between key columns
REL_TOL = 1e-6
LABEL_PT = 7.0                        # structure labels
# Motility tracks (USER 2026-11-29), outer -> inner: (criterion = lib.tree_helpers.CRITERIA name, label in the ring
# opening, key row, radius limits). 1.3 radius units (1.37 mm) wide, 0.55-unit (0.58 mm) gaps; 1 unit to the phylum
# ring (as before) and 1 unit beyond the deepest leaf (r 84).
TRACKS = [("FlaH", "FlaH", "FlaH locus (outer)", (88.70, 90.00)),
          ("tandem", "tandem", "tandem archaellin (middle)", (86.85, 88.15)),
          ("Che", "Che", "Che, chemotaxis gene (inner)", (85.00, 86.30))]
PRESENT, ABSENT, NOT_ASSESSABLE = "present", "absent", "not assessable"
STATES = [PRESENT, ABSENT, NOT_ASSESSABLE]
# USER 2026-11-29 (second round): "the motility box annotation is misleading with the gray. we should have
# green/red/white or something of that sort". Present green, absent red, not assessable white (nothing drawn).
# Chosen with the dataviz validator maths (OKLab dE x100, Machado 2009 CVD at severity 1; mirrored in
# track_colour_checks): green light (OKLCH L 0.72) and red dark (L 0.52), so that red/green differ in lightness for
# protan/deutan readers (validator --pairs all: CVD dE 18.9 deutan, normal 43.4; PASS). Both are far more saturated
# than the Tol-muted phylum colours: green vs Thermoproteota #117733 dE 24.9; red vs Methanobacteriota #CC6677 dE 15.2
# and vs Woesearchaeota #882255 15.3 -- the sRGB maximum for a red (hue 15-45) inside the validator's light band
# (whole-gamut search 2026-11-29; further from one of the two only by turning brown or orange).
TRACK_GREEN = "#00C800"               # present: OKLCH L 0.722, C 0.246, h 142.5; 2.27:1 on white
TRACK_RED = "#C60000"                 # absent: OKLCH L 0.519, C 0.213, h 29.2; 6.17:1 on white
PAGE_BG = "#ffffff"                   # not assessable: nothing drawn (page background)
STATE_COLOURS = {PRESENT: TRACK_GREEN, ABSENT: TRACK_RED, NOT_ASSESSABLE: PAGE_BG}
TRACK_FRAME, TRACK_FRAME_PT = "#CCCCCC", 0.25   # hairline outline of each track (behind the blocks): an empty stretch
                                                 # reads as 'no call', not as a missing ring; never a fill
MIN_CONTRAST_TRACK_BG = 2.0           # WCAG contrast of green and red against the page, checked
MIN_DE_NORMAL, MIN_DE_CVD = 15.0, 8.0  # dataviz validator: normal-vision floor; CVD target (min of protan, deutan)
MIN_PNG_SLIVER_CONTRAST = 1.5         # a one-leaf green or red sliver between empty leaves, as rendered in the PNG
TRACK_LABEL_PT, TRACK_LABEL_CLEAR_PT = 5.5, 1.0
TRACK_TITLE = "Motility context (inner tracks)"
# Machado, Oliveira & Fernandes (2009) CVD transforms at severity 1.0 (linear RGB), as the dataviz validator
MACHADO = {"protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216],
                      [-0.003882, -0.048116, 1.051998]],
           "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413],
                      [-0.011820, 0.042940, 0.968881]],
           "tritan": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602],
                      [0.004733, 0.691367, 0.303900]]}


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
def plural(n: int, one: str, many: str | None = None) -> str:
    return one if n == 1 else (many or one + "s")


def sci(e: float) -> str:
    """1e-05 -> '10⁻⁵'; 2e-05 -> '2 × 10⁻⁵' (legend style)."""
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    m, ex = f"{e:.0e}".split("e")
    ex = str(int(ex)).translate(sup)
    return f"10{ex}" if m == "1" else f"{m} × 10{ex}"


def view_table(view: dict, leaf_ids: list[str], table_leaves: list[str]) -> dict:
    """One layer of lib.leaf_annotations.leaf_views -> {rows {leaf: (COLOUR, label)}, classes in legend order with
    colours and leaf counts, counts, n_leaves}; checks the leaves and that no two classes share a colour."""
    if set(table_leaves) != set(leaf_ids):
        raise SystemExit("leaf table: leaves differ from the tree's leaves")
    col = dict(view["legend"])
    rows = {lf: (col[lab], lab) for lf, lab in zip(table_leaves, view["labels"])}
    counts = Counter(lab for _, lab in rows.values())
    classes = [{"label": lab, "colour": c, "n": counts[lab]} for lab, c in view["legend"] if counts[lab]]
    if len({c["colour"] for c in classes}) != len(classes):
        raise SystemExit(f"{view['title']}: two classes share a colour (rings could not be checked by colour)")
    return {"rows": rows, "classes": classes, "counts": dict(counts), "n_leaves": len(rows)}


def luminance(hex_colour: str) -> float:
    """WCAG relative luminance of '#rrggbb'."""
    c = [int(hex_colour[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    c = [x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def contrast(a: float, b: float) -> float:
    """WCAG contrast ratio of two luminances."""
    return (max(a, b) + 0.05) / (min(a, b) + 0.05)


def _lin(hex_colour: str) -> np.ndarray:
    c = np.array([int(hex_colour[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def _oklab(lin: np.ndarray) -> np.ndarray:
    lms = np.cbrt(np.array([[0.4122214708, 0.5363325363, 0.0514459929], [0.2119034982, 0.6806995451, 0.1073969566],
                            [0.0883024619, 0.2817188376, 0.6299787005]]) @ lin)
    return np.array([[0.2104542553, 0.7936177850, -0.0040720468], [1.9779984951, -2.4285922050, 0.4505937099],
                     [0.0259040371, 0.7827717662, -0.8086757660]]) @ lms


def delta_e(h1: str, h2: str, kind: str | None = None) -> float:
    """OKLab distance x100, unsimulated or under a Machado CVD simulation (the dataviz validator's deltaE)."""
    sim = (lambda h: np.clip(np.array(MACHADO[kind]) @ _lin(h), 0, 1)) if kind else _lin
    return float(100 * np.linalg.norm(_oklab(sim(h1)) - _oklab(sim(h2))))


def oklch(h: str) -> list[float]:
    L, a, b = _oklab(_lin(h))
    return [round(float(L), 3), round(float(np.hypot(a, b)), 3), round(float(np.degrees(np.arctan2(b, a)) % 360), 1)]


def track_colour_checks(phy: dict) -> dict:
    """Green and red of the tracks: contrast against the page (thin slivers), red vs green for normal and CVD vision
    (dataviz validator floors), and each against every colour of the phylum ring next to the tracks."""
    bg = luminance(PAGE_BG)
    out = {"oklch": {"green": oklch(TRACK_GREEN), "red": oklch(TRACK_RED)},
           "contrast_vs_page": {"green": round(contrast(luminance(TRACK_GREEN), bg), 3),
                                "red": round(contrast(luminance(TRACK_RED), bg), 3)},
           "red_vs_green": {k: round(delta_e(TRACK_GREEN, TRACK_RED, k if k != "normal" else None), 1)
                            for k in ("normal", "protan", "deutan", "tritan")},
           "vs_phylum_ring": {}}
    for name, col in (("green", TRACK_GREEN), ("red", TRACK_RED)):
        d = {c["label"]: round(delta_e(col, c["colour"]), 1) for c in phy["classes"]}
        out["vs_phylum_ring"][name] = dict(sorted(d.items(), key=lambda kv: kv[1]))
    rg = out["red_vs_green"]
    nearest = min(v for d in out["vs_phylum_ring"].values() for v in d.values())
    if min(out["contrast_vs_page"].values()) < MIN_CONTRAST_TRACK_BG or rg["normal"] < MIN_DE_NORMAL \
            or min(rg["protan"], rg["deutan"]) < MIN_DE_CVD or nearest < MIN_DE_NORMAL:
        raise SystemExit(f"track colours fail their checks: {out}")
    if len({TRACK_FRAME[1:3], TRACK_FRAME[3:5], TRACK_FRAME[5:7]}) != 1 or luminance(TRACK_FRAME) < 0.5:
        raise SystemExit(f"track frame {TRACK_FRAME} is not a light neutral")
    return out


def neighbour_counts(path: Path) -> tuple[dict[str, tuple[int, int]], list[str]]:
    """Step 05's gene list of each sequence's window (CDS in contig order, cds_index 0..n-1): {protein_acc: (genes
    before the sequence's own gene, genes after it)}. A sequence whose window holds no CDS has no rows (not in the
    result); lists without exactly one query gene or with gaps in cds_index are refused."""
    nb = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=["protein_acc", "cds_index", "is_query"])
    nb["ci"] = nb["cds_index"].astype(int)
    nb["q"] = nb["is_query"] == "True"
    out, bad = {}, []
    for acc, g in nb.groupby("protein_acc", sort=False):
        ci = np.sort(g["ci"].to_numpy())
        q = g.loc[g["q"], "ci"].to_numpy()
        if len(q) != 1 or not np.array_equal(ci, np.arange(len(ci))):
            bad.append(acc)
            continue
        out[acc] = (int(q[0]), int(len(ci) - 1 - q[0]))
    return out, bad


def motility_tracks(df: pd.DataFrame, leaf_ids: list[str], cfg: dict, m11: dict, tree: str) -> dict:
    """State of every leaf on the three motility tracks (module docstring), with the built-in checks."""
    if set(df["leaf_id"]) != set(leaf_ids) or len(df) != len(leaf_ids):
        raise SystemExit("leaf table: leaves differ from the tree's leaves")
    status_cols = {n: f"{c.removeprefix('has_')}_status" for n, c in CRITERIA}
    has_cols = dict(CRITERIA)
    if [n for n, *_ in TRACKS] != [n for n, _ in CRITERIA]:
        raise SystemExit(f"TRACKS {[n for n, *_ in TRACKS]} do not follow lib.tree_helpers.CRITERIA")
    # 1. the leaf table equals step 11's table, leaf by leaf
    t11 = pd.read_csv(ROOT / cfg["motility_annotation"]["table"], sep="\t", dtype=str, keep_default_na=False)
    t11 = t11.set_index("record_id")
    if not set(df["protein_acc"]) <= set(t11.index) or t11.index.duplicated().any():
        raise SystemExit("leaf table: protein accessions missing from (or repeated in) step 11's table")
    cmp_cols = [*has_cols.values(), *status_cols.values(), "window_status", "criteria_combination"]
    diff = {c: int((df[c].to_numpy() != t11.loc[df["protein_acc"], c].to_numpy()).sum()) for c in cmp_cols}
    if any(diff.values()):
        raise SystemExit(f"leaf table differs from step 11's table: {diff}")
    bad = {c: sorted(set(df[c]) - {"True", "False"}) for c in has_cols.values() if set(df[c]) - {"True", "False"}}
    if bad or set(df["window_status"]) - {WINDOW_FULL, WINDOW_TRUNCATED, WINDOW_NONE}:
        raise SystemExit(f"unexpected values: {bad}, window_status {sorted(set(df['window_status']))}")
    # 2. gene lists of step 05 (the file step 09 built the tandem table from)
    nb_path = RESULTS / "annotation" / "neighbourhood_genes.tsv"
    m09 = json.loads((MANIFESTS / f"09_tree_annotations_{tree}.json").read_text(encoding="utf-8"))
    sha09 = [i.get("sha256") for i in m09["inputs"] if Path(i["path"].replace("\\", "/")).name == nb_path.name]
    nb_sha = sha256_file(nb_path)
    if sha09 != [nb_sha]:
        raise SystemExit(f"{rel(nb_path)} differs from the file step 09 read ({sha09} vs {nb_sha}): re-run 09 first")
    sides, nb_bad = neighbour_counts(nb_path)
    nb_bad = sorted(set(nb_bad) & set(df["annot_key"]))
    if nb_bad:
        raise SystemExit(f"{len(nb_bad)} leaves with a gene list without exactly one own gene: {nb_bad[:5]}")
    located = (df["window_status"] != WINDOW_NONE).to_numpy()
    has_list = df["annot_key"].isin(set(sides)).to_numpy()
    if (has_list & ~located).any():
        raise SystemExit("leaves without a genomic location have a gene list")
    no_cds = located & ~has_list                         # genome region found, but no CDS in the window
    # the tandem table has a row exactly for the leaves with a gene list (step 09 column archaellin_cluster_size)
    if not np.array_equal(df["archaellin_cluster_size"].ne("").to_numpy(), has_list):
        raise SystemExit("tandem-table rows (archaellin_cluster_size) do not match the leaves with a gene list")
    # 3. states: step 11's window rule for all three criteria (tandem too since 2026-11-29)
    states, transitions = {n: {} for n, *_ in TRACKS}, {n: Counter() for n, *_ in TRACKS}
    for i, r in enumerate(df.itertuples(index=False)):
        r = r._asdict()
        w, lf = r["window_status"], r["leaf_id"]
        for name, *_ in TRACKS:
            if r[has_cols[name]] == "True":
                s = PRESENT
            elif w == WINDOW_NONE or no_cds[i]:
                s = NOT_ASSESSABLE
            else:
                s = ABSENT if w == WINDOW_FULL else NOT_ASSESSABLE
            states[name][lf] = s
            transitions[name][(r[status_cols[name]], s)] += 1
    # 4. checks
    allowed = {(CRIT_YES, PRESENT), (CRIT_ABSENT[WINDOW_FULL], ABSENT), (CRIT_ABSENT[WINDOW_TRUNCATED], NOT_ASSESSABLE),
               (CRIT_ABSENT[WINDOW_NONE], NOT_ASSESSABLE),
               (CRIT_ABSENT[WINDOW_FULL], NOT_ASSESSABLE)}    # only the leaves without a CDS in the window
    for name, *_ in TRACKS:
        if len(states[name]) != len(df) or set(states[name]) != set(df["leaf_id"]) \
                or set(states[name].values()) - set(STATES):
            raise SystemExit(f"track {name}: not exactly one state per leaf")
        off = set(transitions[name]) - allowed
        if off:
            raise SystemExit(f"track {name}: unexpected step-11 status -> state changes {off}")
    lf_no_cds = set(df.loc[no_cds, "leaf_id"])
    for name, *_ in TRACKS:   # every state = step 11's status, except the no-CDS leaves (full window -> not assessable)
        st11 = dict(zip(df["leaf_id"], df[status_cols[name]]))
        moved = {lf for lf, s in states[name].items() if s == NOT_ASSESSABLE and st11[lf] == CRIT_ABSENT[WINDOW_FULL]}
        if moved != lf_no_cds:
            raise SystemExit(f"track {name}: full-window absences made not assessable {sorted(moved)} != no-CDS leaves")
        if {lf for lf, s in states[name].items() if s == ABSENT} != {
                lf for lf, w in zip(df["leaf_id"], df["window_status"])
                if w == WINDOW_FULL and st11[lf] == CRIT_ABSENT[WINDOW_FULL] and lf not in lf_no_cds}:
            raise SystemExit(f"track {name}: absent leaves are not the full-window absences of step 11")
    counts = {name: {s: sum(v == s for v in states[name].values()) for s in STATES} for name, *_ in TRACKS}
    present_m11 = {name: int(m11["stats"]["n_by_criterion"][has_cols[name]]) for name, *_ in TRACKS}
    if {n: c[PRESENT] for n, c in counts.items()} != present_m11:
        raise SystemExit(f"present per track {counts} != step 11's manifest n_by_criterion {present_m11}")
    any_crit = {lf for name, *_ in TRACKS for lf, s in states[name].items() if s == PRESENT}
    if len(any_crit) != int(m11["stats"]["n_listed"]):
        raise SystemExit(f"{len(any_crit)} leaves meet >= 1 criterion, step 11's manifest n_listed {m11['stats']['n_listed']}")
    none_noloc = set(df.loc[(df["window_status"] == WINDOW_NONE)
                            & ~df[list(has_cols.values())].eq("True").any(axis=1), "leaf_id"])
    if len(none_noloc) != int(m11["stats"]["no_criterion_by_window_status"].get(WINDOW_NONE, 0)) or any(
            states[name][lf] != NOT_ASSESSABLE for name, *_ in TRACKS for lf in none_noloc):
        raise SystemExit("leaves meeting no criterion without a genomic location are not 'not assessable' on all tracks")
    # per track = step 11's manifest status counts (status_per_criterion), the no-CDS leaves moved to not assessable
    vs_m11 = {}
    for name, *_ in TRACKS:
        st = m11["stats"]["status_per_criterion"][status_cols[name]]
        n_moved = transitions[name][(CRIT_ABSENT[WINDOW_FULL], NOT_ASSESSABLE)]
        exp = {PRESENT: st.get(CRIT_YES, 0), ABSENT: st.get(CRIT_ABSENT[WINDOW_FULL], 0) - n_moved,
               NOT_ASSESSABLE: st.get(CRIT_ABSENT[WINDOW_TRUNCATED], 0) + st.get(CRIT_ABSENT[WINDOW_NONE], 0) + n_moved}
        if counts[name] != exp:
            raise SystemExit(f"track {name}: {counts[name]} != step 11's manifest status_per_criterion {st} "
                             f"(with {n_moved} no-CDS leaves not assessable)")
        vs_m11[name] = {"step11_status": st, "no_cds_moved_to_not_assessable": n_moved}
    all_empty = {lf for lf in df["leaf_id"] if all(states[n][lf] == NOT_ASSESSABLE for n, *_ in TRACKS)}
    log.info("motility tracks (step 11's window rule for all three): %s; %d leaves without a CDS in the window are not "
             "assessable on all tracks", counts, int(no_cds.sum()))
    return {"states": states, "counts": counts, "n_leaves": len(df), "n_any_criterion": len(any_crit),
            "track_rule": "step 11 window rule for FlaH, tandem and Che (absent = full window; since 2026-11-29 also "
                          "tandem)", "tracks_vs_step11_manifest": vs_m11,
            "no_cds_leaves": sorted(lf_no_cds), "no_criterion_no_location": len(none_noloc),
            "not_assessable_on_all_tracks": len(all_empty), "neighbourhood_file": rel(nb_path),
            "neighbourhood_sha256": nb_sha,
            "transitions_from_step11_status": {n: {f"{a} -> {b}": v for (a, b), v in sorted(t.items())}
                                               for n, t in transitions.items()},
            "step11_check": {"leaves_compared": len(df), "columns": cmp_cols, "differences": 0},
            "present_vs_step11_manifest": present_m11}


def reference_set() -> dict:
    """Reference set of the protein-class BLASTP (mirrors scripts/03b_local_psiblast.py reference_classes():
    sequences of reference_neighbourhood_proteins.fasta, classed by the tsv category -- archaellin, T4P_pilin,
    flaF, flaG kept, everything else 'other'). USER 2026-11-15: no lab DUF7305/7308 references any more."""
    tsv = pd.read_csv(INTERIM / "reference_neighbourhood_proteins.tsv", sep="\t", dtype=str)
    cat = dict(zip(tsv["ref_id"], tsv["category"]))
    ids = [ln[1:].split()[0] for ln in (INTERIM / "reference_neighbourhood_proteins.fasta")
           .read_text(encoding="utf-8").splitlines() if ln.startswith(">")]
    grp = Counter(c if c in ("archaellin", "T4P_pilin", "flaF", "flaG") else "other" for c in map(cat.get, ids))
    return {"n_fasta": len(ids), "by_class": dict(grp)}


# --------------------------------------------------------------------------- #
# Figure
# --------------------------------------------------------------------------- #
def runs(order: list[str], rows: dict) -> list[dict]:
    """Runs of adjacent leaves (ring order) with the same colour: [{start, end (exclusive), colour, label}]."""
    out, i = [], 0
    for (col, lab), grp in itertools.groupby(order, key=lambda leaf: rows[leaf]):
        n = len(list(grp))
        out.append({"start": i, "end": i + n, "colour": col, "label": lab})
        i += n
    return out


def entries(classes: list[dict]) -> list[dict]:
    return [{"label": c["label"], "colour": c["colour"].lower(), "n": c["n"], "swatch": "square"} for c in classes]


def track_key_layout(font: Font, mot: dict) -> dict:
    """Key of the motility tracks (same type, sizes and spacing as lib.figure_kit keys): bold title with 'leaves' at
    the right; a header row with the three states (swatch + name; absent = a white swatch = the page background); one
    row per track, outer -> inner, with the leaves per state right-aligned under the state names."""
    rows = [(lab, [mot["counts"][name][s] for s in STATES]) for name, _, lab, _ in TRACKS]
    x = max(font.width(lab) for lab, _ in rows)
    cols = []
    for j, s in enumerate(STATES):
        head_w = SWATCH_PT + SWATCH_GAP_PT + font.width(s)
        num_w = max(font.width(f"{ns[j]:,}") for _, ns in rows)
        x0 = x + COL_GAP_PT
        cols.append({"state": s, "colour": STATE_COLOURS[s], "x0": x0, "x1": x0 + max(head_w, num_w)})
        x = cols[-1]["x1"]
    count_header = "leaves"
    w = max(x, font.width(TRACK_TITLE, PT_TEXT, "bold") + COL_GAP_PT + font.width(count_header))
    cap = font.cap()
    head_base = cap + ROW_PT
    row_base = [head_base + ROW_PT * (i + 1) for i in range(len(rows))]
    return {"w": w, "h": row_base[-1] + font.descent(), "title": TRACK_TITLE, "count_header": count_header,
            "rows": rows, "cols": cols, "base0": cap, "head_base": head_base, "row_base": row_base, "cap": cap}


def draw_track_key(ax, kl: dict, x: float, y: float):
    kw = {"fontsize": PT_TEXT, "color": INK, "va": "baseline", "clip_on": False, "zorder": 5}
    ax.text(x, y + kl["base0"], kl["title"], ha="left", fontweight="bold", **kw)
    ax.text(x + kl["w"], y + kl["base0"], kl["count_header"], ha="right", **{**kw, "color": INK2})
    for c in kl["cols"]:
        draw_swatch(ax, {"colour": c["colour"], "swatch": "square"}, x + c["x0"], y + kl["head_base"] - kl["cap"] / 2)
        ax.text(x + c["x0"] + SWATCH_PT + SWATCH_GAP_PT, y + kl["head_base"], c["state"], ha="left", **kw)
    for (lab, ns), b in zip(kl["rows"], kl["row_base"]):
        ax.text(x, y + b, lab, ha="left", **kw)
        for c, n in zip(kl["cols"], ns):
            ax.text(x + c["x1"], y + b, f"{n:,}", ha="right", **kw)


def track_key_texts(kl: dict) -> list[str]:
    return ([kl["title"], kl["count_header"]] + [c["state"] for c in kl["cols"]] + [lab for lab, _ in kl["rows"]]
            + [f"{n:,}" for _, ns in kl["rows"] for n in ns])


def page_layout(font: Font, mot: dict, phy: dict, structs: dict, width_mm: float, pt_per_subst: float) -> dict:
    """Circle on top (outer ring = page width minus margins); band below: [motility-track key over structure key]
    [phylum key over scale bar]."""
    W, M = width_mm * MM, MARGIN_MM * MM
    D = W - 2 * M
    kl_in = track_key_layout(font, mot)
    skl = key_layout(font, "Solved structure", structure_key_entries(structs), None)
    sl = scalebar_layout(font, pt_per_subst, W)
    w_left = max(kl_in["w"], skl["w"])
    h_left = kl_in["h"] + BLOCK_GAP_PT + skl["h"]
    best = None
    for ncol in (1, 2, 3, 4):
        kl = key_layout(font, "Phylum (outer ring)", entries(phy["classes"]), phy["n_leaves"], ncol=ncol)
        if w_left + 2 * BLOCK_GAP_PT + kl["w"] <= D and (best is None or kl["h"] < best["h"]):
            best = kl
    if best is None:
        raise SystemExit("phylum key does not fit next to the motility key")
    band_h = max(h_left, best["h"] + BLOCK_GAP_PT + sl["h"])
    y_band = M + D + BAND_GAP_MM * MM
    H = y_band + band_h + M
    if H > PAGE_MAX_H_MM * MM + 1e-6:
        raise SystemExit(f"page height {H / MM:.1f} mm > {PAGE_MAX_H_MM:.0f} mm")
    return {"W": W, "H": H, "M": M, "D": D, "unit_pt": (D / 2) / R_OUTER, "kl_in": kl_in, "kl_phy": best,
            "skl": skl, "sl": sl, "y_band": y_band, "pos_in": (M, y_band),
            "pos_struct": (M, y_band + kl_in["h"] + BLOCK_GAP_PT),
            "pos_bar": (W - M - sl["w"], y_band + best["h"] + BLOCK_GAP_PT), "pos_phy": (W - M - best["w"], y_band)}


def draw_track_labels(ax, sector, to_page, unit: float, font: Font, n_leaves: int,
                      rings: list | None = None) -> list[dict]:
    """Track names in the opening of the rings (centred in the gap, along the tangent, caps centred on the track);
    checked to fit the opening at the track's inner edge (with TRACK_LABEL_CLEAR_PT each side) and the track pitch.
    rings: [(name, text, key row, (r0, r1))], default TRACKS (step 14d adds its category rings, 2026-11-29)."""
    rings = TRACKS if rings is None else rings
    a, b = sector.x_to_rad(0), sector.x_to_rad(n_leaves)
    gap = 2 * math.pi - abs(b - a)
    th = max(a, b) + gap / 2
    cap = font.cap(TRACK_LABEL_PT)
    radii = sorted(r for *_, r in rings)
    min_sep = min(radii[k + 1][0] - radii[k][1] for k in range(len(radii) - 1))
    out = []
    for name, text, _, (r0, r1) in rings:
        w = font.width(text, TRACK_LABEL_PT)
        avail = gap * r0 * unit
        if w + 2 * TRACK_LABEL_CLEAR_PT > avail or cap > (r1 - r0 + min_sep) * unit:
            raise SystemExit(f"track label {text!r} ({w:.1f} x {cap:.1f} pt) does not fit the ring opening "
                             f"({avail:.1f} pt) or the track pitch")
        rm = (r0 + r1) / 2
        d = np.subtract(to_page(th + 1e-3, rm), to_page(th - 1e-3, rm))
        ang = math.degrees(math.atan2(-d[1], d[0]))
        ang = ang - 180 if ang > 90 else (ang + 180 if ang <= -90 else ang)
        xb, yb = to_page(th, rm - cap / 2 / unit)          # baseline cap/2 inwards: caps centred on the track
        ax.text(xb, yb, text, ha="center", va="baseline", rotation=ang, rotation_mode="anchor",
                fontsize=TRACK_LABEL_PT, color=INK, clip_on=False, zorder=6)
        out.append({"track": name, "text": text, "size_pt": TRACK_LABEL_PT, "width_pt": round(w, 2),
                    "opening_pt_at_inner_edge": round(avail, 2), "rotation_deg": round(ang, 3),
                    "centre_angle_deg_from_north": round(math.degrees(th), 3)})
    return out


# Drawing pieces, shared with step 14d (2026-11-29: Fig_archaellin_tree_circular_annotated draws the SAME tree with
# the same geometry, rotation and scale; only the rings and branch colours differ). draw_circular calls them in the
# original order, so this figure's files stay byte-identical.
def init_tree(mid_nwk: Path) -> tuple:
    """pyCirclize tree of the midpoint-rooted Newick: ladderized, leaves evenly over START_DEG..END_DEG, radii TREE_R,
    neutral branches. Returns (circos, tv, leaf order, sector)."""
    circos, tv = Circos.initialize_from_tree(str(mid_nwk), start=START_DEG, end=END_DEG, r_lim=TREE_R,
                                             leaf_label_size=0, align_leaf_label=False, ladderize=True,
                                             line_kws={"lw": BRANCH_PT, "color": BRANCH_COLOUR})
    return circos, tv, list(tv.leaf_labels), circos.sectors[0]


def add_motility_tracks(sector, order: list[str], mot: dict) -> dict:
    """The three motility tracks (TRACKS radii): hairline frame behind, one rectangle per run of present / absent
    leaves (not-assessable leaves are not drawn)."""
    ring_runs = {}
    for name, _, _, r_lim in TRACKS:
        track = sector.add_track(r_lim)
        track.rect(0, len(order), fc="none", ec=TRACK_FRAME.lower(), lw=TRACK_FRAME_PT, zorder=0.99)  # frame, behind
        rows = {lf: (STATE_COLOURS[s], s) for lf, s in mot["states"][name].items()}
        ring_runs[name] = [r for r in runs(order, rows) if r["label"] != NOT_ASSESSABLE]
        for r in ring_runs[name]:
            track.rect(r["start"], r["end"], fc=r["colour"].lower(), ec="none", lw=0)
    return ring_runs


def add_ring(sector, order: list[str], rows: dict, r_lim: tuple[float, float]) -> list[dict]:
    """A categorical ring: one rectangle per run of adjacent leaves of the same colour (every leaf drawn)."""
    track = sector.add_track(r_lim)
    rr = runs(order, rows)
    for r in rr:
        track.rect(r["start"], r["end"], fc=r["colour"].lower(), ec="none", lw=0)
    return rr


def place_circle(circos, g: dict) -> dict:
    """Page (new_page) with the polar axes of the circle: outer ring edge R_OUTER = half the page width minus the
    margins (g['unit_pt']), centre at (W / 2, M + D / 2); the overlay axes on top. Checks the centre."""
    W, H, unit = g["W"], g["H"], g["unit_pt"]
    fig, ax = new_page(W, H)
    side = 2 * R_AXES * unit
    cx, cy = W / 2, g["M"] + g["D"] / 2                                   # circle centre, pt from top-left
    pax = fig.add_axes(((cx - side / 2) / W, 1 - (cy + side / 2) / H, side / W, side / H), projection="polar")
    circos.plotfig(ax=pax)
    ax.set_zorder(pax.get_zorder() + 1)          # overlay (keys, circles, labels) above the tree
    ax.patch.set_visible(False)
    to_page = lambda th, r: (lambda d: (d[0] * 72 / fig.dpi, H - d[1] * 72 / fig.dpi))(  # noqa: E731
        pax.transData.transform((th, r)))
    pc = to_page(0.0, 0.0)
    if abs(pc[0] - cx) > 0.01 or abs(pc[1] - cy) > 0.01:
        raise SystemExit(f"polar centre {pc} != page centre {(cx, cy)}")
    return {"fig": fig, "ax": ax, "pax": pax, "to_page": to_page, "cx": cx, "cy": cy}


def add_structures(p: dict, tv, structs: dict, font: Font, g: dict) -> tuple:
    """Solved-structure circles at the leaf tips, labels inside the tree disc (not on the tracks, rings or keys).
    Returns (fills per colour, labels, points)."""
    ax, pax, to_page, cx, cy = p["ax"], p["pax"], p["to_page"], p["cx"], p["cy"]
    W, H, unit = g["W"], g["H"], g["unit_pt"]
    spts = []
    for leaf, rec in sorted(structs.items()):
        x, r = tv.name2xr[leaf]
        spts.append((*to_page(tv.track.x_to_rad(x), r), rec))
    fills = draw_structure_circles(ax, spts)
    r_struct = (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    segs = []
    for v, fc, alpha in drawn_patches(pax):
        if alpha == 0 and v[:, 1].max() <= TREE_R[1] + 1e-9:
            q = np.array([to_page(th, r) for th, r in v])
            segs.append(np.column_stack([q[:-1], q[1:]]))
    occ_soft = occupancy(np.vstack(segs), np.zeros((0, 3)), W, H)
    occ_hard = occupancy(np.zeros((0, 4)), np.array([(x, y, r_struct + 0.5) for x, y, _ in spts]), W, H)
    yy, xx = np.mgrid[0:occ_hard.shape[0], 0:occ_hard.shape[1]]
    r_tracks_in = min(r[0] for *_, r in TRACKS)
    occ_hard |= np.hypot(xx + 0.5 - cx, yy + 0.5 - cy) >= (r_tracks_in - 1.0) * unit   # tracks, rings and outside
    items = [{"text": rec["short"], "pts": [(x, y)], "r": r_struct, "kind": "structure", "box": True,
              "leader_after": 2.0} for x, y, rec in spts]
    labels = place_labels(items, occ_hard, occ_soft, font, W, H, g["M"], (cx, cy), LABEL_PT)
    draw_labels(ax, labels, LABEL_PT)
    return fills, labels, spts


def track_slivers(mot: dict, order: list[str], sector, to_page) -> dict:
    """PNG check points (page pt): centres of one-leaf runs between two empty (not-assessable) leaves, and of empty
    leaves between empty leaves (must stay background), per track at the track's mid radius."""
    slivers = {}
    for name, _, _, (r0, r1) in TRACKS:
        st = [mot["states"][name][lf] for lf in order]
        pts = {PRESENT: [], NOT_ASSESSABLE: [], ABSENT: []}
        for i in range(1, len(st) - 1):
            if st[i - 1] == NOT_ASSESSABLE and st[i + 1] == NOT_ASSESSABLE:
                pts[st[i]].append(to_page(sector.x_to_rad(i + 0.5), (r0 + r1) / 2))
        slivers[name] = pts
    return slivers


def draw_circular(mid_nwk: Path, mot: dict, phy: dict, structs: dict, font: Font, width_mm: float) -> dict:
    circos, tv, order, sector = init_tree(mid_nwk)
    ring_runs = add_motility_tracks(sector, order, mot)
    ring_runs["phylum"] = add_ring(sector, order, phy["rows"], RING_PHYLUM_R)
    W_mm = width_mm
    unit_guess = ((W_mm - 2 * MARGIN_MM) * MM / 2) / R_OUTER
    g = page_layout(font, mot, phy, structs, W_mm, (TREE_R[1] - TREE_R[0]) / tv.max_tree_depth * unit_guess)
    p = place_circle(circos, g)
    ax, unit = p["ax"], g["unit_pt"]
    draw_track_key(ax, g["kl_in"], *g["pos_in"])
    draw_key(ax, g["skl"], *g["pos_struct"])
    draw_key(ax, g["kl_phy"], *g["pos_phy"])
    bar_x = draw_scalebar(ax, *g["pos_bar"], g["sl"])
    fills, labels, spts = add_structures(p, tv, structs, font, g)
    track_labels = draw_track_labels(ax, sector, p["to_page"], unit, font, len(order))
    slivers = track_slivers(mot, order, sector, p["to_page"])
    return {"fig": p["fig"], "pax": p["pax"], "tv": tv, "order": order, "runs": ring_runs, "g": g, "bar_x": bar_x,
            "centre_pt": (p["cx"], p["cy"]), "structure_fills": fills, "labels": labels, "structure_points": spts,
            "sector": sector, "track_labels": track_labels, "slivers": slivers}


def layout_fingerprint(res: dict) -> dict:
    """What makes two circular figures of this tree the SAME picture (USER 2026-11-23): leaf order around the circle,
    the drawn branch geometry (every tree-line vertex in (theta, r)), the radius limits and the page scale/centre.
    Step 14d compares its own with this step's manifest."""
    import hashlib
    order_sha = hashlib.sha256("\n".join(res["order"]).encode()).hexdigest()
    verts = sorted(tuple(np.round(v, 9).ravel()) for v, fc, alpha in drawn_patches(res["pax"])
                   if alpha == 0 and v[:, 1].max() <= TREE_R[1] + 1e-9)
    geo_sha = hashlib.sha256(repr(verts).encode()).hexdigest()
    g = res["g"]
    return {"leaf_order_sha256": order_sha, "branch_geometry_sha256": geo_sha, "n_branch_lines": len(verts),
            "start_end_deg": [START_DEG, END_DEG], "tree_r_lim": list(TREE_R), "r_outer": R_OUTER,
            "page_w_pt": round(g["W"], 6), "unit_pt": round(g["unit_pt"], 9),
            "centre_pt": [round(c, 6) for c in res["centre_pt"]], "first_leaves": res["order"][:3]}


def drawn_patches(pax) -> list[tuple[np.ndarray, str, float]]:
    """(vertices in (theta, r), face colour hex or 'none', face alpha) of every patch drawn on the polar axes."""
    out = []
    for coll in pax.collections:
        if isinstance(coll, PatchCollection):
            fcs = coll.get_facecolors()
            for k, p in enumerate(coll.get_paths()):
                fc = fcs[k % len(fcs)] if len(fcs) else (0, 0, 0, 0)
                out.append((p.vertices, to_hex(fc), float(fc[3])))
    for p in pax.patches:
        fc = p.get_facecolor()
        out.append((p.get_path().vertices, to_hex(fc), float(fc[3])))
    return out


def check_tracks(patches: list, res: dict, mot: dict, n_leaves: int, rad_per_leaf: float) -> dict:
    """Motility tracks from the drawn rectangles: the colour covering each leaf (ring order) = its state's colour
    (not assessable = not covered), no rectangle overlaps another, one rectangle per run, leaves per state = the key;
    one unfilled frame per track spanning all leaves."""
    sector, order = res["sector"], res["order"]
    rad0 = min(sector.x_to_rad(0), sector.x_to_rad(n_leaves))
    col_state = {STATE_COLOURS[s].upper(): s for s in (PRESENT, ABSENT)}
    out = {}
    for name, _, _, (r0, r1) in TRACKS:
        drawn = np.full(n_leaves, NOT_ASSESSABLE, dtype=object)
        n_rects = n_frames = 0
        for v, fc, alpha in patches:
            if abs(v[:, 1].min() - r0) > 1e-9 or abs(v[:, 1].max() - r1) > 1e-9:
                continue
            ab = (np.array([v[:, 0].min(), v[:, 0].max()]) - rad0) / rad_per_leaf
            if alpha == 0:                                   # the hairline frame (no fill)
                if np.abs(ab - [0, n_leaves]).max() > 1e-6:
                    raise SystemExit(f"track {name}: the frame covers leaves {ab}, not 0..{n_leaves}")
                n_frames += 1
                continue
            if np.abs(ab - np.round(ab)).max() > 1e-6 or fc.upper() not in col_state:
                raise SystemExit(f"track {name}: a rectangle covers leaves {ab} in colour {fc}")
            a, b = (int(x) for x in np.round(ab))
            if (drawn[a:b] != NOT_ASSESSABLE).any():
                raise SystemExit(f"track {name}: rectangles overlap at leaves {a}..{b}")
            drawn[a:b] = col_state[fc.upper()]
            n_rects += 1
        if n_frames != 1:
            raise SystemExit(f"track {name}: {n_frames} frames drawn")
        expected = np.array([mot["states"][name][lf] for lf in order], dtype=object)
        if (drawn != expected).any():
            raise SystemExit(f"track {name}: {int((drawn != expected).sum())} leaves drawn in another state")
        if n_rects != len(res["runs"][name]):
            raise SystemExit(f"track {name}: {n_rects} rectangles drawn for {len(res['runs'][name])} runs")
        per_state = {s: int((drawn == s).sum()) for s in STATES}
        if per_state != mot["counts"][name] or sum(per_state.values()) != n_leaves:
            raise SystemExit(f"track {name}: drawn {per_state} != table {mot['counts'][name]}")
        out[name] = {"r_lim": [r0, r1], "rectangles": n_rects, "leaves_per_state": per_state}
    return out


def png_track_check(png: Path, slivers: dict, W: float, H: float, px: tuple[int, int]) -> dict:
    """In the written PNG: the darkest pixel within +/-1 px of the centre of every one-leaf green or red run between
    two empty (not-assessable) leaves, as contrast against the background; it must reach MIN_PNG_SLIVER_CONTRAST.
    Empty leaves between empty leaves must be pure background at their centre."""
    a = np.asarray(Image.open(png).convert("RGB")).astype(float) / 255
    lin = np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)
    lum = lin @ np.array([0.2126, 0.7152, 0.0722])
    bg = luminance(PAGE_BG)
    sx, sy = (px[0] + 0.01) / W, (px[1] + 0.01) / H
    out = {}
    for name, pts in slivers.items():
        rec = {}
        for s, p in pts.items():
            if not p:
                rec[s] = {"n": 0}
                continue
            ij = [(int(y * sy), int(x * sx)) for x, y in p]
            darkest = np.array([lum[i - 1:i + 2, j - 1:j + 2].min() for i, j in ij])
            centre = np.array([lum[i, j] for i, j in ij])
            c_dark = (np.maximum(darkest, bg) + 0.05) / (np.minimum(darkest, bg) + 0.05)
            rec[s] = {"n": len(p), "contrast_min": round(float(c_dark.min()), 3),
                      "contrast_median": round(float(np.median(c_dark)), 3),
                      "centre_pixel_luminance_max": round(float(centre.max()), 4)}
            if s != NOT_ASSESSABLE and c_dark.min() < MIN_PNG_SLIVER_CONTRAST:
                raise SystemExit(f"track {name}: a one-leaf {s} sliver renders at contrast {c_dark.min():.2f} "
                                 f"< {MIN_PNG_SLIVER_CONTRAST} in the PNG")
            if s == NOT_ASSESSABLE and centre.min() < bg - 1e-9:
                raise SystemExit(f"track {name}: a not-assessable leaf is not background in the PNG")
        out[name] = rec
    return out


def check_drawing(res: dict, mid_tree, mot: dict, phy: dict | None, n_leaves: int, fig_dpi: float,
                  rings_spec: list | None = None) -> dict:
    """Ring leaf counts per colour (default: the phylum ring; step 14d passes its rings as [(name, r_lim, table)]) and
    motility-track states from the drawn rectangles; scale from the drawn branches and the polar axes."""
    pax, g = res["pax"], res["g"]
    patches = drawn_patches(pax)
    rad_per_leaf = math.radians(END_DEG - START_DEG) / n_leaves
    tracks = check_tracks(patches, res, mot, n_leaves, rad_per_leaf)
    rings = {}
    # rings_spec None = the phylum ring; [] = no categorical ring (step 14e, 2026-12-06: motility tracks only)
    for name, (r0, r1), table in (rings_spec if rings_spec is not None else [("phylum", RING_PHYLUM_R, phy)]):
        per_colour, n_rects = Counter(), 0
        for v, fc, alpha in patches:
            if alpha > 0 and abs(v[:, 1].min() - r0) < 1e-9 and abs(v[:, 1].max() - r1) < 1e-9:
                k = (v[:, 0].max() - v[:, 0].min()) / rad_per_leaf
                if abs(k - round(k)) > 1e-6:
                    raise SystemExit(f"{name} ring: a rectangle covers {k} leaves")
                per_colour[fc.upper()] += int(round(k))
                n_rects += 1
        expected = {c["colour"]: c["n"] for c in table["classes"]}
        if dict(per_colour) != expected:
            raise SystemExit(f"{name} ring: drawn leaves per colour {dict(per_colour)} != dataset {expected}")
        if n_rects != len(res["runs"][name]):
            raise SystemExit(f"{name} ring: {n_rects} rectangles drawn for {len(res['runs'][name])} runs")
        rings[name] = {"rectangles": n_rects, "leaves_per_colour": dict(per_colour)}
    # branches: radius of the root and of the deepest leaf on the drawn branch lines
    rs = np.concatenate([v[:, 1] for v, fc, alpha in patches if alpha == 0 and v[:, 1].max() <= TREE_R[1] + 1e-9])
    depths = mid_tree.depths()
    d_range = max(depths.values()) - min(depths.values())
    units_per_subst = (rs.max() - rs.min()) / d_range
    p = pax.transData.transform([(0.3, 0.0), (0.3, R_AXES)])
    pt_per_unit = float(np.hypot(*(p[1] - p[0]))) * 72 / fig_dpi / R_AXES
    measured = units_per_subst * pt_per_unit
    sl = g["sl"]
    bar_pt = res["bar_x"][1] - res["bar_x"][0]
    scale = {"drawn_r_root": float(rs.min()), "drawn_r_deepest_leaf": float(rs.max()), "tree_depth_subst": d_range,
             "radius_units_per_subst": units_per_subst, "pt_per_radius_unit_measured": pt_per_unit,
             "pt_per_radius_unit_layout": g["unit_pt"], "pt_per_subst_measured": measured,
             "pt_per_subst_scalebar": sl["pt_per_unit"], "scalebar_value": sl["value"], "scalebar_length_pt": bar_pt,
             "scalebar_length_mm": bar_pt / MM}
    if abs(measured / sl["pt_per_unit"] - 1) > REL_TOL or abs(bar_pt / (sl["value"] * measured) - 1) > REL_TOL:
        raise SystemExit(f"scale bar disagrees with the drawing: {scale}")
    return {"rings": rings, "tracks": tracks, "scale": scale}


# --------------------------------------------------------------------------- #
# Legend text
# --------------------------------------------------------------------------- #
def funnel_value(fc: pd.DataFrame, stage: str) -> int | None:
    r = fc.loc[fc["stage"] == stage, "n_sequences"]
    return int(r.iloc[0]) if len(r) else None


NUMBER_WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}


def stage_phrase(s: dict, nterm: int, ev_txt: str) -> str | None:
    """Noun phrase for one funnel filter of the tree set (None = the filter removed nothing by design)."""
    name = s["name"]
    if name == "exclude_incomplete_sequences":
        return "no unknown residue in the signal peptide and α1 helix and an intact N-terminus (sequence quality)"
    if name == "exclude_multi_copy_helix":
        return "a single copy of the signal peptide and α1 helix"
    if name == "exclude_curated_artefacts":
        n = len(s.get("excluded") or [])
        return f"not one of {n:,} protein {plural(n, 'record')} excluded after manual review" if n else None
    if name == "helix_coverage":
        return (f"a best HSP covering at least {float(s['min']):.0%} of the signal peptide + α1-helix query "
                f"({nterm} aa, the seed's master sequence)")
    if name == "reference_class":
        return f"a best full-length BLASTP match (E ≤ {ev_txt}) to an archaellin of the reference set"
    raise SystemExit(f"no legend wording for funnel stage {name!r}; add it to stage_phrase()")


def legend_common(cfg, tree, mot, refs, fc, m07, m08, m03b, m11) -> dict:
    """Legend paragraphs shared with step 14d: tree set (p_set), alignment and tree (p_tree), motility tracks (p_mot),
    and the facts behind them."""
    t07 = m07["stats"]["trees"][tree]
    red = m07["stats"]["redundancy"][tree]
    st08 = m08["stats"]
    n_leaves = mot["n_leaves"]
    stages = {s["name"]: s for s in m07["params"]["funnel"]["stages"]}
    ev = re.search(r"E <= ([0-9.eE-]+)", m03b["params"].get("best_ref_class", ""))
    ev_txt = sci(float(ev.group(1))) if ev else "?"
    n_hits = funnel_value(fc, "funnel_input") or m07["stats"]["n_input"]
    n_pass = funnel_value(fc, f"tree_{tree}_passing_filters") or t07["n_by_reference_class"]
    n_forced = int(t07.get("n_forced") or 0)
    n_total = t07["n_total"]
    if red.get("enabled"):
        raise SystemExit("this legend is written for a tree without redundancy reduction (USER 2026-11-24)")
    if n_total != n_leaves or red["n_input"] != n_leaves or red["n_clusters"] != n_leaves:
        raise SystemExit(f"07 manifest ({n_total} sequences, {red['n_clusters']} clusters) != {n_leaves} leaves")
    # the tree's filters in funnel order: its stages, then the reference class (best_ref_class list)
    order = list(t07.get("stages", []))
    if isinstance(t07.get("best_ref_class"), list):
        if t07["best_ref_class"] != ["archaellin"]:
            raise SystemExit(f"legend wording is for best_ref_class [archaellin], not {t07['best_ref_class']}")
        order.append("reference_class")
    removed, prev = {}, n_hits
    for name in order:
        cur = funnel_value(fc, f"filter_{name}")
        if cur is None:
            removed = None
            break
        removed[name], prev = prev - cur, cur
    if removed is not None and prev != n_pass:
        log.warning("funnel filter rows do not end at %d (tree set): per-filter counts left out of the legend", n_pass)
        removed = None
    facts = {"n_hits": n_hits, "n_pass": n_pass, "n_forced": n_forced, "n_leaves": n_leaves,
             "removed_per_filter": removed}
    kb = int(cfg["genomic_context"]["window_bp"]) // 1000
    gap = cfg["genomic_context"]["archaellin_cluster_max_gap_genes"]
    nterm = nterm_region_length(cfg)
    parts = []
    for sname in order:
        ph = stage_phrase(stages[sname], nterm, ev_txt)
        if ph is None:
            continue
        if removed is not None:
            n_rm = f"{removed[sname]:,} removed"
            ph = ph[:-1] + f"; {n_rm})" if ph.endswith(")") else ph + f" ({n_rm})"
        parts.append(ph)
    joined = parts[0] if len(parts) == 1 else "; ".join(parts[:-1]) + "; and " + parts[-1]
    rc = refs["by_class"]
    disp = {"archaellin": "archaellins", "T4P_pilin": "type IV pilins", "flaF": "FlaF", "flaG": "FlaG"}
    rparts = [f"{rc[k]:,} {disp[k]}" for k in ("archaellin", "T4P_pilin", "flaF", "flaG") if rc.get(k)]
    if rc.get("other"):
        rparts.append(f"{rc['other']:,} other archaellum, chemotaxis and related proteins")
    p_set = (f"Of the {n_hits:,} proteins found by iterative PSI-BLAST against archaeal proteins (see Methods), the "
             f"tree contains all {n_pass:,} that pass {NUMBER_WORDS.get(len(parts), len(parts))} "
             f"{plural(len(parts), 'filter')}: {joined}. The reference set holds {refs['n_fasta']:,} proteins "
             f"({'; '.join(rparts)}). Sequences are included irrespective of genomic context: the motility context "
             "is an annotation, not a filter. Identical sequences were merged before the search (one leaf per unique "
             "sequence); no further redundancy reduction was applied.")
    if n_forced:
        p_set += (f" In addition, {n_forced:,} reference {plural(n_forced, 'archaellin')} of known structure "
                  f"{'was' if n_forced == 1 else 'were'} added outside these filters.")
    muscle_v = re.search(r"muscle (\d+(?:\.\d+)+)", m08["params"]["muscle"], re.I)
    ft_v = re.search(r"FastTree (\d+(?:\.\d+)+)", m08["params"]["fasttree"])
    trim = st08["trimming"]
    model = st08["fasttree"]["model_line"]
    cat_n = re.search(r"CAT approximation with (\d+) rate categories", model)
    sup_n = re.search(r"SH-like (\d+)", st08["fasttree"].get("support_line", ""))
    args = m08["params"]["fasttree_args"]
    gamma = "-gamma" in args
    model_name = "LG" if ("Le-Gascuel" in model or "-lg" in args) else model
    p_tree = (f"Full-length sequences were aligned with MUSCLE {muscle_v.group(1) if muscle_v else '?'} "
              f"({st08['muscle_mode']}); alignment columns with more than {trim['max_gap_fraction']:.0%} gaps were "
              f"removed ({trim['columns_after']:,} of {trim['columns_before']:,} columns kept). The tree was inferred "
              f"with FastTree {ft_v.group(1) if ft_v else '?'} ({model_name} model, CAT approximation with "
              f"{cat_n.group(1) if cat_n else '?'} rate categories"
              + (", branch lengths rescaled under a discrete Gamma model with 20 rate categories" if gamma else "")
              + f"; options {' '.join(args)}); the midpoint-rooted copy was made with Biopython (Bio.Phylo).")
    if sup_n:
        p_tree += f" SH-like local supports ({int(sup_n.group(1)):,} resamples) were computed but are not shown."
    ws = m11["stats"]["window_status"]
    n_nocds = len(mot["no_cds_leaves"])
    p_mot = (f"Motility context (three inner tracks, outer to inner): FlaH, a flaH gene within ±{kb} kb of the "
             f"sequence's gene; tandem, another archaellin gene in the same gene cluster (at most {gap} other genes "
             "apart); Che, a chemotaxis gene (a Che protein including CheY, or a methyl-accepting chemotaxis protein) "
             f"within ±{kb} kb (criteria evaluated on the genome region of each sequence's gene in NCBI records; see "
             "Methods). Each track is green where the criterion is met, red where it is not met and its absence was "
             "checked, and empty (white, within the thin outline of the track) where it could not be assessed. An "
             f"absence was checked when the ±{kb} kb window lies inside the contig (full genomic context, "
             f"{ws.get(WINDOW_FULL, 0):,} sequences); when a contig end falls inside the window (partial context, "
             f"{ws.get(WINDOW_TRUNCATED, 0):,} sequences) a missing gene may lie beyond the contig end, and the track "
             f"is left empty. All three tracks are empty for the {ws.get(WINDOW_NONE, 0):,} sequences without a "
             "genome location (a UniParc sequence without an NCBI protein record, or no NCBI gene location)"
             + (f" and for the {n_nocds:,} {plural(n_nocds, 'sequence')} whose genome region holds no annotated gene"
                if n_nocds else "") + ".")
    return {"p_set": p_set, "p_tree": p_tree, "p_mot": p_mot, "facts": facts}


def build_legend(cfg, tree, mot, phy, refs, fc, m07, m08, m03b, m11, scale_label, mid_nwk, nwk,
                 table_name) -> tuple[str, dict]:
    n_leaves = mot["n_leaves"]
    common = legend_common(cfg, tree, mot, refs, fc, m07, m08, m03b, m11)
    p_set, p_tree, p_mot, facts = common["p_set"], common["p_tree"], common["p_mot"], common["facts"]
    title = ("Approximate maximum-likelihood tree of all archaellin-class sequences found by the search, with their "
             "motility-associated genomic context and phylum.")
    p_show = (f"Circular display of the approximate maximum-likelihood tree (FastTree) of {n_leaves:,} protein "
              "sequences; branch lengths are to scale in the radial direction (scale bar, "
              f"{scale_label}), and clades are ladderized. FastTree infers an unrooted tree: for this display it "
              "was rooted at the midpoint of its longest leaf-to-leaf path, so the position of the root implies "
              "nothing about ancestry. Each leaf is one unique sequence (no redundancy reduction). Three thin inner "
              "tracks, motility-associated genomic context of the sequence's gene (outer to inner: FlaH, tandem, "
              "Che); outer ring, NCBI Taxonomy phylum of its organism (keys: number of leaves per category). Leaf "
              "labels are not shown.")
    p_phy = ("Phylum: the nine most frequent phyla are coloured; all other phyla are grouped as \"other phyla\"; "
             "\"no data\", no phylum available.")
    short = {name: text for name, text, *_ in TRACKS}
    p_n = ("Leaves per track (present / absent / not assessable): "
           + "; ".join(f"{short[n]} {c[PRESENT]:,} / {c[ABSENT]:,} / {c[NOT_ASSESSABLE]:,}"
                       for n, c in mot["counts"].items())
           + f"; at least one criterion met, {mot['n_any_criterion']:,}; not assessable on all three tracks, "
           f"{mot['not_assessable_on_all_tracks']:,}. Leaves per phylum: "
           + "; ".join(f"{c['label']} {c['n']:,}" for c in phy["classes"]) + f" (total {n_leaves:,}).")
    p_src = (f"Source data: tree {mid_nwk.name} (midpoint-rooted copy of {nwk.name}; results/tree/{tree}/); per-leaf "
             f"annotations {table_name} (results/tables/; tracks = columns has_FlaH_locus, has_tandem_archaellin and "
             "has_chemotaxis_gene with window_status, identical to step 11's table; outer ring = column phylum); the "
             "genome regions without an annotated gene from "
             f"{mot['neighbourhood_file'].replace(chr(92), '/')} (the gene list the tandem calls were made from). "
             f"Drawn with pyCirclize {pycirclize.__version__} and matplotlib {matplotlib.__version__}.")
    text = "\n\n".join([f"Supplementary Figure SY. {title}", p_show, p_mot, p_phy, p_set, p_tree, p_n, p_src]) + "\n"
    return text, facts


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.parse_args()
    cfg = load_config()
    tree = cfg["motility_annotation"]["tree"]
    width_mm = float(cfg["figures"]["supp_width_mm"])
    tdir = RESULTS / "tree" / tree
    base = tree_base(tree)
    nwk, mid_nwk = tdir / f"{base}.nwk", tdir / f"{base}.midpoint.nwk"

    # 1. trees, leaves, ring data
    t_unr, t_mid = Phylo.read(nwk, "newick"), Phylo.read(mid_nwk, "newick")
    leaves = [c.name for c in t_mid.get_terminals()]
    lm_ids = pd.read_csv(tdir / "leaf_map.tsv", sep="\t", dtype=str, usecols=["leaf_id"])["leaf_id"].tolist()
    if len(set(leaves)) != len(leaves) or set(leaves) != {c.name for c in t_unr.get_terminals()} \
            or set(leaves) != set(lm_ids) or len(lm_ids) != len(leaves):
        raise SystemExit("leaves differ between the midpoint Newick, the unrooted Newick and leaf_map.tsv")
    exp = cfg["funnel"]["trees"][tree].get("expected_n_leaves")
    if exp is not None and len(leaves) != int(exp):
        raise SystemExit(f"{len(leaves)} leaves, config expected_n_leaves {exp}")
    len_unr, len_mid = t_unr.total_branch_length(), t_mid.total_branch_length()
    if abs(len_unr - len_mid) > 1e-6 * len_unr:
        raise SystemExit(f"total branch length differs: unrooted {len_unr}, midpoint {len_mid}")
    log.info("trees: %s (drawn) and %s, %d leaves, total branch length %.6f / %.6f", rel(mid_nwk), rel(nwk),
             len(leaves), len_mid, len_unr)
    df = la.read_leaf_table(tree, cfg, leaves)
    views = la.leaf_views(df, cfg)
    m11 = json.loads((MANIFESTS / "11_archaellin_motility_table.json").read_text(encoding="utf-8"))
    mot = motility_tracks(df, leaves, cfg, m11, tree)
    phy = view_table(views["phylum"], leaves, df["leaf_id"].tolist())
    colours = track_colour_checks(phy)
    log.info("track colours: %s", colours)
    refs = reference_set()
    structs = la.structure_leaves(df)
    if set(structs) - set(leaves):
        raise SystemExit(f"structure leaves not in the tree: {set(structs) - set(leaves)}")

    # 2. figure
    font = Font(log)
    log.info("font used: %s (%s; bold %s)", font.family, font.path, font.path_bold)
    rc = setup_matplotlib(font, STEP)
    res = draw_circular(mid_nwk, mot, phy, structs, font, width_mm)
    order, g = res["order"], res["g"]
    if len(order) != len(leaves) or set(order) != set(leaves) or len(set(order)) != len(order):
        raise SystemExit("ring order does not contain every leaf exactly once")
    chk = check_drawing(res, t_mid, mot, phy, len(leaves), res["fig"].dpi)
    key_counts = {c["colour"]: c["n"] for c in phy["classes"]}
    if key_counts != chk["rings"]["phylum"]["leaves_per_colour"] or sum(key_counts.values()) != len(leaves):
        raise SystemExit("phylum key counts differ from the ring or do not add up to the leaves")
    key_tracks = {name: dict(zip(STATES, ns)) for (name, *_), (_, ns) in zip(TRACKS, g["kl_in"]["rows"])}
    if key_tracks != {n: t["leaves_per_state"] for n, t in chk["tracks"].items()}:
        raise SystemExit(f"motility key {key_tracks} differs from the drawn tracks")
    log.info("rings: %s", chk["rings"])
    log.info("tracks: %s", chk["tracks"])
    log.info("scale: %s", chk["scale"])
    out_dir = RESULTS / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = {ext: out_dir / f"{BASENAME}.{ext}" for ext in ("svg", "png")}
    out_legend = out_dir / f"{BASENAME}_legend.txt"
    px = save_outputs(res["fig"], out, g["W"], g["H"], BASENAME, STEP)
    ver = verify_outputs(out, g["W"], g["H"], px,
                         track_key_texts(g["kl_in"]) + key_texts(g["kl_phy"]) + key_texts(g["skl"])
                         + [g["sl"]["label"]] + [lb["text"] for lb in res["labels"]]
                         + [lb["text"] for lb in res["track_labels"]])
    png_tracks = png_track_check(out["png"], res["slivers"], g["W"], g["H"], px)
    log.info("PNG track check: %s", png_tracks)
    expect = dict(res["structure_fills"])
    for e in [e for c in g["skl"]["spec"] for e in c["entries"]]:
        expect[e["colour"].upper()] = expect.get(e["colour"].upper(), 0) + 1
    ver["svg_markers_per_colour"] = svg_use_colours(out["svg"])
    if ver["svg_markers_per_colour"] != expect or len(res["structure_points"]) != len(structs):
        raise SystemExit(f"structure circles in the SVG {ver['svg_markers_per_colour']} != expected {expect}")
    log.info("verified: %s", ver)

    # 3. legend
    fc = pd.read_csv(RESULTS / "funnel" / "funnel_counts.tsv", sep="\t")
    m07 = json.loads((MANIFESTS / "07_funnel_filter.json").read_text(encoding="utf-8"))
    m08 = json.loads((MANIFESTS / f"08_msa_tree_{tree}.json").read_text(encoding="utf-8"))
    m03b = json.loads((MANIFESTS / "03b_local_psiblast.json").read_text(encoding="utf-8"))
    table = la.leaf_table_path(tree, cfg)
    legend, facts = build_legend(cfg, tree, mot, phy, refs, fc, m07, m08, m03b, m11, g["sl"]["label"], mid_nwk, nwk,
                                 table.name)
    legend = legend.rstrip("\n") + "\n\n" + structure_sentence(structs, table.name) + "\n"
    out_legend.write_text(legend, encoding="utf-8")

    # 4. manifest
    geo = {"page_w_mm": g["W"] / MM, "page_h_mm": g["H"] / MM, "margin_mm": MARGIN_MM,
           "circle_diameter_mm": g["D"] / MM, "mm_per_radius_unit": g["unit_pt"] / MM,
           "key_band_top_mm": g["y_band"] / MM, "phylum_key_columns": g["kl_phy"]["ncol"],
           "scalebar_label": g["sl"]["label"], "scalebar_length_mm": chk["scale"]["scalebar_length_mm"],
           "ring_width_mm_per_leaf_outer": math.radians(END_DEG - START_DEG) * RING_PHYLUM_R[1] * g["unit_pt"]
           / MM / len(leaves)}
    params = {"tree": tree, "newick_drawn": rel(mid_nwk), "newick_unrooted": rel(nwk), "width_mm": width_mm,
              "dpi": DPI, "margin_mm": MARGIN_MM, "start_end_deg": [START_DEG, END_DEG], "ladderize": True,
              "align_leaf_label": False, "leaf_label_size": 0, "tree_r_lim": TREE_R, "ring_r_lim":
              {**{f"motility_{name}": r for name, *_, r in TRACKS}, "phylum": RING_PHYLUM_R},
              "branch_lw_pt": BRANCH_PT, "branch_colour": BRANCH_COLOUR,
              "structure_markers": __import__("lib.figure_kit", fromlist=["x"]).STRUCT_MARKER_PARAMS,
              "motility_tracks": {"order_outer_to_inner": [name for name, *_ in TRACKS],
                                  "columns": {name: col for name, col in CRITERIA},
                                  "state_colours": STATE_COLOURS, "not_assessable_drawn": False,
                                  "frame": {"colour": TRACK_FRAME, "lw_pt": TRACK_FRAME_PT, "zorder": 0.99},
                                  "label_pt": TRACK_LABEL_PT, "key_rows": [lab for _, _, lab, _ in TRACKS],
                                  "track_rule": mot["track_rule"],
                                  "definition": {
                                      PRESENT: "has_<criterion> True",
                                      ABSENT: "False and checked: window_status 'full window' (step 11's window rule, "
                                              "all three criteria; tandem since 2026-11-29)",
                                      NOT_ASSESSABLE: "otherwise (contig end inside the window = partial context; no "
                                                      "genomic location; no CDS in the window)"},
                                  "rule_history": "until 2026-11-29 tandem absent when step 05's gene list held >= "
                                                  "max_gap+1 genes on each side of the leaf's gene (gene-count rule)",
                                  "colour_thresholds": {"contrast_vs_page": MIN_CONTRAST_TRACK_BG,
                                                        "oklab_dE_normal": MIN_DE_NORMAL,
                                                        "oklab_dE_cvd_protan_deutan": MIN_DE_CVD,
                                                        "png_one_leaf_sliver_contrast": MIN_PNG_SLIVER_CONTRAST},
                                  "colour_history": "2026-11-29 first: present #222222, absent page, not "
                                                    "assessable #B3B3B3; USER 2026-11-29 green/red/white"},
              "ring_columns": {"outer": "phylum"},
              "leaf_table": rel(table), "crosscheck_file": cfg["motility_annotation"]["table"],
              "font_family_used": font.family,
              "font_files": [font.path, font.path_bold], **rc,
              "software": {"pycirclize": pycirclize.__version__, "matplotlib": matplotlib.__version__,
                           "biopython": Bio.__version__, "numpy": np.__version__, "pandas": pd.__version__,
                           "fonttools": fontTools.version, "pillow": Image.__version__}}
    stats = {"n_leaves": len(leaves), "total_branch_length": {"unrooted": len_unr, "midpoint": len_mid},
             "ring_order_leaves_unique": len(set(order)), "layout_fingerprint": layout_fingerprint(res),
             "rings": chk["rings"],
             "runs": {k: len(v) for k, v in res["runs"].items()}, "scale_check": chk["scale"],
             "tracks": chk["tracks"], "track_states": mot["counts"], "track_labels": res["track_labels"],
             "png_track_check": png_tracks, "track_colours": colours,
             "motility": {k: mot[k] for k in ("n_any_criterion", "not_assessable_on_all_tracks",
                                              "no_criterion_no_location", "no_cds_leaves", "track_rule",
                                              "tracks_vs_step11_manifest", "neighbourhood_file", "neighbourhood_sha256",
                                              "transitions_from_step11_status", "present_vs_step11_manifest")},
             "phyla": phy["classes"], "step11_check": mot["step11_check"],
             "reference_set": refs, "legend_facts": facts, "geometry": geo,
             "verification": ver, "structures": {lf: {k: r[k] for k in ("status", "colour", "short")}
                                                 for lf, r in sorted(structs.items())},
             "structure_labels_with_leader": sum(lb["leader"] for lb in res["labels"]),
             "structure_label_crossings": sum(lb.get("crossings", 0) for lb in res["labels"])}
    seed_info = INTERIM / "seeds" / f"{cfg['psiblast']['seed']['name']}.seed_info.json"
    inputs = [mid_nwk, nwk, tdir / "leaf_map.tsv", table, ROOT / cfg["motility_annotation"]["table"],
              INTERIM / "reference_neighbourhood_proteins.tsv", INTERIM / "reference_neighbourhood_proteins.fasta",
              INTERIM / "reference_structures.tsv", seed_info, RESULTS / "funnel" / "funnel_counts.tsv",
              MANIFESTS / "07_funnel_filter.json", MANIFESTS / f"08_msa_tree_{tree}.json",
              MANIFESTS / "03b_local_psiblast.json", MANIFESTS / "11_archaellin_motility_table.json",
              RESULTS / "annotation" / "neighbourhood_genes.tsv", MANIFESTS / f"09_tree_annotations_{tree}.json",
              CONFIG_PATH]
    notes = ["USER 2026-11-24: one tree (all archaellin-class sequences, no redundancy reduction); inner ring = motility "
             "context (annotation), replacing the protein-class ring of the former helix_all figure.",
             "USER 2026-11-29: the motility combination ring (CRITERIA_COLOURS, same hues as the phylum ring) is "
             "replaced by three thin binary tracks (FlaH, tandem, Che); the leaves without any CDS in their window are "
             "not assessable on all three tracks. Until 2026-11-29 tandem absences were checked by the genes on each "
             "side (>= max_gap+1); since then (team-lead brief after USER 'I want a prior step that splits the data "
             "to full and partial context') all three tracks use step 11's window rule (absent = full window).",
             "USER 2026-11-29 (same day): \"the motility box annotation is misleading with the gray. we should have "
             "green/red/white or something of that sort\": present green #00C800, absent red #C60000, not assessable "
             "white (nothing drawn) inside a #CCCCCC hairline frame (first version: #222222 / page / #B3B3B3).",
             "Circular figure (pyCirclize) since 2026-11-23; annotations from the step-09 leaf table (no iTOL files "
             "since 2026-11-24); SVG + PNG only (no PDF since 2026-11-24); the unrooted layouts are made by step 14b.",
             "Midpoint rooting is for display only (FastTree trees are unrooted).",
             "Reference-set counts mirror scripts/03b_local_psiblast.py reference_classes(); update together."]
    write_step_manifest(STEP, params=params, inputs=inputs, outputs=[*out.values(), out_legend], stats=stats,
                        notes=notes)
    log.info("wrote %s", ", ".join(rel(p) for p in (*out.values(), out_legend)))


if __name__ == "__main__":
    main()
