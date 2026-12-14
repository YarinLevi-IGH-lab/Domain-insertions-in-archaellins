"""Step 13: connected pie charts of the archaellin tree's sequences by ecological niche and by kingdom (responsive HTML,
Plotly). Two charts from one code path (LAYERS): niche and kingdom.

USER 2026-11-29: "keep the pie analysis, just run it with the new dataset", then chose "Both views, with the motility
set as the default" ("the histogram is only for archellins that have 'motility' feature, not any sequence"): the
default view is the same set as the length histogram of step 12b. Then: "I want another pie, same as the one now but
with kingdom coloring" -> the kingdom chart, same design and views. Two views per chart (buttons above the chart):
  motility (default)  the archaellins with >= 1 motility criterion (FlaH locus / tandem archaellin / chemotaxis gene) =
                      the records of results/tables/archaellins_FlaH_tandem_chemotaxis.csv (step 11; plotted by 12b)
  all                 every leaf of the archaellin tree (config funnel.trees.archaellin.expected_n_leaves; USER
                      2026-11-24 "the tree should have 6943 leaves")
History: niche pies only, two views (motility list default, all archaellin records) until 2026-11-26; retired
2026-11-26 (outputs deleted by scripts/cleanup_20261126_unused_results.py); reinstated 2026-11-29 on the single tree,
first with the "all" view only, then the same day with both views again (motility default) and the kingdom chart.

Input: results/tables/tree_leaf_annotations.csv (step 09; one row per leaf; the table the tree figures 14/14b/14c read)
for the niche, kingdom and length of every leaf; the motility view selects the leaves with has_FlaH_locus,
has_tandem_archaellin or has_chemotaxis_gene = True and checks them against archaellins_FlaH_tandem_chemotaxis.csv.
Categories and colours are those of the tree figures (lib.leaf_annotations.leaf_views 'niche' / 'kingdom'):
  niche    Thermophile, Halophile, Mesophile, Unknown (lib.tree_helpers.NICHE_COLOURS). USER 2026-11-29 ("unknown and
           no data should be the same niche category"): step 09 writes 'Unknown' also for the leaves without an NCBI
           record (UniParc only; niche_evidence_level 'no NCBI record'), so there is no niche 'no data' slice any more
           (it was its own slice from earlier on 2026-11-29; until 2026-11-26 such leaves were counted as Unknown too)
  kingdom  the NCBI Taxonomy kingdoms ranked by frequency over all leaves (lib.leaf_annotations.kingdom_palette:
           KINGDOM_PALETTE, 'other' beyond four), and 'no data' = no kingdom for the organism (e.g. 'archaeon')

Large pie: every sequence of the view; small pie: those of the lab's list of long archaellins with a hand-cut extra
domain (see 2026-12-08 below; until 2026-12-08: those >= 280 aa, config hits.long_length_flag_aa, the PI's heuristic
below which archaellins generally lack an extra domain). Both pies and both views use the same slice order (clockwise
from 12 o'clock) and colours. Pie areas are proportional to the number of sequences; two tangent lines connect the pies
to show that the small pie is a subset of the large one. One unit = one leaf = one unique sequence.
Labels: large-pie slices >= 6% inside (slices < 18% further out), thinner ones outside with a leader line; small-pie
labels outside, moved outwards with a leader line where the (estimated) label box would touch a connector line
(manifest stats small_pie_labels_moved_out). Where several thin slices crowd at the top (kingdom chart), their labels
(with the category name) are stacked in a column (large pie: left, the pie heading moves up above it; small pie:
slices < 2% to the right) with elbow leader lines (stats label_columns).
The page opens on the motility view; URL #all opens the all view.

Checks (the script stops otherwise): the table's leaf IDs = the leaves of the Newick tree = the headers of the tree's
FASTA (step 08); length_aa of every row equals its FASTA sequence length; every niche / kingdom label of a leaf has a
slice colour, and that colour is the tree figures' colour (leaf_views legend). View all: the large pie totals
expected_n_leaves; the tree leaves whose FASTA sequence is >= 280 aa = the table's length_ge_280 = yes (until
2026-12-08 the small pie's total; now the small-pie checks of 2026-12-08 below). View motility: the selected leaves
(>= 1 criterion True in the table) are exactly the records and tree leaves of archaellins_FlaH_tandem_chemotaxis.csv,
all of which have n_criteria_met >= 1; its >= 280 aa count (tree FASTA lengths) equals that of the CSV's length_aa.
Per chart and view, the plotted counts equal the value counts of the selected leaves.

Outputs: results/tables/archaellins_niche_pies.html, results/tables/archaellins_kingdom_pies.html (self-contained; SVG
         export via the camera button)
         results/tables/archaellins_niche_pies_counts.csv, results/tables/archaellins_kingdom_pies_counts.csv (the
         plotted counts of both views, table view; columns in docs/RESULT_TABLES.md)
         results/figures/Fig_{niche,kingdom}_pies_{motility,all}.svg + _legend.txt (static panels, one per chart and
         view; USER 2026-12-06 "extract the pie plots to SVG files")
         results/manifests/13_niche_pies.json (both charts)

Static SVG export (2026-12-06): per chart and view, only that view's traces (its `visible` mask) and its layout
(axis ranges), written by Plotly's fig.write_image(format="svg"). Plotly 7.1.0 has no export without kaleido:
write_image checks kaleido_available() (kaleido >= 1.0.0) and raises otherwise; kaleido 1.5.0 is in env/. Light theme
on white; live <text>, font stack SVG_FONT (the first available family is recorded); fixed page SVG_W x SVG_H px (the
label collision estimates above need >= ~200 px per data unit). Differences from the HTML: no title (it goes into the
_legend.txt), no view buttons, no hover text, no dark mode. The JS of the HTML places nothing in the plot: every label,
leader line and label column is a trace, so the SVG has the same positions and colours.
Checks (the script stops otherwise): each SVG exists and has the fixed size; every slice count and percent of the
counts CSV (n > 0), every category name (legend) and both pie headings are found as <text> elements.

2026-12-08, USER: "the pie charts should have the 430 proteins in the >=280aa not the 719 list" -> the small pie is no
longer every leaf >= 280 aa but the lab's list of long archaellins with a hand-cut extra domain (config
inputs.structure_clusters = input/archellins_280plus_table_filtered.xlsx, read ONLY through
lib.cluster_list.load_cluster_list; 430 proteins). Members are mapped to tree leaves as in step 30: step 09's member
table results/tables/structural_cluster_members_on_trees.csv (column leaf_archaellin), checked against the leaf table's
structural_clusters column. Per view, the small pie must stay a SUBSET of the large pie (the tangent lines say so):
  all       the 430 list members (all tree leaves, 280-742 aa)
  motility  the list members with >= 1 motility criterion (322 on 2026-12-08); the other 108 meet no criterion, are not
            in this view, and the HTML subtitle, the small-pie heading of the SVG and the _legend.txt say so.
Pie ID in the counts CSVs: 'cut_domain_list' (was 'ge280'); stats key n_cut_domain_list (was n_ge_280). Chart text:
"≥ 280 aa with a cut domain (lab list)"; the legend gives the list file and the >= 280 aa count of the set for context.
Checks added (the script stops otherwise): list members = member-table members (case-insensitive) with the list's
clusters; every member is a tree leaf, one leaf each, and the leaves = the leaf table's leaves with structural_clusters
(and config inputs.structure_clusters_expected.members_on_tree if set); every member leaf >= 280 aa by its tree FASTA
sequence and length_ge_280 = yes; view all: small pie total = list members on the tree; view motility: small pie total
= list leaves among the leaves with >= 1 criterion = list leaves among the step-11 CSV's tree leaves. Pie-label layout:
smaller small pies (radius 0.249 / 0.254 of the large pie, was 0.322 / 0.294); the four SVGs were rendered and looked at.
"""
import json
import re
import sys
import xml.etree.ElementTree as ET
from datetime import date
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from Bio import Phylo, SeqIO

sys.path.insert(0, str(Path(__file__).parent))
import lib.leaf_annotations as la  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-08: the small pie = the lab's list)
from lib.common import RESULTS, ROOT, get_logger, load_config, read_csv_table, write_step_manifest, write_csv  # noqa: E402
from lib.tree_helpers import NICHE_COLOURS, NO_DATA, tree_base  # noqa: E402

STEP = "13_niche_pies"
TREE = "archaellin"
log = get_logger(STEP)
MOTILITY_CSV = RESULTS / "tables" / "archaellins_FlaH_tandem_chemotaxis.csv"
MEMBER_TABLE = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"   # step 09: list member -> tree leaf
SMALL_PIE = "cut_domain_list"        # pie ID of the small pie in the counts CSVs (2026-12-08; was 'ge280')
SMALL_NAME = "≥ {cut} aa with a cut domain"   # small-pie heading on the chart, + SMALL_SOURCE (2026-12-08)
SMALL_SOURCE = "(lab list)"
NICHE_NO_RECORD = "no NCBI record"   # step 09's niche_evidence_level of the leaves without a niche call (niche Unknown)
CRITERIA_COLS = ["has_FlaH_locus", "has_tandem_archaellin", "has_chemotaxis_gene"]
LAYERS = {   # one chart each; column = the table column and the category column of the counts CSV
    "niche": dict(noun="Ecological niche", key_noun="Niche", stem="archaellins_niche_pies", no_data=None,
                  unknown_note="Unknown = no niche evidence, including {n:,} UniParc-only sequences without an NCBI "
                               "record (no niche could be assigned)"),
    "kingdom": dict(noun="Kingdom", key_noun="Kingdom", stem="archaellins_kingdom_pies",
                    no_data="no NCBI Taxonomy kingdom for the organism (e.g. unclassified 'archaeon')"),
}
VIEWS = {   # first = default
    "motility": dict(button="Motility context", large="With motility context",
                     title="{noun} of the {n:,} archaellins with motility context "
                           "(FlaH locus, tandem archaellin or chemotaxis gene)"),
    "all": dict(button="All archaellins of the tree", large="All archaellins",
                title="{noun} of the {n:,} archaellin-class sequences of the archaellin tree"),
}
GAP = 0.75                   # distance between the two pies, in units of the large pie's radius
THIN = 0.06                  # large-pie slices below this fraction get an outside label (no room inside)
SMALL_THIN = 0.02            # small-pie slices below this fraction (upper half) get a column label
# Label size estimate for the collision checks, in data units (large-pie radius = 1), assuming >= ~200 px per unit
# (a 1400 x 900 window gives ~240): 12-px digits ~6.5 px wide, line ~15 px; 13-px large-pie labels; headings 14 px.
CHAR_W, LINE_H, HEAD_CHAR_W, HEAD_H, LABEL_MARGIN = 0.033, 0.075, 0.038, 0.09, 0.02
BIG_CHAR_W, BIG_LINE_H = 0.036, 0.08
HEAD_GAP = 0.46             # small-pie heading height above the pie (room for a label moved out above the connector)
X_RANGE_LO = -1.3            # left end of the x axis unless a label column needs more room
# text, secondary ink, grid/line, surface (dataviz reference palette)
INK = {"light": ("#0b0b0b", "#52514e", "#c3c2b7", "#fcfcfb"), "dark": ("#f0efec", "#c3c2b7", "#52514e", "#1a1a19")}
FIG_DIR = RESULTS / "figures"
SVG_W, SVG_H = 1000, 660     # px; ~219 px per data unit at the widest view (x span 4.47); 1 px = 0.75 pt
SVG_FONT = ["Arial", "Liberation Sans", "DejaVu Sans"]   # as lib.figure_kit.FONT_PREFERENCE, then sans-serif
SVG_STEM = {"niche": "Fig_niche_pies", "kingdom": "Fig_kingdom_pies"}
SVG_NS = "{http://www.w3.org/2000/svg}"
EXPORT_PACKAGES = ["plotly", "kaleido", "choreographer", "logistro", "simplejson"]


def luminance(h: str) -> float:
    c = [int(h.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    c = [v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4 for v in c]
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


def label_ink(fill: str) -> str:
    """Ink with the higher contrast on the slice colour (white or primary text)."""
    def ratio(a, b):
        hi, lo = sorted([luminance(a), luminance(b)], reverse=True)
        return (hi + 0.05) / (lo + 0.05)
    return max(("#ffffff", INK["light"][0]), key=lambda t: ratio(t, fill))


def polar(cx, r, turn):
    """Point at `turn` (fraction of a full circle, clockwise from 12 o'clock) on a circle at (cx, 0)."""
    return cx + r * np.sin(2 * np.pi * turn), r * np.cos(2 * np.pi * turn)


def outside_position(turn: float) -> str:
    sx, sy = np.sin(2 * np.pi * turn), np.cos(2 * np.pi * turn)
    return (("top" if sy > 0.5 else "bottom" if sy < -0.5 else "middle") + " " +
            ("right" if sx > 0.3 else "left" if sx < -0.3 else "center"))


def plain(txt: str) -> str:
    return re.sub(r"<[^>]+>", "", txt)


def text_box(ax, ay, pos, w, h):
    """Approximate box (x0, y0, x1, y1) of a text trace label at anchor (ax, ay) with Plotly textposition `pos`."""
    v, hz = pos.split()
    x0 = ax - w if hz == "left" else ax - w / 2 if hz == "center" else ax
    y0 = ay if v == "top" else ay - h / 2 if v == "middle" else ay - h
    return x0, y0, x0 + w, y0 + h


def box_conflicts(b, segments, disc, boxes, m=LABEL_MARGIN) -> bool:
    """True if box b comes within m of a connector segment, the pie's disc (cx, r) or another box."""
    x0, y0, x1, y1 = b
    for (px, py), (qx, qy) in segments:
        lo, hi = max(x0 - m, px), min(x1 + m, qx)
        if lo <= hi:
            s = [y - (py + (qy - py) * (x - px) / (qx - px)) for x in (lo, hi) for y in (y0, y1)]
            if not (min(s) >= m or max(s) <= -m):
                return True
    cx, r = disc
    nx, ny = min(max(cx, x0), x1), min(max(0.0, y0), y1)
    if np.hypot(nx - cx, ny) < r + m:
        return True
    return any(x0 < c1 + m and c0 < x1 + m and y0 < d1 + m and d0 < y1 + m for c0, d0, c1, d1 in boxes)


def place_small_label(cx, r, mid, txt, segments, boxes):
    """Small-pie outside label: the radius nearest r + 0.1 (steps of 0.02, r + 0.04 .. r + 0.8) whose label box keeps
    clear of the two connector lines, the pie and the labels placed so far (the connectors cross the labels of
    upper-left / lower-left slices otherwise). Returns anchor, textposition, box, radius."""
    pos = outside_position(mid)
    w, h = CHAR_W * len(txt), LINE_H
    radii = sorted((r + 0.04 + 0.02 * k for k in range(39)), key=lambda R: (abs(R - (r + 0.1)), R))
    for R in radii:
        ax, ay = polar(cx, R, mid)
        b = text_box(ax, ay, pos, w, h)
        if not box_conflicts(b, segments, (cx, r), boxes):
            return (ax, ay), pos, b, R
    ax, ay = polar(cx, r + 0.1, mid)
    log.warning("no clear position for small-pie label %s; default position used", txt)
    return (ax, ay), pos, text_box(ax, ay, pos, w, h), r + 0.1


def label_column(cx, r, items, side, x_limit, char_w, h):
    """Stacked labels for thin slices in the upper half: elbow leader (up from the slice edge, then sideways) to a
    column left or right of the pie. items: [(name, mid, text)]. The slice whose edge point is nearest the column gets
    the lowest label, so leader lines do not cross. Returns {name: dict(anchor, pos, box, leader)}."""
    edge = {n: polar(cx, r, mid) for n, mid, _ in items}
    xs = [edge[n][0] for n, _, _ in items]
    if side == "left":
        x_col, pos, order = min(min(xs) - 0.12, x_limit), "middle left", sorted(items, key=lambda it: edge[it[0]][0])
    else:
        x_col, pos, order = max(max(xs) + 0.12, x_limit), "middle right", sorted(items, key=lambda it: -edge[it[0]][0])
    out, prev = {}, -np.inf
    for name, mid, txt in order:
        ex, ey = edge[name]
        y = max(ey + 0.05, prev + h + 0.025)   # gap > LABEL_MARGIN
        prev = y
        sx, sy = polar(cx, 1.01 * r, mid)
        end = x_col + (0.02 if side == "left" else -0.02)
        out[name] = {"anchor": (x_col, y), "pos": pos, "box": text_box(x_col, y, pos, char_w * len(plain(txt)), h),
                     "leader": ([sx, ex, end], [sy, y, y])}
    return out


def load_leaves(cfg: dict, cut: int):
    """The step-09 leaf table, checked against the tree (Newick leaves, FASTA headers and sequence lengths), with the
    tree figures' category labels of every layer (<layer>_label)."""
    tdir = RESULTS / "tree" / TREE
    nwk, fasta = tdir / f"{tree_base(TREE)}.nwk", tdir / f"{tree_base(TREE)}.fasta"
    expected = int(cfg["funnel"]["trees"][TREE]["expected_n_leaves"])
    leaves = [c.name for c in Phylo.read(nwk, "newick").get_terminals()]
    if len(set(leaves)) != len(leaves):
        raise SystemExit(f"{nwk.name}: leaf names not unique")
    df = la.read_leaf_table(TREE, cfg, leaves)          # stops unless the table's leaf_id set = the tree's leaves
    seq_len = {r.id: len(r.seq) for r in SeqIO.parse(fasta, "fasta")}
    if set(seq_len) != set(leaves) or len(seq_len) != len(leaves):
        raise SystemExit(f"{fasta.name}: headers differ from the leaves of {nwk.name}")
    if len(leaves) != expected or len(df) != expected:
        raise SystemExit(f"tree {TREE}: {len(leaves)} leaves, table {len(df)} rows; expected_n_leaves {expected}")
    if not df["length_aa"].str.isdigit().all():
        raise SystemExit("tree_leaf_annotations.csv: length_aa not an integer for "
                         f"{int((~df['length_aa'].str.isdigit()).sum())} rows")
    df["fasta_len"] = df["leaf_id"].map(seq_len)
    bad = int((df["length_aa"].astype(int) != df["fasta_len"]).sum())
    if bad:
        raise SystemExit(f"length_aa differs from the tree FASTA sequence length for {bad} leaves")
    n_tree_long = sum(v >= cut for v in seq_len.values())
    n_flag_yes = int((df["length_ge_280"] == "yes").sum())
    if n_flag_yes != n_tree_long:
        raise SystemExit(f"length_ge_280 = yes for {n_flag_yes} rows, but {n_tree_long} tree sequences are >= {cut} aa")
    views = la.leaf_views(df, cfg)                      # the tree figures' categories and colours ('' -> 'no data')
    specs = {}
    for layer in LAYERS:
        palette = NICHE_COLOURS if layer == "niche" else la.kingdom_palette(df["kingdom"])
        colours = {**palette, **({la.NO_DATA_LABEL: NO_DATA} if LAYERS[layer]["no_data"] else {})}
        df[f"{layer}_label"] = views[layer]["labels"]
        missing = set(df[f"{layer}_label"]) - set(colours)
        if missing:
            raise SystemExit(f"{layer} values without a slice colour: {missing}")
        figure_colours = dict(views[layer]["legend"])
        differ = {k: (colours[k], c) for k, c in figure_colours.items() if colours[k].upper() != c.upper()}
        if differ:
            raise SystemExit(f"{layer}: slice colours differ from the tree figures' colours: {differ}")
        specs[layer] = {"order": list(colours), "colours": colours}
    checks = {"tree_newick": nwk, "tree_fasta": fasta, "expected_n_leaves": expected, "n_tree_leaves": len(leaves),
              f"n_tree_leaves_ge_{cut}": n_tree_long, "length_ge_280_yes": n_flag_yes,
              "table_leaves_equal_tree_leaves": True, "length_aa_equals_fasta_length": True,
              "labels_have_tree_figure_colours": True}
    return df, specs, checks


def motility_selection(df: pd.DataFrame, cut: int) -> tuple[pd.Series, dict]:
    """Leaves with >= 1 motility criterion True; must be exactly the records of the step-11 motility CSV."""
    vals = set(df[CRITERIA_COLS].to_numpy().ravel())
    if vals - {"True", "False"}:
        raise SystemExit(f"tree_leaf_annotations.csv: criteria columns hold {vals - {'True', 'False'}}")
    sel = (df[CRITERIA_COLS] == "True").any(axis=1)
    m = read_csv_table(MOTILITY_CSV, usecols=["record_id", "archaellin_tree_leaf", "length_aa", "n_criteria_met"])
    if m["record_id"].duplicated().any() or m["archaellin_tree_leaf"].duplicated().any():
        raise SystemExit(f"{MOTILITY_CSV.name}: duplicated record_id or archaellin_tree_leaf")
    if not (m["n_criteria_met"].astype(int) >= 1).all():
        raise SystemExit(f"{MOTILITY_CSV.name}: rows with n_criteria_met < 1")
    s = df[sel]
    if set(s["protein_acc"]) != set(m["record_id"]) or set(s["leaf_id"]) != set(m["archaellin_tree_leaf"]):
        raise SystemExit(f"motility view: {int(sel.sum())} leaves with >= 1 criterion, {len(m)} records in "
                         f"{MOTILITY_CSV.name}; sets differ ({len(set(s['protein_acc']) ^ set(m['record_id']))} "
                         "records): re-run 11 -> 09")
    n_long_tree = int((s["fasta_len"] >= cut).sum())
    n_long_csv = int((m["length_aa"].astype(int) >= cut).sum())
    if n_long_tree != n_long_csv:
        raise SystemExit(f"motility view: {n_long_tree} leaves >= {cut} aa (tree FASTA), {n_long_csv} in "
                         f"{MOTILITY_CSV.name}")
    return sel, {"motility_csv": MOTILITY_CSV, "n_motility_csv_records": len(m),
                 "n_leaves_ge1_criterion": int(sel.sum()), "selection_equals_motility_csv": True,
                 f"n_motility_csv_ge_{cut}": n_long_csv, f"n_motility_leaves_ge_{cut}_tree_fasta": n_long_tree,
                 "motility_csv_tree_leaves": set(m["archaellin_tree_leaf"])}


def cut_domain_selection(df: pd.DataFrame, cfg: dict, cut: int, sel_mot: pd.Series,
                         mot_csv_leaves: set) -> tuple[pd.Series, dict]:
    """2026-12-08: the leaves of the lab's list of long archaellins with a hand-cut extra domain (config
    inputs.structure_clusters via lib.cluster_list.load_cluster_list), mapped to tree leaves through step 09's member
    table (as step 30) and checked against the leaf table's structural_clusters; every member leaf >= cut aa."""
    clist = load_cluster_list(cfg=cfg)
    mt = read_csv_table(MEMBER_TABLE)
    if sorted(mt["member"].str.lower()) != sorted(m.lower() for m in clist.members):
        raise SystemExit(f"{MEMBER_TABLE.name}: members differ from the cluster list {clist.facts['file']}: re-run 09")
    if any(clist.cluster(m) != int(c) for m, c in zip(mt["member"], mt["structural_cluster"])):
        raise SystemExit(f"{MEMBER_TABLE.name}: clusters differ from the cluster list: re-run step 09")
    col = f"leaf_{TREE}"
    if (mt[col] == "").any():
        raise SystemExit(f"{int((mt[col] == '').sum())} list members are not leaves of the {TREE} tree")
    if mt[col].duplicated().any():
        raise SystemExit(f"{MEMBER_TABLE.name}: several list members on one leaf: "
                         f"{sorted(mt.loc[mt[col].duplicated(), col])}")
    leaves = set(mt[col])
    if not leaves <= set(df["leaf_id"]):
        raise SystemExit(f"{len(leaves - set(df['leaf_id']))} member leaves are not in the leaf table / tree")
    lt = set(df.loc[df["structural_clusters"] != "", "leaf_id"])
    if lt != leaves:
        raise SystemExit(f"leaf table structural_clusters ({len(lt)} leaves) differ from the member table "
                         f"({len(leaves)}): re-run step 09")
    exp = ((cfg.get("inputs", {}) or {}).get("structure_clusters_expected") or {}).get("members_on_tree")
    if exp is not None and len(leaves) != int(exp):
        raise SystemExit(f"{len(leaves)} list members on the tree, config structure_clusters_expected says {exp}")
    if len(leaves) != len(clist.members):
        raise SystemExit(f"{len(leaves)} member leaves for {len(clist.members)} list members")
    sel = df["leaf_id"].isin(leaves)
    lens = df.loc[sel, "fasta_len"]
    short = sel & ((df["fasta_len"] < cut) | (df["length_ge_280"] != "yes"))
    if short.any():
        raise SystemExit(f"list members shorter than {cut} aa (tree FASTA) or length_ge_280 != yes: "
                         f"{sorted(df.loc[short, 'leaf_id'])}")
    n_mot = int((sel & sel_mot).sum())
    n_mot_csv = len(leaves & mot_csv_leaves)
    if n_mot != n_mot_csv:
        raise SystemExit(f"list leaves with >= 1 criterion: {n_mot} in the leaf table, {n_mot_csv} in "
                         f"{MOTILITY_CSV.name}")
    return sel, {"cluster_list": clist.facts["file"], "cluster_list_sha256": clist.facts["sha256"],
                 "cluster_list_loader": "lib.cluster_list.load_cluster_list", "member_table": MEMBER_TABLE,
                 "n_list_members": len(clist.members), "n_list_clusters": len(clist.clusters),
                 "n_list_members_on_tree": len(leaves), "config_members_on_tree": exp,
                 "list_equals_member_table": True, "member_leaves_equal_leaf_table_structural_clusters": True,
                 f"list_all_ge_{cut}_tree_fasta_and_length_ge_280_yes": True,
                 "list_length_aa_range": [int(lens.min()), int(lens.max())],
                 "n_list_with_ge1_criterion": n_mot, "n_list_in_motility_csv": n_mot_csv,
                 "n_list_without_criterion": len(leaves) - n_mot}


def small_heading(pie_name: str, tot: int, n_all: int, n_list: int, n_out: int) -> list[str]:
    """Small-pie heading lines (2026-12-08): name, n, and - if list members are not in this view - how many."""
    lines = [f"<b>{pie_name}</b>", f"n = {tot:,} ({100 * tot / n_all:.1f}% of all)"]
    if n_out:
        lines.append(f"<span style='font-size:12px'>the other {n_out:,} of the {n_list:,} meet no motility "
                     "criterion</span>")
    return lines


def build(layer: str, key: str, labels: pd.Series, small: pd.Series, cut: int, spec: dict, visible: bool,
          no_record: pd.Series, sinfo: dict):
    """One view of one chart. small: the view's leaves of the lab's cut-domain list (2026-12-08; a subset of the view);
    sinfo: n_list (list members on the tree), n_out (members not in this view), n_long (view leaves >= cut aa)."""
    v, lay = VIEWS[key], LAYERS[layer]
    order, colours = spec["order"], spec["colours"]
    n_all, n_small = len(labels), int(small.sum())
    n_list, n_out, n_long = sinfo["n_list"], sinfo["n_out"], sinfo["n_long"]
    r2 = float(np.sqrt(n_small / n_all))   # area proportional to n
    d = 1 + GAP + r2
    _, sub, line, surface = INK["light"]
    traces, rows, label_moves, columns_used = [], [], [], []
    x_lo, x_hi, y_hi = X_RANGE_LO, d + r2 + 0.75, 1.47   # axis ranges; widened only for label columns

    # Connectors: the two external tangents of the circles.
    phi = np.arccos((1 - r2) / d)
    segments = []
    for s in (1, -1):
        segments.append(((np.cos(phi), s * np.sin(phi)), (d + r2 * np.cos(phi), s * r2 * np.sin(phi))))
        traces.append(go.Scatter(x=[np.cos(phi), d + r2 * np.cos(phi)], y=[s * np.sin(phi), s * r2 * np.sin(phi)],
                                 mode="lines", line=dict(color=line, width=1.5), hoverinfo="skip",
                                 showlegend=False, meta="line", visible=visible))

    small_name = f"{SMALL_NAME.format(cut=cut)} {SMALL_SOURCE}"
    pies = [("all", 0.0, 1.0, labels, v["large"]), (SMALL_PIE, d, r2, labels[small], small_name)]
    for pie, cx, r, values, pie_name in pies:
        counts = values.value_counts().reindex(order, fill_value=0)
        tot = int(counts.sum())
        fracs = counts / tot
        mids = (fracs.cumsum() - fracs / 2).to_dict()
        lab = {"in": ([], [], [], [], []), "out": ([], [], [], [], [])}   # x, y, text, colour, position
        head_lines = ([f"<b>{pie_name}</b>  n = {tot:,}"] if pie == "all" else
                      small_heading(pie_name, tot, n_all, n_list, n_out))
        head_y = 1.25 if pie == "all" else r + HEAD_GAP
        head_w = max((CHAR_W if "font-size:12px" in ln else HEAD_CHAR_W) * len(plain(ln)) for ln in head_lines)
        head_box = text_box(cx, head_y, "top center", head_w, HEAD_H * len(head_lines))
        boxes = [head_box] if pie != "all" else []

        # Label columns for crowded thin slices (upper half): large pie only if the default outside labels collide.
        col = {}
        if pie == "all":
            thin = [(nm, mids[nm], f"<b>{nm}</b> {n:,} ({100 * fracs[nm]:.1f}%)") for nm, n in counts.items()
                    if 0 < fracs[nm] < THIN]
            placed, clash = [head_box], False
            for nm, mid, txt in thin:
                ax, ay = polar(cx, 1.09 * r, mid)
                b = text_box(ax, ay, outside_position(mid), BIG_CHAR_W * len(plain(txt)), BIG_LINE_H)
                clash |= box_conflicts(b, segments, (cx, r), placed)
                placed.append(b)
            upper = [it for it in thin if np.cos(2 * np.pi * it[1]) > 0]
            if clash and len(upper) > 1:   # column next to the slices; the heading moves up above it (below)
                col = label_column(cx, r, upper, "left", np.inf, BIG_CHAR_W, BIG_LINE_H)
                head_y = max(head_y, max(c["box"][3] for c in col.values()) + 0.06)
                head_box = text_box(cx, head_y, "top center", head_w, HEAD_H * len(head_lines))
                y_hi = max(y_hi, head_y + 0.2)
        else:                              # tiny slices: the colour is not visible, so the label names the category
            upper = [(nm, mids[nm], f"<b>{nm}</b> {n:,} ({100 * fracs[nm]:.1f}%)") for nm, n in counts.items()
                     if 0 < fracs[nm] < SMALL_THIN and np.cos(2 * np.pi * mids[nm]) > 0]
            if upper:
                col = label_column(cx, r, upper, "right", cx + r * 0.3, CHAR_W, LINE_H)
                boxes += [c["box"] for c in col.values()]
        for nm, c in col.items():
            if box_conflicts(c["box"], segments, (cx, r), [head_box] + [o["box"] for k, o in col.items() if k != nm]):
                log.warning("%s/%s/%s: column label %s may touch a line, the pie or the heading", layer, key, pie, nm)
            x_lo, x_hi = min(x_lo, c["box"][0] - 0.05), max(x_hi, c["box"][2] + 0.05)
            columns_used.append({"pie": pie, layer: nm})

        start = 0.0
        for name, n in counts.items():
            frac = n / tot
            rows.append({"view": key, "pie": pie, layer: name, "n_sequences": int(n),
                         "percent": round(100 * frac, 1), "pie_total": tot})
            if n == 0:
                continue
            t = np.linspace(start, start + frac, max(2, int(frac * 360) + 1))
            x, y = polar(cx, r, t)
            colour = colours[name]
            traces.append(go.Scatter(
                x=np.r_[cx, x, cx], y=np.r_[0, y, 0], fill="toself", fillcolor=colour, mode="lines",
                line=dict(color=surface, width=2), hoveron="fills", hoverinfo="text",
                text=f"<b>{name}</b><br>{pie_name}: {n:,} of {tot:,} ({100 * frac:.1f}%)",
                name=name, legendgroup=name, showlegend=pie == "all", meta="ring", visible=visible))
            mid = start + frac / 2
            if name in col:                     # stacked column label with an elbow leader line
                c = col[name]
                traces.append(go.Scatter(x=c["leader"][0], y=c["leader"][1], mode="lines",
                                         line=dict(color=line, width=1), hoverinfo="skip", showlegend=False,
                                         meta="line", visible=visible))
                (px, py), pos = c["anchor"], c["pos"]
                k, col_ink = "out", INK["light"][0]
                txt = f"<b>{name}</b> {n:,} ({100 * frac:.1f}%)"
            elif pie == "all" and frac >= THIN:   # inside label: name, count, percent (narrow slices: further out)
                px, py = polar(cx, (0.62 if frac >= 0.18 else 0.72) * r, mid)
                k, txt, col_ink, pos = "in", f"<b>{name}</b><br>{n:,} ({100 * frac:.1f}%)", label_ink(colour), "middle center"
            elif pie == "all":                  # thin slice: outside label with a short leader line
                (ax, bx), (ay, by) = polar(cx, np.array([0.97, 1.07]) * r, mid)
                traces.append(go.Scatter(x=[ax, bx], y=[ay, by], mode="lines", line=dict(color=line, width=1),
                                         hoverinfo="skip", showlegend=False, meta="line", visible=visible))
                px, py = polar(cx, 1.09 * r, mid)
                k, txt, col_ink, pos = "out", f"<b>{name}</b> {n:,} ({100 * frac:.1f}%)", INK["light"][0], outside_position(mid)
            else:                               # small pie: outside label, clear of the connectors (leader if moved out)
                txt = f"{n:,} ({100 * frac:.1f}%)"
                (px, py), pos, b, R = place_small_label(cx, r, mid, txt, segments, boxes)
                boxes.append(b)
                if R > r + 0.13:
                    (ax, bx), (ay, by) = polar(cx, np.array([r + 0.02, R - 0.03]), mid)
                    traces.append(go.Scatter(x=[ax, bx], y=[ay, by], mode="lines", line=dict(color=line, width=1),
                                             hoverinfo="skip", showlegend=False, meta="line", visible=visible))
                    label_moves.append({"pie": pie, layer: name, "radius_over_pie": round(R - r, 2)})
                k, col_ink = "out", INK["light"][0]
            for lst, val in zip(lab[k], (px, py, txt, col_ink, pos)):
                lst.append(val)
            start += frac
        for k, (lx, ly, ltxt, lcol, lpos) in lab.items():
            if lx:
                traces.append(go.Scatter(x=lx, y=ly, mode="text", text=ltxt, textposition=lpos,
                                         textfont=dict(size=13 if pie == "all" else 12, color=lcol),
                                         hoverinfo="skip", showlegend=False, visible=visible,
                                         meta="label_in" if k == "in" else "ink"))   # 'ink' follows dark mode
        # Pie heading (small pie since 2026-12-08: name / n / members not in this view, one line each).
        head = "<br>".join(head_lines)
        if pie != "all" and head_box[3] > y_hi - 0.05:
            y_hi = head_box[3] + 0.05
        traces.append(go.Scatter(x=[cx], y=[head_y], mode="text", text=[head], textposition="top center",
                                 textfont=dict(size=14, color=INK["light"][0]), hoverinfo="skip",
                                 showlegend=False, meta="ink", visible=visible))

    n_nd = int((labels == la.NO_DATA_LABEL).sum())
    note = (f"no data = {lay['no_data']} ({n_nd:,} in this set)" if lay["no_data"]
            else lay["unknown_note"].format(n=int(no_record.sum())))
    out_txt = (f"; the list's other {n_out:,} (of {n_list:,}) meet no motility criterion and are not in this set"
               if n_out else "")
    title = (v["title"].format(noun=lay["noun"], n=n_all) +
             f"<br><sup>Left: all of this set ({n_all:,}). Right: those in the lab's list of archaellins ≥ {cut} aa "
             f"with a hand-cut extra domain ({n_small:,}{out_txt}).</sup>"
             "<br><sup>Pie areas proportional to n; one leaf of the archaellin tree = one unique sequence.</sup>"
             f"<br><sup>{lay['key_noun']} categories and colours as in the tree figures; {note}.</sup>")
    layout = {"title.text": title, "xaxis.range": [x_lo, x_hi], "yaxis.range": [-1.15, y_hi]}
    stats = {"n_all": n_all, f"n_{SMALL_PIE}": n_small, "n_list_on_tree": n_list, "n_list_not_in_view": n_out,
             f"n_ge_{cut}_in_view": n_long, "small_pie_radius": round(r2, 3), "n_no_data": n_nd,
             "n_unknown_without_ncbi_record": int(no_record.sum()) if not lay["no_data"] else None,
             "small_pie_labels_moved_out": label_moves}
    if columns_used:
        stats["label_columns"] = columns_used
    return traces, layout, rows, stats


def write_chart(layer: str, views: dict, fig: go.Figure) -> Path:
    text, sub, line, surface = INK["light"]
    first = views[next(iter(VIEWS))]["layout"]
    fig.update_layout(
        title=dict(text=first["title.text"], x=0.01),
        xaxis=dict(range=first["xaxis.range"], visible=False, fixedrange=True),
        yaxis=dict(range=first["yaxis.range"], visible=False, fixedrange=True, scaleanchor="x", scaleratio=1),
        font=dict(family="Inter, Segoe UI, Arial, sans-serif", size=13, color=text),
        legend=dict(orientation="h", x=0.5, xanchor="center", y=0, yanchor="top", itemclick=False,
                    itemdoubleclick=False, traceorder="normal"),
        paper_bgcolor=surface, plot_bgcolor=surface, autosize=True, dragmode=False,
        margin=dict(l=10, r=10, t=125, b=40),     # t: title + 3 subtitle lines (2026-12-08; was 100 for 2)
        hoverlabel=dict(bgcolor=surface, bordercolor=line, font=dict(color=text)))

    t_d, s_d, l_d, b_d = INK["dark"]
    view_js = json.dumps({k: {"label": v["label"], "visible": v["visible"], "layout": v["layout"]}
                          for k, v in views.items()})
    post_js = f"""
    (function(){{ var gd=document.getElementsByClassName('plotly-graph-div')[0], views={view_js};
      var css=document.createElement('style');
      css.textContent=":root{{--ink:{text};--sub:{sub};--line:{line};--surface:{surface}}}"
        +"@media (prefers-color-scheme: dark){{:root{{--ink:{t_d};--sub:{s_d};--line:{l_d};--surface:{b_d}}}}}"
        +"body{{background:var(--surface);margin:0}}"
        +".views{{display:flex;flex-wrap:wrap;gap:6px;margin:10px 16px 0;font:13px Inter,'Segoe UI',Arial,sans-serif}}"
        +".views button{{font:inherit;color:var(--sub);background:var(--surface);border:1px solid var(--line);"
        +"border-radius:6px;padding:5px 12px;cursor:pointer}}"
        +".views button[aria-pressed=true]{{color:var(--surface);background:var(--ink);border-color:var(--ink)}}";
      document.head.appendChild(css);
      var bar=document.createElement('div'); bar.className='views'; bar.setAttribute('role','group');
      bar.setAttribute('aria-label','Data set');
      Object.keys(views).forEach(function(k,i){{ var b=document.createElement('button'); b.type='button';
        b.textContent=views[k].label; b.setAttribute('aria-pressed', i===0?'true':'false');
        b.onclick=function(){{ Plotly.update(gd,{{visible:views[k].visible}},views[k].layout);
          bar.querySelectorAll('button').forEach(function(x){{x.setAttribute('aria-pressed', x===b?'true':'false');}}); }};
        bar.appendChild(b); }});
      gd.parentNode.insertBefore(bar, gd);
      function idx(prefix){{ var o=[]; gd.data.forEach(function(t,i){{ if(t.meta===prefix) o.push(i); }}); return o; }}
      function apply(){{ var d=window.matchMedia('(prefers-color-scheme: dark)').matches;
        var t=d?'{t_d}':'{text}', l=d?'{l_d}':'{line}', b=d?'{b_d}':'{surface}';
        Plotly.restyle(gd,{{'line.color':b}},idx('ring'));
        Plotly.restyle(gd,{{'line.color':l}},idx('line'));
        Plotly.restyle(gd,{{'textfont.color':t}},idx('ink'));
        Plotly.relayout(gd,{{paper_bgcolor:b,plot_bgcolor:b,'font.color':t,'hoverlabel.bgcolor':b,
          'hoverlabel.bordercolor':l,'hoverlabel.font.color':t}}); }}
      apply(); window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change',apply);
      var want=(location.hash||'').slice(1); if(views[want]){{ bar.querySelectorAll('button')[Object.keys(views).indexOf(want)].click(); }}
    }})();
    """
    stem = LAYERS[layer]["stem"]
    out_html = RESULTS / "tables" / f"{stem}.html"
    fig.write_html(out_html, include_plotlyjs=True, full_html=True, default_width="100%", default_height="85vh",
                   config={"responsive": True, "displaylogo": False,
                           "modeBarButtonsToRemove": ["zoom2d", "pan2d", "select2d", "lasso2d", "zoomIn2d",
                                                      "zoomOut2d", "autoScale2d", "resetScale2d"],
                           "toImageButtonOptions": {"format": "svg", "filename": stem}},
                   post_script=post_js)
    return out_html


def svg_font() -> tuple[str, str]:
    """CSS font stack for the SVG text and the first family of it installed here (matplotlib's font finder)."""
    import matplotlib.font_manager as fm
    for fam in SVG_FONT:
        try:
            fm.findfont(fm.FontProperties(family=fam), fallback_to_default=False)
            break
        except ValueError:
            log.warning("font %s not available", fam)
    else:
        raise SystemExit(f"none of {SVG_FONT} available")
    return ", ".join(f"'{f}'" if " " in f else f for f in SVG_FONT) + ", sans-serif", fam


def svg_expected(layer: str, key: str, counts: pd.DataFrame) -> list[str]:
    """Strings that must each be found in one SVG <text> element: count (percent) of every non-empty slice, every
    category name (legend entries / column labels) and the 'n = ' of both pie headings."""
    c = counts[(counts["view"] == key) & (counts["n_sequences"] > 0)]
    out = [f"{r.n_sequences:,} ({r.percent:.1f}%)" for r in c.itertuples()]
    out += sorted(set(c[layer]))
    out += [f"n = {t:,}" for t in c.groupby("pie", sort=False)["pie_total"].first()]
    return out


def check_svg(path: Path, expected: list[str], font_stack: str) -> dict:
    root = ET.parse(path).getroot()
    w, h = float(root.get("width")), float(root.get("height"))
    if (w, h) != (SVG_W, SVG_H):
        raise SystemExit(f"{path.name}: size {w} x {h}, expected {SVG_W} x {SVG_H}")
    texts = ["".join(t.itertext()) for t in root.iter(f"{SVG_NS}text")]
    missing = [s for s in expected if not any(s in t for t in texts)]
    if missing:
        raise SystemExit(f"{path.name}: not found as SVG <text>: {missing}")
    fams = {m.group(1).strip() for t in root.iter(f"{SVG_NS}text")
            for m in [re.search(r"font-family:\s*([^;]+)", t.get("style") or "")] if m}
    if fams != {font_stack}:
        raise SystemExit(f"{path.name}: text font families {fams}, expected {font_stack}")
    n_glyph_paths = sum(1 for p in root.iter(f"{SVG_NS}path") if "glyph" in (p.get("class") or ""))
    return {"file": rel(path), "width_px": w, "height_px": h, "n_text_elements": len(texts),
            "n_expected_strings_found": len(expected), "font_family": sorted(fams), "n_glyph_paths": n_glyph_paths,
            "bytes": path.stat().st_size}


def svg_legend(layer: str, key: str, title_html: str, counts: pd.DataFrame, cut: int, colours: dict, st: dict,
               cfg: dict) -> str:
    """Ready-to-paste figure legend (plain text; style of the other steps' _legend.txt) from the view's HTML title,
    its stats and the plotted counts (= the counts CSV rows of the view)."""
    head = plain(re.split(r"<br>", title_html)[0]).strip()
    gc = cfg["genomic_context"]
    kb = int(gc["window_bp"] / 1000)
    c = counts[counts["view"] == key]
    n_all, n_small = st["n_all"], st[f"n_{SMALL_PIE}"]
    n_list, n_out, n_long = st["n_list_on_tree"], st["n_list_not_in_view"], st[f"n_ge_{cut}_in_view"]
    pies = []
    for pie, g in c.groupby("pie", sort=False):
        name = ("Large pie (all of this set)" if pie == "all" else
                f"Small pie (≥ {cut} aa with a hand-cut extra domain, lab list)")
        parts = [f"{r[layer]} {r.n_sequences:,} ({r.percent:.1f}%)" for _, r in g.iterrows()]
        pies.append(f"{name}, n = {int(g['pie_total'].iloc[0]):,}: " + "; ".join(parts) + ".")
    if key == "motility":
        set_txt = (f"the {n_all:,} archaellins of the archaellin tree with at least one motility criterion: a FlaH "
                   f"gene within ±{kb} kb of the archaellin gene, another archaellin gene separated by at most "
                   f"{gc['archaellin_cluster_max_gap_genes']} genes (tandem archaellins), or a chemotaxis gene within "
                   f"±{kb} kb (step 11; the set of the length histogram, Supplementary Figure SX)")
    else:
        set_txt = f"all {n_all:,} leaves of the archaellin tree (all archaellin-class sequences)"
    if layer == "niche":
        defn = ("Niche of a sequence: the ecological niche of its genome (Thermophile, Halophile, Mesophile or "
                "\"Unknown\"; step 06, from BioSample metadata and taxonomy rules; see Methods). \"Unknown\" = no "
                "niche evidence; it also covers the sequences without an NCBI record (UniParc only), for which no "
                f"niche could be assigned ({st['n_unknown_without_ncbi_record']:,} in this set).")
    else:
        defn = ("Kingdom of a sequence: the NCBI Taxonomy kingdom of its organism (ecology table of step 06, else "
                "the hit metadata of step 04); \"no data\" = no kingdom for the organism (e.g. unclassified "
                f"'archaeon'; {st['n_no_data']:,} in this set).")
    key_txt = "; ".join(f"{k} {v}" for k, v in colours.items())
    other = next(k for k in VIEWS if k != key)
    lst = cfg["inputs"]["structure_clusters"]
    lo, hi = st["list_length_aa_range"]
    small_txt = (f"small pie (right): its sequences in the lab's list of long archaellins with a hand-cut extra domain "
                 f"({n_small:,}; {100 * n_small / n_all:.1f}%). The list ({Path(lst).name}, the lab list of "
                 f"structural clusters of the inserted domain) names {n_list:,} archaellins of at least {cut} aa, each "
                 f"with an additional (inserted) domain that the lab cut out by hand; all {n_list:,} are leaves of the "
                 f"archaellin tree ({lo}–{hi} aa). ")
    if n_out:
        small_txt += (f"Of the {n_list:,}, {n_out:,} meet no motility criterion and are therefore not in this set "
                      f"(they are in the chart of all archaellins, {SVG_STEM[layer]}_all.svg); the small pie shows the "
                      f"other {n_small:,}. ")
    small_txt += (f"The list covers {n_small:,} of the {n_long:,} sequences of this set that are at least {cut} aa "
                  f"long ({cut} aa: the length below which archaellins generally lack an additional domain). ")
    para = [
        f"Figure X. {head}.",
        f"Connected pie charts of {set_txt}. Large pie (left): every sequence of this set ({n_all:,}); {small_txt}"
        "Pie areas are proportional to the "
        "number of sequences; two tangent lines join the pies to show that the small pie is a subset of the large "
        "one. Slices run clockwise from 12 o'clock in the same order and colours in both pies. One sequence = one "
        "leaf of the archaellin tree = one unique protein sequence (identical sequences from different genomes are "
        "counted once). Labels give the count and the percentage of the pie; slices too thin for an inside label "
        "are labelled outside with a leader line, and crowded thin slices are listed in a column with their name.",
        defn + f" {LAYERS[layer]['key_noun']} categories and colours as in the tree figures.",
        *pies,
        f"Colours: {key_txt}.",
        f"Same chart for the other set: {SVG_STEM[layer]}_{other}.svg. Interactive version: "
        f"{LAYERS[layer]['stem']}.html (view '{VIEWS[key]['button']}').",
        f"Source data: {LAYERS[layer]['stem']}_counts.csv (rows view = {key}; results/tables/); from "
        f"tree_leaf_annotations.csv (column {layer}; step 09; one row per leaf of the archaellin tree)" +
        (", leaves with has_FlaH_locus, has_tandem_archaellin or has_chemotaxis_gene = True, checked against "
         "archaellins_FlaH_tandem_chemotaxis.csv (step 11)" if key == "motility" else "") +
        f"; small pie: the members of {lst} (lab list; pie = {SMALL_PIE} in the counts table), placed on the tree by "
        "structural_cluster_members_on_trees.csv (step 09) and checked against the column structural_clusters of "
        "tree_leaf_annotations.csv." +
        f" Made by step 13 (scripts/13_niche_pies.py) on {date.today().isoformat()}; drawn with Plotly "
        f"{version('plotly')}, exported to SVG with kaleido {version('kaleido')}.",
    ]
    return "\n\n".join(para) + "\n"


def write_svgs(layer: str, views: dict, fig: go.Figure, counts: pd.DataFrame, cut: int, colours: dict,
               stats: dict, cfg: dict):
    """One static SVG + legend per view (call after write_chart, whose layout it starts from)."""
    font_stack, font_used = svg_font()
    outputs, checks = [], {}
    for key, v in views.items():
        f = go.Figure(data=[t for t, vis in zip(fig.data, v["visible"]) if vis], layout=fig.layout)
        for k, val in v["layout"].items():
            f.layout[k] = val
        for t in f.data:
            t.visible = True
        f.update_layout(title=None, font=dict(family=font_stack), paper_bgcolor="#ffffff", plot_bgcolor="#ffffff",
                        autosize=False, width=SVG_W, height=SVG_H, margin=dict(l=10, r=10, t=10, b=40),
                        legend=dict(y=0, yanchor="top"))
        out = FIG_DIR / f"{SVG_STEM[layer]}_{key}.svg"
        f.write_image(out, format="svg", width=SVG_W, height=SVG_H, scale=1)
        checks[key] = check_svg(out, svg_expected(layer, key, counts), font_stack)
        leg = out.with_name(f"{out.stem}_legend.txt")
        leg.write_text(svg_legend(layer, key, v["layout"]["title.text"], counts, cut, colours, stats[key], cfg),
                       encoding="utf-8")
        outputs += [out, leg]
        log.info("%s/%s: wrote %s (%s text elements) and %s", layer, key, out, checks[key]["n_text_elements"], leg)
    return outputs, checks, font_stack, font_used


def rel(p):
    return p.relative_to(ROOT).as_posix() if isinstance(p, Path) else p


def main():
    cfg = load_config()
    cut = int(cfg["hits"]["long_length_flag_aa"])  # 280
    df, specs, checks = load_leaves(cfg, cut)
    sel_mot, mchecks = motility_selection(df, cut)
    mot_csv_leaves = mchecks.pop("motility_csv_tree_leaves")
    long_ = df["fasta_len"] >= cut
    cut_list, cchecks = cut_domain_selection(df, cfg, cut, sel_mot, mot_csv_leaves)   # 2026-12-08: the small pie
    select = {"motility": sel_mot, "all": pd.Series(True, index=df.index)}
    # expected totals (large pie, small pie): small pie = list members in the view (all: every member on the tree;
    # motility: the members with >= 1 criterion, = the members among the step-11 CSV's tree leaves)
    expect = {"motility": (mchecks["n_motility_csv_records"], cchecks["n_list_in_motility_csv"]),
              "all": (checks["expected_n_leaves"], cchecks["n_list_members_on_tree"])}
    log.info("cut-domain list: %s", cchecks)

    built = {}
    for layer in LAYERS:   # build and check both charts before writing anything
        col = f"{layer}_label"
        fig, views, rows, stats, n_before = go.Figure(), {}, [], {}, 0
        for i, key in enumerate(VIEWS):
            s = select[key]
            sinfo = {"n_list": int(cut_list.sum()), "n_out": int((cut_list & ~s).sum()), "n_long": int(long_[s].sum())}
            traces, layout, r, st = build(layer, key, df.loc[s, col], cut_list[s], cut, specs[layer], visible=i == 0,
                                          no_record=df.loc[s, "niche_evidence_level"].eq(NICHE_NO_RECORD), sinfo=sinfo)
            st["list_length_aa_range"] = cchecks["list_length_aa_range"]
            fig.add_traces(traces)
            views[key] = {"label": f"{VIEWS[key]['button']} ({st['n_all']:,})", "layout": layout,
                          "idx": list(range(n_before, n_before + len(traces)))}
            n_before += len(traces)
            rows += r
            stats[key] = st
        for v in views.values():
            v["visible"] = [i in v["idx"] for i in range(n_before)]

        # Each pie must account for every sequence of its view (expected totals from the tree / the motility CSV),
        # and the plotted counts must equal the value counts of the selected leaves.
        counts = pd.DataFrame(rows)
        for key in VIEWS:
            c = counts[counts["view"] == key]
            tot = c.groupby("pie")["n_sequences"].sum()
            if (tot["all"], tot[SMALL_PIE]) != expect[key]:
                raise SystemExit(f"{layer}/{key}: pie totals {dict(tot)} do not match the expected {expect[key]}")
            n_in, n_out = int((cut_list & select[key]).sum()), stats[key]["n_list_not_in_view"]
            if n_in != tot[SMALL_PIE] or n_in + n_out != cchecks["n_list_members"]:
                raise SystemExit(f"{layer}/{key}: small pie {tot[SMALL_PIE]} + not in view "
                                 f"{stats[key]['n_list_not_in_view']} != list {cchecks['n_list_members']}")
            for pie, sub in (("all", select[key]), (SMALL_PIE, select[key] & cut_list)):
                vc = df.loc[sub, col].value_counts().to_dict()
                got = c[c["pie"] == pie].set_index(layer)["n_sequences"]
                if got[got > 0].to_dict() != vc:
                    raise SystemExit(f"{layer}/{key}/{pie}: plotted counts {got.to_dict()} differ from the table {vc}")
            stats[key]["counts"] = {p: g.set_index(layer)["n_sequences"].to_dict()
                                    for p, g in c.groupby("pie", sort=False)}
        built[layer] = (fig, views, counts, stats)

    outputs, all_stats = [], {}
    for layer, (fig, views, counts, stats) in built.items():
        out_html = write_chart(layer, views, fig)
        out_csv = RESULTS / "tables" / f"{LAYERS[layer]['stem']}_counts.csv"
        write_csv(counts, out_csv)
        svgs, svg_checks, font_stack, font_used = write_svgs(layer, views, fig, counts, cut, specs[layer]["colours"],
                                                             stats, cfg)
        outputs += [out_html, out_csv, *svgs]
        all_stats[layer] = stats
        all_stats[f"{layer}_svg"] = svg_checks
        log.info("%s: wrote %s and %s; %s", layer, out_html, out_csv, stats)
    all_stats["checks"] = {k: rel(v) for k, v in {**checks, **mchecks}.items()}
    all_stats["cut_domain_list_checks"] = {k: rel(v) for k, v in cchecks.items()}
    svg_params = {"writer": "plotly fig.write_image(format='svg') -> kaleido (Chrome)", "width_px": SVG_W,
                  "height_px": SVG_H, "scale": 1, "background": "#ffffff", "theme": "light", "title": "none (in legend)",
                  "font_stack": font_stack, "font_first_available": font_used,
                  "package_versions": {k: version(k) for k in EXPORT_PACKAGES},
                  "note": "USER 2026-12-06 'the new plotly doesn't need kaleido'; plotly 7.1.0 write_image raises "
                          "RuntimeError(KALEIDO_REQUIRED_MSG) unless kaleido_available() (kaleido >= 1.0.0); kaleido "
                          "1.5.0 was already in env/ (installed 2026-10-20), nothing installed"}
    write_step_manifest(STEP, params={"tree": TREE, "cutoff_aa": cut, "charts": list(LAYERS),
                                      "colours": {k: s["colours"] for k, s in specs.items()},
                                      "slice_order": {k: s["order"] for k, s in specs.items()},
                                      "area_proportional": True, "views": list(VIEWS), "default_view": "motility",
                                      "motility_selection": f"any of {CRITERIA_COLS} = True in the leaf table",
                                      "small_pie": {"id": SMALL_PIE, "id_until_2026_12_08": "ge280",
                                                    "heading": f"{SMALL_NAME.format(cut=cut)} {SMALL_SOURCE}",
                                                    "set": "members of config inputs.structure_clusters (lab list of "
                                                           "long archaellins with a hand-cut extra domain) within the "
                                                           "view; until 2026-12-08 the view's leaves >= cutoff_aa",
                                                    "list": cfg["inputs"]["structure_clusters"],
                                                    "loader": "lib.cluster_list.load_cluster_list",
                                                    "member_to_leaf": rel(MEMBER_TABLE) + " (leaf_archaellin)"},
                                      "svg_export": svg_params},
                        inputs=[la.leaf_table_path(TREE, cfg), MOTILITY_CSV, checks["tree_newick"],
                                checks["tree_fasta"], ROOT / cfg["inputs"]["structure_clusters"], MEMBER_TABLE],
                        outputs=outputs, stats=all_stats,
                        notes=['USER 2026-11-29: "keep the pie analysis, just run it with the new dataset"; then '
                               '"Both views, with the motility set as the default" (the default view = the set of the '
                               'step-12b length histogram); then "I want another pie, same as the one now but with '
                               'kingdom coloring" (the kingdom chart). Retired 2026-11-26, reinstated 2026-11-29.',
                               'USER 2026-12-06: "extract the pie plots to SVG files" -> one static SVG + legend per '
                               'chart and view in results/figures/.',
                               'USER 2026-12-08: "the pie charts should have the 430 proteins in the >=280aa not the '
                               '719 list" -> small pie = the lab list members in the view (all: 430; motility: the '
                               '322 with >= 1 criterion, the other 108 named in the subtitle, heading and legend); '
                               "pie ID 'cut_domain_list' (was 'ge280')."])
    return built


if __name__ == "__main__":
    main()
