"""Step 12b: print-ready supplementary figure of the archaellin length histogram (matplotlib).

Input:  results/tables/archaellins_FlaH_tandem_chemotaxis.csv (step 11; columns record_id, length_aa; one row per
        unique sequence with >= 1 motility criterion: FlaH locus, tandem archaellin or chemotaxis gene)
        data/interim/archaellin_records_all.tsv (step 11, config motility_annotation.table; every record of the
        archaellin tree, incl. those meeting no criterion; columns record_id, length_aa, n_criteria_met,
        window_status, criteria_combination, tandem_cluster_size)
        results/manifests/11_archaellin_motility_table.json (step 11's record and per-group counts; check only)
        config/config.yaml: figures.supp_width_mm, hits.long_length_flag_aa, genomic_context.*,
        funnel.stages (alpha1-helix coverage), funnel.trees.<motility_annotation.tree>.expected_n_leaves (check)
        -- all numbers in the legend come from here
        data/interim/seeds/<seed>.seed_info.json (step 03b seed: the PI's alignment, number of segments, their
        lengths and the master sequence). USER 2026-11-15: the lab list is not used.
Output: results/figures/SuppFig_archaellin_length_histogram.svg  (vector, live <text>)
        results/figures/SuppFig_archaellin_length_histogram.png  (600 dpi)
        results/figures/SuppFig_archaellin_length_histogram_legend.txt (figure legend, plain text)

Stacked histogram of every leaf of the archaellin tree in three series (USER 2026-11-29: "in the length histogram
plot, I want to add the non filter passing as stacked bar (different color for the stacked)", then "I want the stacked
bar to differentiae 3 conditions, at least one motility filter, positive no motility feature and not assesable"),
step 11's categories exactly as they are (the circular figure's finer tandem gene-count rule is not used):
  1. bottom (on the baseline): >= 1 motility criterion (the motility CSV; the figure's set until 2026-11-29, USER
     earlier: "the histogram is only for archellins that have 'motility' feature");
  2. middle: no motility feature, full window examined (step 11 'none (full window examined)': the verified
     negatives);
  3. top: not assessable (step 11 'none found (contig ends inside window)' + 'not assessed (no genomic location)').
Classes, labels and colours since 2026-12-06 from lib.tree_helpers (MOTILITY_CLASSES, MOTILITY_CLASS_COLOURS,
motility_class_windows, motility_class_labels): ONE source shared with the main unrooted tree (step 14f, dots on the
>= 280 aa leaves), USER 2026-12-06 "this will require changing the colors also in the length histogram". The switch
lib.tree_helpers.ABSENCE_NEEDS_FULL_WINDOW (True, team lead 2026-12-06) puts the contig-end records in 'not
assessable'; False would move them to 'no motility feature'. Colours: gold #E2A520 / wine #691432 / light grey #D0D0D0
(until 2026-12-06 blue #2a78d6 = the Methanobacteriati kingdom colour of the trees, orange #f47230 close to
Thermoproteati #D55E00, grey #b3b3b3 only 12.4 from the tree's branch grey). Validator: PALETTE_VALIDATION below.
Every segment keeps the 0.4-pt white surface gap, so the grey reads as bars.

Same bins as the retired step 12: 10-aa bins aligned to multiples of 10, dashed line at the 280-aa cut-off (config
hits.long_length_flag_aa), dotted median line (median of the motility set, labelled as such). The page is exactly A4
wide (figures.supp_width_mm); the size is never changed by tight bounding boxes (fixed axes rectangle). Fonts are set
in absolute points at final size (ticks 8, axis labels 9, annotations 8): Arial, else Liberation Sans, else DejaVu
Sans; the font actually used is logged and stored in the manifest. Text is live text (svg.fonttype none), so it stays
editable in Illustrator/Inkscape. The script re-reads the written files and records the verified page size (SVG
points, PNG pixels) in the manifest. No PDF since USER 2026-11-24 ("stop exporting images as PDF. png and svg is
sufficient").

Checks (the step stops otherwise): the records table has config expected_n_leaves unique records; its motility
subset (n_criteria_met > 0) is exactly the motility CSV (same record IDs, same lengths); every no-criterion record
falls in exactly one of the two other series, consistently by window_status and criteria_combination; each series
total equals step 11's manifest (n_listed; no_criterion_by_window_status; criteria_combination); per bin, the three
series add up to the count of all records; the >= 280-aa count of each series equals the sum of its bins from 280 aa
on, and the three add up to that of all records; no annotation text overlaps a bar, another text, a reference line
or a gridline; since 2026-12-06 the three series (n and n >= cut) equal the classes computed with
lib.tree_helpers.motility_class from the step-09 leaf table results/tables/tree_leaf_annotations.csv (has_* and
window_status), the table that step 14f draws its dots from.
Records with a genomic location but no annotated gene in their window (no step-05 gene list: tandem_cluster_size
empty) are listed in the legend text and the manifest (their 'full window examined' is nominal; ANALYSIS_LOG s. 32).
"""
import json
import re
import struct
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mtransforms  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import FuncFormatter, MaxNLocator, MultipleLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (INTERIM, MANIFESTS, RESULTS, ROOT, get_logger, load_config, read_csv_table,  # noqa: E402
                        write_step_manifest)
from lib.tree_helpers import (ABSENCE_NEEDS_FULL_WINDOW, CRITERIA, MOTILITY_CLASS_COLOUR_NAMES,  # noqa: E402
                              MOTILITY_CLASS_COLOURS, MOTILITY_CLASSES, NONE_COMBINATION, WINDOW_FULL, WINDOW_NONE,
                              WINDOW_TRUNCATED, motility_class, motility_class_labels, motility_class_windows)

STEP = "12b_length_histogram_supp_figure"
log = get_logger(STEP)

BIN = 10                                   # aa per bin, as in step 12
HEIGHT_MM = 100.0                          # figure height (width comes from config figures.supp_width_mm)
DPI = 600                                  # PNG resolution
MARGIN_MM = dict(left=18.0, right=6.0, top=4.0, bottom=15.0)   # fixed axes rectangle (no tight bbox)
FONT_PREFERENCE = ["Arial", "Liberation Sans", "DejaVu Sans"]
PT_TICK, PT_LABEL, PT_NOTE = 8, 9, 8       # font sizes in pt at final size
BAR_GAP_PT = 0.4                           # white gap between adjacent bars AND between stacked segments
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"   # primary text, secondary text/lines/axes, grid
AXIS_PT, GRID_PT, CUT_PT, MED_PT = 0.6, 0.5, 0.8, 0.8   # line widths in pt
SPINE_OFFSET_PT = 4                        # axes float 4 pt away from the bars so 1-count bars are not hidden
SWATCH_PT = 6.0                            # legend swatch (square), sits on the text baseline
LEGEND_INDENT_PT = 5.0                     # legend block indented from the "280 aa" label (swatches clear the line)
LINE_CLEARANCE_PT = 1.5                    # minimum distance of any annotation from the dashed/dotted lines
BASENAME = "SuppFig_archaellin_length_histogram"
# the three series, bottom first: key, in-figure label, colour (lib.tree_helpers: one source with step 14f)
SERIES = [(k, motility_class_labels()[k], MOTILITY_CLASS_COLOURS[k]) for k in MOTILITY_CLASSES]
NO_FEATURE_WINDOWS = motility_class_windows()["no_feature"]
NOT_ASSESSABLE_WINDOWS = motility_class_windows()["not_assessable"]
LEAF_TABLE = RESULTS / "tables" / "tree_leaf_annotations.csv"     # step 09 (cross-check with step 14f's dots)
PALETTE_VALIDATION = {   # node validate_palette.js ... --mode light --pairs all (2026-12-06)
    "command": 'validate_palette.js "#E2A520,#691432,#D0D0D0" --mode light --pairs all',
    "lightness_band": "FAIL for #691432 (L 0.35 < 0.43; a dark wine, separated by lightness) and #D0D0D0 (L 0.86)",
    "chroma_floor": "FAIL for #D0D0D0 only (chroma 0): by intent, a neutral grey for missing data (not assessable)",
    "cvd_worst_all_pairs": {"deltaE": 17.3, "type": "deutan", "pair": "#D0D0D0-#E2A520"}, "tritan_worst_deltaE": 15.1,
    "normal_vision_worst_all_pairs": {"deltaE": 17.9, "pair": "#D0D0D0-#E2A520"},
    "with_tree_colours": "step 14f (main unrooted tree, kingdom and niche branch versions) records the checks with "
                         "the branch colours, black and the branch grey; see lib.tree_helpers.MOTILITY_CLASS_COLOURS",
    "contrast_vs_white": "WARN #E2A520 2.12:1, #D0D0D0 1.50:1 (< 3:1); relief: in-figure legend with counts, source "
                         "tables in the legend text; #691432 passes",
    "exit_code": "1 (lightness band and the chroma floor of the neutral grey)",
    "until_2026_12_06": {"colours": ["#2a78d6", "#f47230", "#b3b3b3"],
                         "why_changed": "blue = Methanobacteriati on the trees; orange close to Thermoproteati; the "
                                        "series colours are now shared with the main unrooted tree (step 14f)"}}


def pick_font():
    """First available family of FONT_PREFERENCE and the font file matplotlib resolved for it."""
    for fam in FONT_PREFERENCE:
        try:
            return fam, fm.findfont(fm.FontProperties(family=fam), fallback_to_default=False)
        except ValueError:
            log.warning("font %s not available", fam)
    raise RuntimeError(f"none of {FONT_PREFERENCE} available")


def num(x):
    """Integer if the value is whole, else up to two decimals without trailing zeros (lengths are integers;
    medians/quartiles may be x.5 or x.25/x.75 by linear interpolation; one decimal printed 198.25 as 198.2)."""
    x = float(x)
    return f"{int(x):,}" if x.is_integer() else f"{x:,.2f}".rstrip("0")


def check(ok, msg):
    if not ok:
        sys.exit(f"CHECK FAILED: {msg}")


def stacked_segments(counts, gap_n):
    """Geometry (bottoms, heights; one row per series, bottom first) of stacked columns with a surface gap of gap_n
    counts between consecutive non-empty segments.

    Each gap is cut out of the LARGER of the two segments it separates (on its side of the boundary), so the column
    top (= the total) is exact and a small segment (1-3 archaellins, thinner than the gap) is never swallowed. A cut
    is made only if the segment keeps at least one gap of height; if neither segment can afford it (both shorter
    than ~2 gaps, ~7 archaellins here), the two segments touch."""
    counts = np.asarray(counts, dtype=float)                    # (k series, n bins)
    tops = np.cumsum(counts, axis=0)
    vis_lo, vis_hi = tops - counts, tops.copy()
    info = Counter()
    for b in range(counts.shape[1]):
        idx = [i for i in range(counts.shape[0]) if counts[i, b] > 0]
        info["bins_with_2plus_series"] += len(idx) > 1
        for below, above in zip(idx, idx[1:]):
            info["boundaries"] += 1
            # larger visible segment first; on a tie the lower one (as for two series)
            for i in sorted((below, above), key=lambda j: -(vis_hi[j, b] - vis_lo[j, b])):
                if vis_hi[i, b] - vis_lo[i, b] - gap_n >= gap_n:
                    if i == below:
                        vis_hi[i, b] -= gap_n
                        info["gaps_cut_from_lower_segment"] += 1
                    else:
                        vis_lo[i, b] += gap_n
                        info["gaps_cut_from_upper_segment"] += 1
                    break
            else:
                info["boundaries_touching_no_gap"] += 1
    info = {"gap_counts_equivalent": round(float(gap_n), 2), **{k: int(v) for k, v in info.items()}}
    return vis_lo, vis_hi - vis_lo, info


def make_figure(width_in, height_in, edges, ser, cut, med):
    """ser = the series (bottom first), each a dict with counts, colour, label, n, n_long, pct_long."""
    W, H = width_in * 25.4, height_in * 25.4          # mm
    m = MARGIN_MM
    axes_w_mm, axes_h_mm = W - m["left"] - m["right"], H - m["top"] - m["bottom"]
    fig = plt.figure(figsize=(width_in, height_in), facecolor="white")
    ax = fig.add_axes([m["left"] / W, m["bottom"] / H, axes_w_mm / W, axes_h_mm / H])
    ax.set_facecolor("white")

    # axes: x covers the data (bins 30-749, plus one bin of padding); y headroom holds the labels
    total = np.sum([s["counts"] for s in ser], axis=0)
    x_hi = int(edges[-1] + BIN)                        # one empty bin of padding after the last bar
    ax.set_xlim(0, x_hi)
    y_loc = MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10], integer=True)
    y_top = float(max(y_loc.tick_values(0, total.max() * 1.22)[-1], total.max() * 1.22))
    ax.set_ylim(0, y_top)

    # The gap between bars equals a 0.4-pt white edge, but is made by narrowing each bar (width BIN - gap)
    # instead of stroking an edge: a white stroke would eat 0.2 pt at the top of every bar and hide bars
    # of 1-2 proteins (including the 742-aa maximum), which are only ~0.05 mm tall here. The same 0.4-pt gap
    # separates the stacked segments (one gap width throughout, dataviz mark spec), made by geometry too.
    gap_aa = (BAR_GAP_PT / 72 * 25.4) / axes_w_mm * x_hi
    gap_n = (BAR_GAP_PT / 72 * 25.4) / axes_h_mm * y_top
    bottoms, heights, gap_info = stacked_segments([s["counts"] for s in ser], gap_n)
    x = edges[:-1] + gap_aa / 2
    bars = []
    for i, s in enumerate(ser):
        keep = heights[i] > 0
        bars.append(ax.bar(x[keep], heights[i][keep], bottom=bottoms[i][keep], width=BIN - gap_aa, align="edge",
                           color=s["colour"], linewidth=0, zorder=2, label=s["label"]))
    ax.xaxis.set_major_locator(MultipleLocator(100))
    ax.xaxis.set_minor_locator(MultipleLocator(50))
    ax.yaxis.set_major_locator(y_loc)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(round(v)):,}"))

    # light horizontal grid behind the bars
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=GRID_PT, zorder=0)
    ax.xaxis.grid(False)

    # spines and ticks
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(AXIS_PT)
        ax.spines[side].set_color(INK2)
        ax.spines[side].set_position(("outward", SPINE_OFFSET_PT))
    ax.tick_params(axis="both", which="major", direction="out", length=3.0, width=AXIS_PT, color=INK2,
                   labelsize=PT_TICK, labelcolor=INK, pad=2.5)
    ax.tick_params(axis="x", which="minor", direction="out", length=1.8, width=AXIS_PT, color=INK2)
    ax.set_xlabel("Protein length (aa)", fontsize=PT_LABEL, color=INK, labelpad=3)
    ax.set_ylabel("Number of archaellins", fontsize=PT_LABEL, color=INK, labelpad=4)

    # reference lines (drawn over the bars)
    vlines = [ax.axvline(cut, color=INK2, linewidth=CUT_PT, linestyle=(0, (4, 2.5)), zorder=3),
              ax.axvline(med, color=INK2, linewidth=MED_PT, linestyle=(0, (1, 2)), dash_capstyle="butt", zorder=3)]

    # labels in the headroom above the tallest bar; median label on the left of its line (the right side
    # would run into the cut-off line), cut-off label and the legend (every series: n and n >= cut) on the right
    texts = []
    y_txt = y_top * 0.985
    texts.append(ax.text(med - 3, y_txt, f"median {num(med)} aa\n({ser[0]['label']})", ha="right", va="top",
                         fontsize=PT_NOTE, color=INK2, linespacing=1.3, zorder=4))
    x0 = cut + 3

    def at(dx_pt, dy_pt):
        return mtransforms.offset_copy(ax.transData, fig=fig, x=dx_pt, y=dy_pt, units="points")

    # legend block: the column header (n, n >= cut) shares the baseline of the "280 aa" label (saves a row, so the
    # block stays above the next gridline); one row per series (swatch, label, n, n >= cut), baselines LH apart
    lh = PT_NOTE * 1.45
    base = [-PT_NOTE * 0.92 - lh * i for i in range(len(ser) + 1)]        # baselines (pt below y_txt)
    texts.append(ax.text(x0, y_txt, f"{cut} aa", ha="left", va="baseline", fontsize=PT_NOTE, color=INK2, zorder=4,
                         transform=at(0, base[0])))
    sw_dx = LEGEND_INDENT_PT
    lab_dx = sw_dx + SWATCH_PT + 4
    renderer = fig.canvas.get_renderer()

    def width_pt(t):
        return t.get_window_extent(renderer).width * 72 / fig.dpi

    labels = [ax.text(x0, y_txt, s["label"], ha="left", va="baseline", fontsize=PT_NOTE, color=INK, zorder=4,
                      transform=at(lab_dx, base[i + 1])) for i, s in enumerate(ser)]
    texts += labels
    col_n = lab_dx + max(width_pt(t) for t in labels) + 14
    n_txt = ["n"] + [f"{s['n']:,}" for s in ser]
    long_txt = [f"≥ {cut} aa"] + [f"{s['n_long']:,} ({s['pct_long']:.1f}%)" for s in ser]
    probe = [ax.text(0, 0, t, fontsize=PT_NOTE) for t in n_txt + long_txt]
    w_n = max(width_pt(t) for t in probe[:len(n_txt)])
    w_long = max(width_pt(t) for t in probe[len(n_txt):])
    for t in probe:
        t.remove()
    col_n_right = col_n + w_n
    col_long_right = col_n_right + 12 + w_long
    for i in range(len(ser) + 1):
        colour = INK2 if i == 0 else INK
        texts.append(ax.text(x0, y_txt, n_txt[i], ha="right", va="baseline", fontsize=PT_NOTE, color=colour,
                             zorder=4, transform=at(col_n_right, base[i])))
        texts.append(ax.text(x0, y_txt, long_txt[i], ha="right", va="baseline", fontsize=PT_NOTE, color=colour,
                             zorder=4, transform=at(col_long_right, base[i])))
    swatches = []
    for i, s in enumerate(ser):
        tr = fig.dpi_scale_trans + mtransforms.ScaledTranslation(x0, y_txt, ax.transData)
        sw = Rectangle((sw_dx / 72, (base[i + 1] - 0.2) / 72), SWATCH_PT / 72, SWATCH_PT / 72, transform=tr,
                       facecolor=s["colour"], edgecolor="none", linewidth=0, zorder=4, clip_on=False)
        ax.add_patch(sw)
        swatches.append(sw)
    return fig, ax, texts, swatches, bars, vlines, gap_info


def check_layout(fig, ax, texts, swatches, bars, vlines):
    """No annotation text or swatch overlaps a bar, another text, a reference line or a horizontal gridline
    (LINE_CLEARANCE_PT) or leaves the axes area (display coordinates)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [("text " + t.get_text().replace("\n", " "), t.get_window_extent(r)) for t in texts]
    boxes += [(f"swatch {i}", s.get_window_extent(r)) for i, s in enumerate(swatches)]
    bar_boxes = [p.get_window_extent(r) for c in bars for p in c.patches]
    ax_box = ax.get_window_extent(r)
    clear_px = LINE_CLEARANCE_PT * fig.dpi / 72
    line_x = [ax.transData.transform((ln.get_xdata()[0], 0))[0] for ln in vlines]
    y_lo, y_hi = ax.get_ylim()
    grid_y = [ax.transData.transform((0, t))[1] for t in ax.get_yticks() if y_lo < t <= y_hi]
    for name, b in boxes:
        for gy in grid_y:
            check(gy <= b.y0 - clear_px or gy >= b.y1 + clear_px, f"{name} is within {LINE_CLEARANCE_PT} pt of a "
                                                                   "gridline")
    for i, (name, b) in enumerate(boxes):
        check(b.x0 >= ax_box.x0 and b.x1 <= ax_box.x1 and b.y0 >= ax_box.y0 and b.y1 <= ax_box.y1,
              f"{name} leaves the axes area")
        hit = [bb for bb in bar_boxes if b.overlaps(bb)]
        check(not hit, f"{name} overlaps {len(hit)} bar(s)")
        for lx in line_x:
            check(lx <= b.x0 - clear_px or lx >= b.x1 + clear_px, f"{name} is within {LINE_CLEARANCE_PT} pt of a "
                                                                   "reference line")
        for name2, b2 in boxes[i + 1:]:
            check(not b.overlaps(b2), f"{name} overlaps {name2}")
    return len(boxes)


def read_svg_size(path):
    head = path.read_text(encoding="utf-8")[:2000]
    m = re.search(r'<svg[^>]*\bwidth="([\d.]+)pt"[^>]*\bheight="([\d.]+)pt"', head, re.S)
    return {"svg_width_pt": float(m.group(1)), "svg_height_pt": float(m.group(2))}


def read_png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    return struct.unpack(">II", head[16:24])


def join(items, last):
    """'a, b or c' / 'a and b' (last = 'or' / 'and')."""
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} {last} {items[-1]}"


def describe_seed(info: dict) -> str:
    """Legend phrase for the PSI-BLAST seed (USER 2026-11-15: the PI's alignment), from step 03b's seed_info.json."""
    lens = [int(c["n_residues"]) for c in info["candidates"]]
    master = info["master_name"].split("_")[0]
    return (f"an alignment of the N-terminal segments (signal peptide and α1 helix, {min(lens)}–{max(lens)} aa) of "
            f"{info['n_sequences']} classic archaellins (master sequence {master}, {info['master_length']} aa)")


def describe_stats(s, cut):
    return (f"n = {s['n']:,}; median {num(s['median'])} aa (interquartile range {num(s['q25'])}–{num(s['q75'])} aa); "
            f"range {num(s['min'])}–{num(s['max'])} aa; n ≥ {cut} aa: {s['n_long']:,} ({s['pct_long']:.1f}%)")


def build_legend(st, cfg, seed_text, none_by_window, no_gene_ids, src_names):
    gc, helix_min = cfg["genomic_context"], None
    for stage in cfg["funnel"]["stages"]:
        if stage["name"] == "helix_coverage":
            helix_min = stage["min"]
    kb = int(gc["window_bp"] / 1000)
    mot, neg, na, al, cut = st["motility"], st["no_feature"], st["not_assessable"], st["all"], st["cut"]
    n_ng = len(no_gene_ids)
    cn = MOTILITY_CLASS_COLOUR_NAMES
    strict = ABSENCE_NEEDS_FULL_WINDOW
    nf_what = "in a fully examined window" if strict else "in the examined window (contig ends included)"
    nominal = (f" For {n_ng} of the {neg['n']:,} ({join(no_gene_ids, 'and')}) the genome record has no annotated "
               f"gene within ±{kb} kb, so their full-window examination is nominal." if n_ng else "")
    para = [
        "Supplementary Figure SX. Length distribution of archaellins by motility-associated genomic context.",
        f"Stacked histogram of the protein length (amino acids, aa) of all {al['n']:,} unique archaellin sequences "
        f"of the archaellin tree, in {BIN}-aa bins: {mot['n']:,} with at least one motility criterion "
        f"({cn['motility']}, bottom), {neg['n']:,} with no motility feature {nf_what} ({cn['no_feature']}, middle) "
        f"and {na['n']:,} for which the criteria could not be assessed ({cn['not_assessable']}, top). Identical "
        "sequences from different genomes are counted once. The three groups and their colours are the same as "
        "those of the dots on the long (≥ " + f"{cut} aa) archaellins of the main unrooted tree (Figure X).",
        f"Archaellin homologues were identified by iterative PSI-BLAST, seeded with {seed_text}, "
        "against all archaeal proteins in NCBI Protein and UniParc. Hits were kept if they passed a "
        "sequence-quality filter (no unknown residue in the signal peptide and α1 helix, intact N-terminus), "
        "carried the signal peptide and α1 helix once, and if "
        f"they covered at least {helix_min:.0%} of the signal peptide + α1-helix query and were classified "
        "as archaellin by their best full-length match to the reference set. The motility criteria are: a FlaH "
        f"gene within ±{kb} kb of the archaellin gene; another archaellin gene separated by at most "
        f"{gc['archaellin_cluster_max_gap_genes']} genes (tandem archaellins); or a chemotaxis gene within "
        + (f"±{kb} kb. No motility feature: none of the three was found and the whole ±{kb}-kb window lies inside "
           f"the contig ({neg['n']:,}).{nominal} Not assessable: none was found, but a contig end lies inside the "
           f"window, so an absent gene may lie beyond it ({none_by_window.get(WINDOW_TRUNCATED, 0):,}), or the gene "
           f"has no genomic location ({none_by_window.get(WINDOW_NONE, 0):,}). See Methods for details." if strict else
           f"±{kb} kb. No motility feature: none of the three was found in the examined window, whether it lies "
           f"wholly inside the contig ({none_by_window.get(WINDOW_FULL, 0):,}) or a contig end lies inside it "
           f"({none_by_window.get(WINDOW_TRUNCATED, 0):,}; an absent gene may lie beyond the end).{nominal} Not "
           f"assessable: the gene has no genomic location ({none_by_window.get(WINDOW_NONE, 0):,}). See Methods for "
           "details."),
        f"Dashed line, {cut} aa, the cut-off below which archaellins generally lack an additional domain. "
        f"Dotted line, median length of the archaellins with at least one motility criterion "
        f"({num(mot['median'])} aa). The in-figure legend gives each series' n and its number of sequences "
        f"≥ {cut} aa (percentage of the series).",
        f"At least one motility criterion: {describe_stats(mot, cut)}.",
        f"No motility feature ({'full window examined' if strict else 'window examined, incl. contig ends'}): "
        f"{describe_stats(neg, cut)}.",
        f"Not assessable: {describe_stats(na, cut)}.",
        f"All: {describe_stats(al, cut)}.",
        f"Source data: {src_names[0]} (column length_aa; the archaellins with at least one criterion) and "
        f"{src_names[1]} (columns length_aa, n_criteria_met, window_status; every archaellin of the tree; "
        "n_criteria_met = 0 with window_status " + " or ".join(f"'{w}'" for w in NO_FEATURE_WINDOWS)
        + ": no motility feature; with " + " or ".join(f"'{w}'" for w in NOT_ASSESSABLE_WINDOWS)
        + ": not assessable).",
    ]
    return "\n\n".join(para) + "\n"


def series_stats(lengths, cut):
    n, n_long = len(lengths), int((lengths >= cut).sum())
    return {"n": n, "median": float(lengths.median()), "min": int(lengths.min()), "max": int(lengths.max()),
            "q25": float(lengths.quantile(.25)), "q75": float(lengths.quantile(.75)),
            "n_long": n_long, "pct_long": 100.0 * n_long / n}


def main():
    cfg = load_config()
    cut = int(cfg["hits"]["long_length_flag_aa"])                 # 280
    width_mm = float(cfg["figures"]["supp_width_mm"])             # 210 (A4 width)
    width_in, height_in = width_mm / 25.4, HEIGHT_MM / 25.4
    tree = cfg["motility_annotation"]["tree"]
    n_expected = int(cfg["funnel"]["trees"][tree]["expected_n_leaves"])
    check(cut % BIN == 0, f"cut-off {cut} is not a bin edge (bins of {BIN} aa)")

    # inputs: the motility CSV (bottom series) and every record of the tree (the other two series)
    src = RESULTS / "tables" / "archaellins_FlaH_tandem_chemotaxis.csv"
    src_all = ROOT / cfg["motility_annotation"]["table"]
    man11 = MANIFESTS / "11_archaellin_motility_table.json"
    mot = read_csv_table(src, usecols=["record_id", "length_aa"])
    rec = pd.read_csv(src_all, sep="\t", dtype=str, keep_default_na=False,
                      usecols=["record_id", "length_aa", "n_criteria_met", "window_status", "criteria_combination",
                               "tandem_cluster_size"])
    rec["n_criteria_met"] = rec["n_criteria_met"].astype(int)
    check(rec["record_id"].is_unique and mot["record_id"].is_unique, "duplicate record IDs")
    check(len(rec) == n_expected, f"{src_all.name}: {len(rec)} records, expected_n_leaves {n_expected}")
    met = rec[rec["n_criteria_met"] > 0].set_index("record_id")["length_aa"].sort_index()
    mot_len = mot.set_index("record_id")["length_aa"].sort_index()
    check(met.index.equals(mot_len.index), f"motility subset of {src_all.name} != {src.name} (record IDs)")
    check((met.astype(int) == mot_len.astype(int)).all(), f"lengths differ between {src_all.name} and {src.name}")
    none = rec[rec["n_criteria_met"] == 0]
    none_by_window = dict(Counter(none["window_status"]))
    check(len(none) == n_expected - len(mot), f"no-criterion records {len(none)} != {n_expected} - {len(mot)}")
    check(set(none_by_window) <= {*NO_FEATURE_WINDOWS, *NOT_ASSESSABLE_WINDOWS},
          f"unknown window_status {set(none_by_window)}")
    neg = none[none["window_status"].isin(NO_FEATURE_WINDOWS)]
    na = none[none["window_status"].isin(NOT_ASSESSABLE_WINDOWS)]
    check(len(neg) + len(na) == len(none), "no-criterion records not split into exactly two series")
    # step 11's own labels agree with the split
    check(neg["criteria_combination"].isin([NONE_COMBINATION[w] for w in NO_FEATURE_WINDOWS]).all()
          and na["criteria_combination"].isin([NONE_COMBINATION[w] for w in NOT_ASSESSABLE_WINDOWS]).all(),
          "criteria_combination disagrees with window_status for the no-criterion records")
    s11 = json.loads(man11.read_text(encoding="utf-8"))["stats"]
    m_by_window, m_combo = s11["no_criterion_by_window_status"], s11["criteria_combination"]
    expect11 = {"motility": s11["n_listed"],
                "no_feature": sum(m_by_window.get(w, 0) for w in NO_FEATURE_WINDOWS),
                "not_assessable": sum(m_by_window.get(w, 0) for w in NOT_ASSESSABLE_WINDOWS)}
    check(expect11["no_feature"] == sum(m_combo.get(NONE_COMBINATION[w], 0) for w in NO_FEATURE_WINDOWS)
          and expect11["not_assessable"] == sum(m_combo.get(NONE_COMBINATION[w], 0) for w in NOT_ASSESSABLE_WINDOWS),
          "step-11 manifest: no_criterion_by_window_status disagrees with criteria_combination")
    got = {"motility": len(mot), "no_feature": len(neg), "not_assessable": len(na)}
    check(s11["n_archaellin_records"] == n_expected and got == expect11 and m_by_window == none_by_window,
          f"series totals {got} != step-11 manifest {expect11} (records {s11['n_archaellin_records']})")
    # located records without an annotated gene in their window (no step-05 gene list -> no tandem-table row)
    no_gene = rec[(rec["window_status"] != WINDOW_NONE) & (rec["tandem_cluster_size"] == "")]
    no_gene_ids = sorted(no_gene["record_id"])
    check(set(no_gene_ids) <= set(neg["record_id"]), f"records without annotated genes outside the no-feature series: "
                                                     f"{sorted(set(no_gene_ids) - set(neg['record_id']))}")
    log.info("located records without an annotated gene in the window (nominal full window): %s", no_gene_ids)

    # cross-check (2026-12-06): the three series = lib.tree_helpers.motility_class on the step-09 leaf table, the
    # table that step 14f draws its >= cut dots from (n and n >= cut per class)
    lt = read_csv_table(LEAF_TABLE, usecols=["leaf_id", "length_aa", "window_status", *[c for _, c in CRITERIA]])
    check(set(lt["leaf_id"]) == set(rec["record_id"]), f"{LEAF_TABLE.name}: leaves != {src_all.name} records")
    lt_cls = [motility_class(any(r[c] == "True" for _, c in CRITERIA), r["window_status"]) for _, r in lt.iterrows()]
    lt_len = lt["length_aa"].astype(int).to_numpy()
    leaf_table_counts = {k: {"n": sum(c == k for c in lt_cls),
                             "n_long": int(sum(c == k and L >= cut for c, L in zip(lt_cls, lt_len)))}
                         for k in MOTILITY_CLASSES}
    lengths = {"motility": mot["length_aa"].astype(int), "no_feature": neg["length_aa"].astype(int),
               "not_assessable": na["length_aa"].astype(int)}
    l_all = rec["length_aa"].astype(int)
    edges = np.arange((l_all.min() // BIN) * BIN, (l_all.max() // BIN + 1) * BIN + 1, BIN)
    counts = {k: np.histogram(v, bins=edges)[0] for k, v in lengths.items()}
    c_all, _ = np.histogram(l_all, bins=edges)
    check(np.array_equal(np.sum(list(counts.values()), axis=0), c_all),
          "per-bin sums of the three series != per-bin counts of all records")
    check(all(counts[k].sum() == got[k] for k in got) and c_all.sum() == n_expected, "bin totals")
    st = {"cut": cut, **{k: series_stats(v, cut) for k, v in lengths.items()}, "all": series_stats(l_all, cut)}
    long_bins = edges[:-1] >= cut
    for k, c in (*counts.items(), ("all", c_all)):
        check(int(c[long_bins].sum()) == st[k]["n_long"], f"{k}: n >= {cut} from bins != from lengths")
    check(sum(st[k]["n_long"] for k in counts) == st["all"]["n_long"], f"n >= {cut}: series do not add up to all")
    hist_counts = {k: {"n": st[k]["n"], "n_long": st[k]["n_long"]} for k in MOTILITY_CLASSES}
    check(hist_counts == leaf_table_counts, f"series {hist_counts} != leaf-table classes {leaf_table_counts}")
    for k in (*counts, "all"):
        log.info("%s: n=%d, >= %d aa: %d (%.1f%%), median %s", k, st[k]["n"], cut, st[k]["n_long"],
                 st[k]["pct_long"], num(st[k]["median"]))

    # fonts and matplotlib text settings (absolute pt at final size; editable text in the SVG)
    font, font_file = pick_font()
    log.info("font used: %s (%s)", font, font_file)
    plt.rcParams.update({"font.family": [font], "font.size": PT_TICK,
                         "svg.fonttype": "none", "svg.hashsalt": STEP, "axes.unicode_minus": True})

    out_dir = RESULTS / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = {ext: out_dir / f"{BASENAME}.{ext}" for ext in ("svg", "png")}
    out_legend = out_dir / f"{BASENAME}_legend.txt"

    ser = [{**st[k], "counts": counts[k], "colour": colour, "label": label} for k, label, colour in SERIES]
    fig, ax, texts, swatches, bars, vlines, gap_info = make_figure(width_in, height_in, edges, ser, cut,
                                                                   st["motility"]["median"])
    n_checked = check_layout(fig, ax, texts, swatches, bars, vlines)
    log.info("layout check: %d text/swatch boxes, no overlap; stack gap: %s", n_checked, gap_info)
    fig.savefig(out["svg"], format="svg", metadata={"Date": None, "Title": BASENAME})
    # Agg truncates the pixel size (4960.63 -> 4960); round it to the nearest pixel instead (size change
    # 0.004 mm); the +0.01 px guards against floating-point truncation
    px_w, px_h = round(width_in * DPI), round(height_in * DPI)
    fig.set_size_inches((px_w + 0.01) / DPI, (px_h + 0.01) / DPI)
    fig.savefig(out["png"], format="png", dpi=DPI)
    plt.close(fig)

    seed_file = INTERIM / "seeds" / f"{cfg['psiblast']['seed']['name']}.seed_info.json"
    seed_info = json.loads(seed_file.read_text(encoding="utf-8"))
    seeded = seed_info["alignment"]
    legend = build_legend(st, cfg, describe_seed(seed_info), none_by_window, no_gene_ids, (src.name, src_all.name))
    out_legend.write_text(legend, encoding="utf-8")

    # verification of the written files
    svg = read_svg_size(out["svg"])
    png_w, png_h = read_png_size(out["png"])
    svg_text = out["svg"].read_text(encoding="utf-8")
    ver = {**svg, "png_width_px": png_w, "png_height_px": png_h, "svg_text_elements": svg_text.count("<text"),
           "expected_width_pt": round(width_mm / 25.4 * 72, 1), "expected_height_pt": round(height_in * 72, 1),
           "expected_png_width_px": px_w}
    assert abs(svg["svg_width_pt"] - width_mm / 25.4 * 72) < 0.1, ver
    assert abs(svg["svg_height_pt"] - height_in * 72) < 0.1, ver
    assert png_w == px_w and png_h == px_h, ver
    assert ver["svg_text_elements"] > 0, ver
    log.info("verified: %s", ver)

    params = {"width_mm": width_mm, "height_mm": HEIGHT_MM, "dpi": DPI, "margins_mm": MARGIN_MM,
              "font_family_used": font, "font_file": font_file, "font_preference": FONT_PREFERENCE,
              "font_sizes_pt": {"tick_labels": PT_TICK, "axis_labels": PT_LABEL, "annotations": PT_NOTE},
              "svg_fonttype": "none",
              "matplotlib_version": matplotlib.__version__, "bin_aa": BIN, "cutoff_aa": cut, "seed_alignment": seeded,
              "tree": tree, "expected_n_leaves": n_expected,
              "series_bottom_first": [{"key": k, "label": label, "colour": colour} for k, label, colour in SERIES],
              "colour_source": "lib.tree_helpers.MOTILITY_CLASS_COLOURS (shared with step 14f's overlay dots)",
              "absence_needs_full_window": ABSENCE_NEEDS_FULL_WINDOW,
              "series_definitions": {
                  "motility": f"{src.name} (n_criteria_met > 0 in {src_all.name}, checked identical)",
                  "no_feature": f"{src_all.name}: n_criteria_met = 0 and window_status in "
                                f"{list(NO_FEATURE_WINDOWS)}",
                  "not_assessable": f"{src_all.name}: n_criteria_met = 0 and window_status in "
                                    f"{list(NOT_ASSESSABLE_WINDOWS)}",
                  "rule": "step 11's categories as they are (the circular figure's tandem gene-count rule is not "
                          "used: undecided)"},
              "median_line": "median of the motility series (>= 1 criterion)",
              "colors": {**{f"bars_{k}": colour for k, _, colour in SERIES}, "ink_primary": INK,
                         "ink_secondary": INK2, "grid": GRID},
              "palette_validation": PALETTE_VALIDATION,
              "line_widths_pt": {"bar_gap_and_stack_gap": BAR_GAP_PT, "axes_and_ticks": AXIS_PT, "grid": GRID_PT,
                                 "cutoff_line": CUT_PT, "median_line": MED_PT},
              "swatch_pt": SWATCH_PT, "legend_indent_pt": LEGEND_INDENT_PT,
              "line_clearance_pt": LINE_CLEARANCE_PT, "spine_offset_pt": SPINE_OFFSET_PT, "bbox_inches_tight": False}
    stats = {**st, "no_criterion_by_window_status": none_by_window, "leaf_table_class_counts": leaf_table_counts,
             "step11_manifest_series_totals": expect11,
             "no_annotated_gene_in_window": {"n": len(no_gene_ids), "record_ids": no_gene_ids,
                                             "note": "genomic location found but no annotated gene within the "
                                                     "window: 'full window examined' is nominal (in no_feature)"},
             "bins": {"edges_aa": [int(edges[0]), int(edges[-1])], "n_bins": int(len(edges) - 1),
                      "max_column_total": int(c_all.max())},
             "stack_gap": gap_info, "layout_boxes_checked": n_checked,
             "checks_passed": ["records == expected_n_leaves", "motility subset == motility CSV (IDs, lengths)",
                               "no-criterion records split into exactly two series (window_status and "
                               "criteria_combination agree)", "series totals == step-11 manifest",
                               "per-bin sum of the three series == all", f"n >= {cut} from bins == from lengths",
                               f"n >= {cut}: three series add up to all",
                               "series (n, n >= cut) == lib.tree_helpers.motility_class on the step-09 leaf table",
                               "no text/bar/reference-line/gridline overlap"],
             **ver}
    write_step_manifest(STEP, params=params, inputs=[src, src_all, man11, seed_file, LEAF_TABLE],
                        outputs=[*out.values(), out_legend], stats=stats,
                        notes=["USER 2026-11-29: 'in the length histogram plot, I want to add the non filter passing "
                               "as stacked bar (different color for the stacked)'",
                               "USER 2026-11-29: 'I want the stacked bar to differentiae 3 conditions, at least one "
                               "motility filter, positive no motility feature and not assesable' -> three series: "
                               ">= 1 criterion / no motility feature (full window examined) / not assessable.",
                               "USER 2026-12-06 (main unrooted tree): '... length >=280aa colored by criteria (this "
                               "will require changing the colors also in the length histogram)' -> series colours "
                               "from lib.tree_helpers.MOTILITY_CLASS_COLOURS, shared with step 14f."])
    log.info("wrote %s", ", ".join(str(p) for p in (*out.values(), out_legend)))


if __name__ == "__main__":
    main()
