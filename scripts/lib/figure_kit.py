"""Print-figure helpers shared by steps 14 and 14b (2026-11-23).

* Font: matplotlib's font file + fontTools advance widths, to lay out keys before drawing.
* setup_matplotlib(): Arial 8 pt, live text in SVG (fonttype none), fixed SVG hash
  salt and no dates -> byte-identical files on re-runs; path simplification off (exact geometry).
* new_page(): figure W x H pt with an overlay axes in pt (x right, y down; 1 data unit = 1 pt at final size).
* key_layout()/draw_key(): typeset key (bold title, swatch, label, count column, rule, Total), 1..n columns.
* scalebar_layout()/draw_scalebar(): 1-2-5 scale bar <= SCALEBAR_MAX_FRAC of the page width.
* occupancy()/place(): empty-corner search on a 1-pt grid of the drawing.
* save_outputs()/verify_outputs(): SVG and PNG (600 dpi, pixel size rounded; no PDF since 2026-11-24) and checks
  of the written files.
"""
from __future__ import annotations

import math
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fontTools.ttLib import TTFont  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

FONT_PREFERENCE = ["Arial", "Liberation Sans", "DejaVu Sans"]
PT_TEXT = 8.0                         # key text, scale-bar label, annotations (pt at final size)
ROW_PT, SWATCH_PT, SWATCH_GAP_PT, COL_GAP_PT, KEY_COL_SEP_PT = 11.0, 7.0, 4.0, 10.0, 16.0
CLEARANCE_PT = 4.0                    # empty space required around a key / scale bar inside the drawing's box
SCALEBAR_MAX_FRAC = 0.2
SCALEBAR_LINE_PT, SCALEBAR_TICK_PT = 0.6, 3.0
DPI = 600
MM = 72 / 25.4                        # pt per mm
INK, INK2 = "#0b0b0b", "#52514e"     # primary / secondary text and lines (as in step 12b)
SVG_NS = "{http://www.w3.org/2000/svg}"


class Font:
    """Font family resolved by matplotlib + advance-width metrics from the TrueType file (fontTools)."""

    def __init__(self, log=None):
        for fam in FONT_PREFERENCE:
            try:
                self.family = fam
                self.path = fm.findfont(fm.FontProperties(family=fam), fallback_to_default=False)
                self.path_bold = fm.findfont(fm.FontProperties(family=fam, weight="bold"), fallback_to_default=False)
                break
            except ValueError:
                if log:
                    log.warning("font %s not available", fam)
        else:
            raise RuntimeError(f"none of {FONT_PREFERENCE} available")
        self._m = {}
        for key, p in (("normal", self.path), ("bold", self.path_bold)):
            f = TTFont(p, lazy=True)
            self._m[key] = (f.getBestCmap(), f["hmtx"].metrics, f["head"].unitsPerEm,
                            f["OS/2"].sCapHeight or 0.716 * f["head"].unitsPerEm, abs(f["hhea"].descent))

    def width(self, text: str, size: float = PT_TEXT, weight: str = "normal") -> float:
        cmap, hmtx, upm, _, _ = self._m[weight]
        return sum(hmtx[cmap.get(ord(c), cmap.get(ord("?")))][0] for c in text) / upm * size

    def cap(self, size: float = PT_TEXT) -> float:
        _, _, upm, cap, _ = self._m["normal"]
        return cap / upm * size

    def descent(self, size: float = PT_TEXT) -> float:
        _, _, upm, _, desc = self._m["normal"]
        return desc / upm * size


def setup_matplotlib(font: Font, salt: str) -> dict:
    """Call after importing pyCirclize: it sets savefig.bbox = 'tight' and pad 0.5 in on import, which would change
    the page size; here the page is exactly the figure."""
    plt.rcParams.update({"font.family": [font.family], "font.size": PT_TEXT,
                         "svg.fonttype": "none", "svg.hashsalt": salt, "path.simplify": False,
                         "savefig.bbox": "standard", "savefig.pad_inches": 0.0})
    return {"svg_fonttype": "none", "svg_hashsalt": salt, "path_simplify": False,
            "savefig_bbox": "standard", "matplotlib": matplotlib.__version__}


def new_page(W: float, H: float):
    fig = plt.figure(figsize=(W / 72, H / 72))
    fig.patch.set_facecolor("#ffffff")
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.set_axis_off()
    return fig, ax


# --------------------------------------------------------------------------- #
# Keys and scale bar
# --------------------------------------------------------------------------- #
def key_layout(font: Font, title: str, entries: list[dict], total: int | None = None, ncol: int = 1,
               count_header: str = "leaves") -> dict:
    """entries: {label, colour, n (int or None), swatch: square|line|dot|ring, lw/ms optional}. Column-major."""
    rows = math.ceil(len(entries) / ncol)
    cols = [entries[j * rows:(j + 1) * rows] for j in range(ncol)]
    cols = [c for c in cols if c]
    cnts = [f"{e['n']:,}" for e in entries if e.get("n") is not None] + ([f"{total:,}"] if total is not None else [])
    cnt_w = max([font.width(s) for s in cnts] + [font.width(count_header)])
    title_w = font.width(title, PT_TEXT, "bold")
    x, spec = 0.0, []
    for j, col in enumerate(cols):
        labels = [e["label"] for e in col] + (["Total"] if total is not None and j == len(cols) - 1 else [])
        x_lab = x + SWATCH_PT + SWATCH_GAP_PT
        x_cnt = x_lab + max(font.width(lb) for lb in labels) + COL_GAP_PT + cnt_w
        if j == 0:
            x_cnt = max(x_cnt, x + title_w + COL_GAP_PT + font.width(count_header))
        spec.append({"x0": x, "x_lab": x_lab, "x_cnt": x_cnt, "entries": col})
        x = x_cnt + KEY_COL_SEP_PT
    cap = font.cap()
    base0 = cap
    row_base = [base0 + ROW_PT * (i + 1) for i in range(rows)]
    rule_y = total_base = None
    bottom = row_base[-1]
    if total is not None:
        rule_y = bottom + ROW_PT * 0.45
        total_base = bottom + ROW_PT * 1.1
        bottom = total_base
    return {"w": spec[-1]["x_cnt"], "h": bottom + font.descent(), "title": title, "spec": spec, "base0": base0,
            "row_base": row_base, "rule_y": rule_y, "total_base": total_base, "total": total, "cap": cap,
            "count_header": count_header, "ncol": len(cols)}


def draw_swatch(ax, e: dict, x: float, yc: float, z: float = 4):
    kind = e.get("swatch", "square")
    if kind == "square":
        ax.add_patch(Rectangle((x, yc - SWATCH_PT / 2), SWATCH_PT, SWATCH_PT, facecolor=e["colour"], edgecolor=INK2,
                               linewidth=0.25, clip_on=False, zorder=z))
    elif kind == "line":
        ax.add_line(Line2D([x, x + SWATCH_PT], [yc, yc], color=e["colour"], linewidth=e.get("lw", 1.5),
                           solid_capstyle="butt", clip_on=False, zorder=z))
    elif kind in ("dot", "ring"):
        face = e["colour"] if kind == "dot" else "#ffffff"
        edge = e.get("mec", "#ffffff") if kind == "dot" else e["colour"]
        ax.scatter([x + SWATCH_PT / 2], [yc], s=e.get("ms", SWATCH_PT) ** 2, marker="o", facecolors=face,
                   edgecolors=edge, linewidths=e.get("mew", 0.4), clip_on=False, zorder=z)
    elif kind == "none":            # a key row without a symbol (e.g. items that are not marked in the figure)
        return
    else:
        raise ValueError(kind)


def draw_key(ax, kl: dict, x: float, y: float):
    kw = {"fontsize": PT_TEXT, "color": INK, "va": "baseline", "clip_on": False, "zorder": 5}
    ax.text(x, y + kl["base0"], kl["title"], ha="left", fontweight="bold", **kw)
    for col in kl["spec"]:
        ax.text(x + col["x_cnt"], y + kl["base0"], kl["count_header"], ha="right", **{**kw, "color": INK2})
        for e, b in zip(col["entries"], kl["row_base"]):
            draw_swatch(ax, e, x + col["x0"], y + b - kl["cap"] / 2)
            ax.text(x + col["x_lab"], y + b, e["label"], ha="left", **kw)
            if e.get("n") is not None:
                ax.text(x + col["x_cnt"], y + b, f"{e['n']:,}", ha="right", **kw)
    if kl["total"] is not None:
        last = kl["spec"][-1]
        ax.add_line(Line2D([x + last["x_lab"], x + last["x_cnt"]], [y + kl["rule_y"]] * 2, color=INK2, linewidth=0.4,
                           solid_capstyle="butt", clip_on=False, zorder=5))
        ax.text(x + last["x_lab"], y + kl["total_base"], "Total", ha="left", **kw)
        ax.text(x + last["x_cnt"], y + kl["total_base"], f"{kl['total']:,}", ha="right", **kw)


def key_texts(kl: dict) -> list[str]:
    out = [kl["title"], kl["count_header"]] + [e["label"] for c in kl["spec"] for e in c["entries"]]
    out += [f"{e['n']:,}" for c in kl["spec"] for e in c["entries"] if e.get("n") is not None]
    if kl["total"] is not None:
        out += ["Total", f"{kl['total']:,}"]
    return out


def scalebar_layout(font: Font, pt_per_unit: float, page_w: float, what: str = "per site") -> dict:
    cands = [m * 10 ** e for e in range(-3, 4) for m in (1, 2, 5)]
    value = max(v for v in cands if v * pt_per_unit <= SCALEBAR_MAX_FRAC * page_w)
    label = f"{value:g} {'substitution' if value == 1 else 'substitutions'} {what}"
    L = value * pt_per_unit
    lw = font.width(label)
    base = SCALEBAR_TICK_PT + 2.0 + font.cap()
    return {"value": value, "label": label, "length_pt": L, "w": max(L, lw), "h": base + font.descent(),
            "line_y": SCALEBAR_TICK_PT / 2, "base": base, "label_w": lw, "pt_per_unit": pt_per_unit}


def draw_scalebar(ax, x: float, y: float, sl: dict) -> tuple[float, float]:
    x0 = x + (sl["w"] - sl["length_pt"]) / 2
    x1 = x0 + sl["length_pt"]
    kw = {"color": INK, "linewidth": SCALEBAR_LINE_PT, "solid_capstyle": "butt", "clip_on": False, "zorder": 5}
    ax.add_line(Line2D([x0, x1], [y + sl["line_y"]] * 2, **kw))
    for xx in (x0, x1):
        ax.add_line(Line2D([xx, xx], [y, y + SCALEBAR_TICK_PT], **kw))
    ax.text(x + sl["w"] / 2, y + sl["base"], sl["label"], ha="center", va="baseline", fontsize=PT_TEXT, color=INK,
            clip_on=False, zorder=5)
    return x0, x1


# --------------------------------------------------------------------------- #
# Placement
# --------------------------------------------------------------------------- #
def occupancy(segs: np.ndarray, boxes: np.ndarray, W: float, H: float, cell: float = 1.0) -> np.ndarray:
    """Boolean grid (rows = y, cols = x; 1 cell = `cell` pt) of cells touched by segments (x0,y0,x1,y1) and square
    boxes (cx, cy, half side)."""
    nx, ny = int(math.ceil(W / cell)) + 1, int(math.ceil(H / cell)) + 1
    occ = np.zeros((ny, nx), bool)
    if len(segs):
        x0, y0, x1, y1 = segs.T
        n = np.maximum(2, np.ceil(np.hypot(x1 - x0, y1 - y0) / (cell / 2)).astype(int) + 1)
        idx = np.repeat(np.arange(len(segs)), n)
        t = np.concatenate([np.linspace(0, 1, k) for k in n])
        xs = np.clip(((x0[idx] + t * (x1 - x0)[idx]) / cell).astype(int), 0, nx - 1)
        ys = np.clip(((y0[idx] + t * (y1 - y0)[idx]) / cell).astype(int), 0, ny - 1)
        occ[ys, xs] = True
    for cx, cy, r in boxes:
        occ[max(0, int((cy - r) / cell)):int((cy + r) / cell) + 1, max(0, int((cx - r) / cell)):int((cx + r) / cell) + 1] = True
    return occ


def box_free(occ, x, y, w, h, cell=1.0, clear=CLEARANCE_PT) -> bool:
    r0, r1 = max(0, int((y - clear) / cell)), int(math.ceil((y + h + clear) / cell)) + 1
    c0, c1 = max(0, int((x - clear) / cell)), int(math.ceil((x + w + clear) / cell)) + 1
    return not occ[r0:r1, c0:c1].any()


def place(occ, area, w, h, order, taken) -> tuple[str, float, float] | None:
    ax0, ay0, ax1, ay1 = area
    pos = {"top-left": (ax0, ay0), "top-right": (ax1 - w, ay0), "bottom-left": (ax0, ay1 - h),
           "bottom-right": (ax1 - w, ay1 - h)}
    for name in order:
        if name in taken:
            continue
        x, y = pos[name]
        if box_free(occ, x, y, w, h):
            return name, x, y
    return None


# --------------------------------------------------------------------------- #
# Writing and checking the files
# --------------------------------------------------------------------------- #
def save_outputs(fig, out: dict, W: float, H: float, title: str, creator: str) -> tuple[int, int]:
    """SVG (live text) and PNG (600 dpi). USER 2026-11-24: "stop exporting images as PDF. png and svg is sufficient"
    (until then a PDF with embedded TrueType text was written too)."""
    if set(out) != {"svg", "png"}:
        raise ValueError(f"figures are written as SVG and PNG only, got {sorted(out)}")
    fig.savefig(out["svg"], format="svg", metadata={"Date": None, "Title": title})
    # Agg truncates the pixel size; round it to the nearest pixel instead (+0.01 px guards against truncation)
    px_w, px_h = round(W / 72 * DPI), round(H / 72 * DPI)
    fig.set_size_inches((px_w + 0.01) / DPI, (px_h + 0.01) / DPI)
    fig.savefig(out["png"], format="png", dpi=DPI)
    plt.close(fig)
    return px_w, px_h


def svg_facts(path: Path) -> dict:
    """Page size of a matplotlib SVG (root width/height in pt and the viewBox) and the font families of its text."""
    root = ET.parse(path).getroot()
    w, h = (float(re.sub(r"pt$", "", root.get(k))) for k in ("width", "height"))
    vb = [float(v) for v in root.get("viewBox", "0 0 0 0").split()]
    fams = set()
    for t in root.iter(f"{SVG_NS}text"):
        m = re.search(r"font-family:\s*([^;]+)", t.get("style") or "")
        if m:
            fams.add(m.group(1).strip().strip("'\""))
    return {"svg_width_pt": w, "svg_height_pt": h, "svg_viewbox": vb, "svg_font_families": sorted(fams)}


def png_facts(path: Path) -> dict:
    data = path.read_bytes()
    w, h = struct.unpack(">II", data[16:24])
    i = data.find(b"pHYs")
    dpi = None
    if i > 0:
        px, py, unit = struct.unpack(">IIB", data[i + 4:i + 13])
        dpi = round(px * 0.0254, 2) if unit == 1 else None
    return {"png_width_px": w, "png_height_px": h, "png_dpi": dpi}


def svg_texts(path: Path) -> list[str]:
    return ["".join(t.itertext()) for t in ET.parse(path).getroot().iter(f"{SVG_NS}text")]


def verify_outputs(out: dict, W: float, H: float, px: tuple[int, int], expected_text: list[str]) -> dict:
    """SVG page size (width/height and viewBox, pt), PNG size and dpi, expected strings as live SVG text.
    Raises AssertionError on failure. (No PDF since 2026-11-24.)"""
    svg, png = svg_facts(out["svg"]), png_facts(out["png"])
    texts = svg_texts(out["svg"])
    ver = {**svg, **png, "svg_text_elements": len(texts), "svg_bytes": out["svg"].stat().st_size,
           "png_bytes": out["png"].stat().st_size, "expected_page_size_pt": [round(W, 3), round(H, 3)],
           "expected_png_px": list(px)}
    assert abs(svg["svg_width_pt"] - W) < 0.1 and abs(svg["svg_height_pt"] - H) < 0.1, ver
    assert abs(svg["svg_viewbox"][2] - W) < 0.1 and abs(svg["svg_viewbox"][3] - H) < 0.1, ver
    assert png["png_width_px"] == px[0] and png["png_height_px"] == px[1] and png["png_dpi"] == DPI, ver
    missing = [t for t in expected_text if t not in texts]
    assert not missing, f"text missing from the SVG: {missing}"
    return ver


# --------------------------------------------------------------------------- #
# Labels next to markers, and the solved-structure circles (steps 14, 14b; 2026-11-23)
# --------------------------------------------------------------------------- #
def group_points(pts: np.ndarray, thr: float) -> list[list[int]]:
    """Single-linkage groups of points closer than thr."""
    n = len(pts)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if math.hypot(*(pts[i] - pts[j])) < thr:
                parent[find(i)] = find(j)
    groups: dict = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return sorted(groups.values(), key=lambda g: min(g))


def place_labels(items: list[dict], occ_hard: np.ndarray, occ_soft: np.ndarray, font: Font, W: float, H: float,
                 M: float, centre: tuple[float, float], size: float) -> list[dict]:
    """Labels next to marker groups. items: {text, pts [(x, y)], r (marker radius), optional leader_after (pt), box}.
    Candidates around each marker (outermost from `centre` first): the label box to the right, left, above or below
    (centred or edge-aligned) or at one of the four diagonals, with its nearest edge/corner `gap` pt beyond the
    marker (gap 2-50 pt, smallest first). A label may not touch occ_hard (markers, keys, other labels); cost = occ_soft cells
    under it (branches) + 25 per gap step + 3 x (1 - outwardness) + a small marker rank. leader = gap >
    leader_after (default 5 pt). occ_hard is updated with the placed labels.
    Since 2026-11-29 (smaller structure circles, USER "the dots for structures ... are huge"): + CROSS_COST per crossing,
    i.e. for a candidate whose leader (marker -> label centre) would cross a leader or a label box placed before, or
    whose box would cover a leader placed before. The crossings left are counted in each label ('crossings')."""
    cx, cy = centre
    placed_leaders, placed_boxes = [], []
    cap = font.cap(size)
    gaps = (2.0, 5.0, 9.0, 14.0, 20.0, 28.0, 38.0, 50.0)   # wider gaps (with leaders) only if needed
    s2 = math.sqrt(0.5)
    out = []
    for it in items:
        w = font.width(it["text"], size) + 2.0
        h = cap + 2.0
        pts = sorted(it["pts"], key=lambda p: -math.hypot(p[0] - cx, p[1] - cy))
        best = None
        for pr, (px, py) in enumerate(pts):
            ox, oy = px - cx, py - cy
            on = math.hypot(ox, oy) or 1.0
            ox, oy = ox / on, oy / on
            for gi, gap in enumerate(gaps):
                R = it["r"] + gap
                cands = [(px + R + w / 2, py), (px - R - w / 2, py),                       # right, left
                         (px, py - R - h / 2), (px, py + R + h / 2),                       # above, below (centred)
                         (px - 2 + w / 2, py - R - h / 2), (px + 2 - w / 2, py - R - h / 2),
                         (px - 2 + w / 2, py + R + h / 2), (px + 2 - w / 2, py + R + h / 2),
                         (px + R * s2 + w / 2, py - R * s2 - h / 2), (px - R * s2 - w / 2, py - R * s2 - h / 2),
                         (px + R * s2 + w / 2, py + R * s2 + h / 2), (px - R * s2 - w / 2, py + R * s2 + h / 2)]
                for lx, ly in cands:
                    x0, y0 = lx - w / 2, ly - h / 2
                    if x0 < M or y0 < M or x0 + w > W - M or y0 + h > H - M:
                        continue
                    r0, r1, c0, c1 = int(y0), int(math.ceil(y0 + h)) + 1, int(x0), int(math.ceil(x0 + w)) + 1
                    if occ_hard[r0:r1, c0:c1].any():
                        continue
                    dx, dy = lx - px, ly - py
                    dn = math.hypot(dx, dy) or 1.0
                    outward = (dx * ox + dy * oy) / dn
                    box = (x0, y0, x0 + w, y0 + h)
                    seg = (px, py, lx, ly) if gap > it.get("leader_after", 5.0) else None
                    n_cross = label_crossings(seg, box, placed_leaders, placed_boxes)
                    cost = (int(occ_soft[r0:r1, c0:c1].sum()) + 25 * gi + 3.0 * (1 - outward) + 0.1 * pr
                            + CROSS_COST * n_cross)
                    if best is None or cost < best[0]:
                        best = (cost, lx, ly, r0, r1, c0, c1, gap, px, py, seg, box, n_cross)
        if best is None:
            raise SystemExit(f"no free place for label {it['text']}")
        _, lx, ly, r0, r1, c0, c1, gap, px, py, seg, box, n_cross = best
        occ_hard[r0:r1, c0:c1] = True
        placed_boxes.append(box)
        if seg is not None:
            placed_leaders.append(seg)
        out.append({**it, "x": px, "y": py, "lx": lx, "ly": ly, "w": w, "h": h,
                    "leader": gap > it.get("leader_after", 5.0), "crossings": n_cross})
    return out


CROSS_COST = 400.0                      # place_labels: cost of one leader crossing (vs 25 per gap step)


def _segments_cross(a: tuple, b: tuple) -> bool:
    """Proper intersection of two segments (x0, y0, x1, y1); touching end points do not count."""
    def orient(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    p1, p2, q1, q2 = (a[0], a[1]), (a[2], a[3]), (b[0], b[1]), (b[2], b[3])
    d1, d2, d3, d4 = orient(q1, q2, p1), orient(q1, q2, p2), orient(p1, p2, q1), orient(p1, p2, q2)
    return d1 * d2 < 0 and d3 * d4 < 0


def _segment_hits_box(seg: tuple, box: tuple, n: int = 24) -> bool:
    """Whether a segment passes through a box (x0, y0, x1, y1), sampled at n inner points."""
    x0, y0, x1, y1 = box
    return any(x0 < seg[0] + (seg[2] - seg[0]) * t < x1 and y0 < seg[1] + (seg[3] - seg[1]) * t < y1
               for t in (k / (n + 1) for k in range(1, n + 1)))


def label_crossings(seg, box: tuple, leaders: list, boxes: list) -> int:
    """Crossings of a label candidate with the labels placed before: its leader (or None) against their leaders and
    boxes, and its box against their leaders."""
    n = 0
    if seg is not None:
        n += sum(_segments_cross(seg, other) for other in leaders)
        n += sum(_segment_hits_box(seg, b) for b in boxes)
    n += sum(_segment_hits_box(other, box) for other in leaders)
    return int(n)


def draw_labels(ax, labels: list[dict], size: float, weight=lambda lb: "normal", z: float = 8.0):
    """Labels (centre lx, ly) with leaders from the marker edge to the label's box edge; items with box=True get a
    white backing box (readable over branches; the text stays live)."""
    for lb in labels:
        if lb["leader"]:
            dx, dy = lb["lx"] - lb["x"], lb["ly"] - lb["y"]
            d = math.hypot(dx, dy)
            f = min((lb["w"] / 2) / abs(dx) if abs(dx) > 1e-9 else math.inf,
                    (lb["h"] / 2) / abs(dy) if abs(dy) > 1e-9 else math.inf)   # fraction of the vector inside the box
            x1, y1 = lb["lx"] - dx * f - dx / d * 0.8, lb["ly"] - dy * f - dy / d * 0.8
            ax.add_line(Line2D([lb["x"] + dx / d * lb["r"], x1], [lb["y"] + dy / d * lb["r"], y1], color=INK2,
                               linewidth=0.35, clip_on=False, zorder=z))
        box = {"boxstyle": "square,pad=0.12", "facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.85}             if lb.get("box") else None
        ax.text(lb["lx"], lb["ly"], lb["text"], ha="center", va="center", fontsize=size, color=INK,
                fontweight=weight(lb), clip_on=False, zorder=z + 1, bbox=box)


# Solved-structure circles. USER 2026-11-29: "the dots for structures (this study etc.) are huge and hide too much data"
# (until then 2.6 mm, halo 1.8 pt, edges 0.4 / 0.4 / 1.4 pt). Now the smallest size in 1.0-1.4 mm at which the three
# styles still read apart at print size (test strip at 600 dpi over hairline branches): at 1.2 mm the 'both' marker
# keeps a 1.0 mm khaki core inside its 0.55-pt (0.19 mm) black ring, about twice the 0.25-pt outline of the other two;
# at 1.0-1.1 mm the core shrinks to 0.8-0.9 mm and the ring reads almost as a black dot. The halo (0.5 pt) only
# separates a circle from the branches behind it. Area incl. halo: 18% of before. Key swatches are drawn larger
# (STRUCT_KEY_MM, edges scaled by the same factor) so that the three styles read clearly in the key.
STRUCT_MM = 1.2                       # solved-structure circles (diameter at final size)
STRUCT_HALO_PT = 0.5                  # white halo (added to the diameter)
STRUCT_EDGE_PT = {"published": 0.25, "this_study": 0.25, "both": 0.55}   # 'both' = this-study colour + black ring
STRUCT_KEY_MM = 1.8                   # key swatches
STRUCT_MARKER_PARAMS = {              # recorded in the manifests of the figure steps
    "diameter_mm": STRUCT_MM, "halo_pt": STRUCT_HALO_PT, "edge_pt": STRUCT_EDGE_PT, "key_diameter_mm": STRUCT_KEY_MM,
    "until_2026_11_29": {"diameter_mm": 2.6, "halo_pt": 1.8, "edge_pt": {"published": 0.4, "this_study": 0.4,
                                                                          "both": 1.4}},
    "reason": "USER 2026-11-29 'the dots for structures (this study etc.) are huge and hide too much data': smallest "
              "size in 1.0-1.4 mm at which the three styles read apart at print size (600-dpi test strip over "
              "hairline branches); 1.2 mm keeps a 1.0 mm khaki core inside the 0.55-pt ring of 'both' (about twice "
              "the 0.25-pt outline of the others); at 1.0-1.1 mm the core is 0.8-0.9 mm and the ring reads almost as "
              "a black dot. Area incl. halo 18% of before."}
STRUCT_KEY_LABEL = {"this_study": "this study", "both": "this study, also published independently",
                    "published": "published (other papers)"}
STRUCT_ORDER = ["this_study", "both", "published"]


def structure_key_entries(structs: dict) -> list[dict]:
    """Key rows for the solved-structure circles present (leaf counts)."""
    from collections import Counter
    n = Counter(s["status"] for s in structs.values())
    col = {s["status"]: s["colour"] for s in structs.values()}
    k = STRUCT_KEY_MM / STRUCT_MM
    return [{"label": STRUCT_KEY_LABEL[st], "colour": col[st].lower(), "n": n[st], "swatch": "dot",
             "ms": STRUCT_KEY_MM * MM, "mec": INK, "mew": STRUCT_EDGE_PT[st] * k} for st in STRUCT_ORDER if n.get(st)]


def draw_structure_circles(ax, pts: list[tuple[float, float, dict]]) -> dict:
    """Circles at leaf tips (x, y in pt; structure record from tree_helpers.reference_structure_leaves): a white halo
    disc, then the status colour with a black edge (thick for 'both'). Returns <use> fills per colour for SVG checks."""
    from collections import Counter
    fills = Counter()
    d = STRUCT_MM * MM
    if not pts:
        return fills
    xs, ys = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
    ax.scatter(xs, ys, s=(d + STRUCT_HALO_PT) ** 2, marker="o", facecolors="#ffffff", edgecolors="none",
               linewidths=0, clip_on=False, zorder=6)
    fills["#FFFFFF"] += len(pts)
    for st in ("published", "both", "this_study"):          # this-study circles on top where circles overlap
        sel = [p for p in pts if p[2]["status"] == st]
        if not sel:
            continue
        ax.scatter([p[0] for p in sel], [p[1] for p in sel], s=d ** 2, marker="o",
                   facecolors=sel[0][2]["colour"].lower(), edgecolors=INK, linewidths=STRUCT_EDGE_PT[st],
                   clip_on=False, zorder=7)
        fills[sel[0][2]["colour"].upper()] += len(sel)
    return fills


def svg_use_colours(path: Path) -> dict:
    """<use> elements (scatter markers) per fill colour; matplotlib omits fill for black, counted as #000000."""
    from collections import Counter
    cnt = Counter()
    for u in ET.parse(path).getroot().iter(f"{SVG_NS}use"):
        m = re.search(r"fill:\s*(#[0-9a-fA-F]{6})", u.get("style") or "")
        cnt[m.group(1).upper() if m else "#000000"] += 1
    return dict(cnt)


def structure_sentence(structs: dict, tree: str) -> str:
    """Legend sentence for the solved-structure circles (categories present only)."""
    from collections import Counter
    n = Counter(r["status"] for r in structs.values())
    both = [r["short"] for r in structs.values() if r["status"] == "both"]
    parts = []
    if n.get("this_study"):
        parts.append(f"yellow, structure from this study ({n['this_study']:,})")
    if n.get("both"):
        parts.append(f"yellow with a black ring, this study and published independently ({n['both']:,}: "
                     + "; ".join(both) + ")")
    if n.get("published"):
        parts.append(f"black, structure published in other papers ({n['published']:,})")
    return (f"Circles mark the {len(structs):,} leaves with a solved structure (columns structure_status and "
            f"structure_label of results/tables/{tree}): " + "; ".join(parts)
            + ". Each is labelled with the protein and its PDB ID or \"this study\".")
