"""Step 14f: main-figure unrooted tree of the archaellin set: branches by kingdom (or niche), black dots for the
structures published in other papers, and overlay dots on the lab's list of long archaellins with a cut domain (430
proteins; until 2026-12-13 every leaf >= 280 aa, 719) by motility context.

USER 2026-12-06: "I want another unrooted tree for the main figure: branches colored by kingdom / black dots for
published structures / overlay dots: length >=280aa colored by criteria (this will require changing the colors also in
the length histogram) / gray: not assessable / other color: no motility feature (known context) / other color2: >= 1
motility criterion". Same day: "I want another identical tree that colors the branches with niche instead of kingdoms"
-> two versions from ONE code path (--branches kingdom / niche / both; default both):
  kingdom  results/figures/Fig_archaellin_unrooted_main.{svg,png} + _legend.txt
  niche    results/figures/Fig_archaellin_unrooted_main_niche.{svg,png} + _legend.txt
Manifest: results/manifests/14f_unrooted_tree_main.json. Step 14b's figures are not touched.

Thin script on step 14b (scripts/14b_unrooted_trees.py, loaded as a module): the same tree layout (lib.tree_layout,
equal-angle, 14b's defaults), the same page composition (14b.compose: rotation to the narrowest width at
figures.supp_width_mm, page <= A4), the same strict branch rule (lib.leaf_annotations.junction_branch_categories via
14b.branch_colours; the per-branch categories are checked against 14b's recorded checksum), the same key / scale-bar /
label helpers (lib.figure_kit). Both versions share one geometry (branch-key slot sized to the larger key); checked.

Overlay (since 2026-12-13 the leaves of the lab's list of long archaellins with a hand-cut extra domain, see below;
until then the leaves with length_ge_280 = yes in the step-09 leaf table results/tables/tree_leaf_annotations.csv): one
small filled dot per list leaf (OVERLAY_MM, thin white halo; never open circles), class by
lib.tree_helpers.motility_class from has_FlaH_locus / has_tandem_archaellin / has_chemotaxis_gene and window_status:
  >= 1 motility criterion                     gold   MOTILITY_CLASS_COLOURS['motility']
  no motility feature (known context)         wine   MOTILITY_CLASS_COLOURS['no_feature']
  not assessable                              light grey MOTILITY_CLASS_COLOURS['not_assessable']
'Known context' follows the switch lib.tree_helpers.ABSENCE_NEEDS_FULL_WINDOW (True, team lead 2026-12-06: only the
full window; a contig end inside the window counts as not assessable). The colours are the single shared constant that
step 12b (length histogram) also uses; this step stops if 12b's manifest records other colours or another switch
value (until 2026-12-13 also if it recorded other per-class counts of >= 280 aa archaellins; the overlay is no longer
that set). Leaves not on the list carry no dot.

Structures: only those published in other papers (structure_status 'published'), black, 1.2 mm with a thin halo
(lib.figure_kit.draw_structure_circles, 14d's 'published (other papers)' class), labelled. Structures of this study are
left out; so is the one 'this study, also published independently' (ArlA2, 9V96 / 9XTB) while ARLA2_AS_THIS_STUDY is
True (team lead 2026-12-06; one switch: False draws it as a published structure labelled with its PDB IDs).

Checks (the step stops otherwise): overlay counts = leaf-table counts (recomputed independently from
criteria_combination) and add up to the list leaves (2026-12-13; until then the >= 280 aa leaves); the three
no-criterion subgroups (full window / contig end / no location) recorded; step 12b's colours equal; step 13's
list counts equal (2026-12-13, below); key
counts = leaf table; branch categories = step 14b's checksum; SVG markers per colour = expected; no 'this study'
text, no this-study yellow, no structural-cluster colour (step 14d's) in the SVG; overlay colours >= 15 normal /
>= 8 CVD from each other, from the branch colours of the version, black and the branch grey (step 14's delta_e, the
dataviz validator maths); both versions identical in page, rotation, scale, leaf and label positions.

2026-12-08, USER: "in the unrooted tree with the >=280 aa dots, the dots should be larger" -> OVERLAY_MM 1.6 (was
1.0); halo unchanged (OVERLAY_HALO_PT 0.3); the black published-structure dots unchanged (lib.figure_kit STRUCT_MM
1.2 mm + 0.5-pt halo; the user rejected large structure circles earlier). The overlay dot of a structure leaf that is
itself >= 280 aa is now wider than the structure dot with its halo and shows as a thin coloured ring around it (3 of
the 9 published structures). New check: in the SVG every overlay marker is painted before (under) every black
structure marker. Recorded per structure (stats.structure_dot_crowding): own overlay dot, overlay dots whose disc
touches the structure disc (with halos), and nearest other overlay dot.

2026-12-13, USER: "I see this: Fig_archaellin_unrooted_main.png and it has the 700 something >=280 and not the shorter
list. this figure is outdated. I need the new figures with their legends and the outdated ones to move out of that
folder" -> the overlay is the set of step 13's small pie (2026-12-08, "the 430 proteins"): the members of the lab's list
of long archaellins with a hand-cut extra domain (config inputs.structure_clusters, read ONLY through
lib.cluster_list.load_cluster_list), placed on the tree by step 09's member table
results/tables/structural_cluster_members_on_trees.csv (column leaf_archaellin; one distinct leaf per member), checked
as step 13 does against the leaf table's structural_clusters (and config inputs.structure_clusters_expected
.members_on_tree). Same three classes, colours, dot size, halo and drawing order; key heading "≥ 280 aa with a cut
domain (lab list)" (step 13's term). Checks replacing the step-12b count check (the step stops otherwise): the overlay
has exactly the member table's leaves (430 on 2026-12-13), every one >= 280 aa (length_aa and length_ge_280); the class
counts add up to them; the '>= 1 motility criterion' count equals step 13's motility-view count (manifest
13_niche_pies.json: cut_domain_list_checks.n_list_with_ge1_criterion and the motility view's n_cut_domain_list of both
charts; 322 on 2026-12-08) and the other two classes add up to step 13's n_list_without_criterion. The outdated figures
(dots on the 719 leaves >= 280 aa) and a copy of their manifest were moved to results/archive/outdated_2026-12-13/
before the re-run (logs/archive_2026-12-13_moved_paths.tsv).
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import logging
import re
import sys
from collections import Counter
from pathlib import Path

import matplotlib
import numpy as np
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (CONFIG_PATH, MANIFESTS, RESULTS, ROOT, get_logger, load_config, read_csv_table,  # noqa: E402
                        write_step_manifest)
from lib.figure_kit import (DPI, MM, STRUCT_HALO_PT, STRUCT_MM, Font, draw_key, draw_labels,  # noqa: E402
                            draw_scalebar, draw_structure_circles, key_layout, key_texts, new_page, occupancy,
                            place_labels, save_outputs, scalebar_layout, setup_matplotlib, structure_key_entries,
                            svg_texts, svg_use_colours, verify_outputs)
import lib.leaf_annotations as la  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-13: overlay = the lab's list, as step 13)
from lib.tree_helpers import (ABSENCE_NEEDS_FULL_WINDOW, CRITERIA, MOTILITY_CLASS_COLOUR_NAMES,  # noqa: E402
                              MOTILITY_CLASS_COLOURS, MOTILITY_CLASSES, NONE_COMBINATION, REF_STATUS_COLOURS,
                              WINDOW_FULL, WINDOW_NONE, WINDOW_TRUNCATED, motility_class, motility_class_labels,
                              motility_class_windows, rel, tree_base)

STEP = "14f_unrooted_tree_main"
log = get_logger(STEP)

ARLA2_AS_THIS_STUDY = True        # team lead 2026-12-06: the 'both' structure (ArlA2, 9V96/9XTB) counts as this paper's
OVERLAY_MM = 1.6                  # overlay dot diameter (structure circles 1.2 mm stay on top); USER 2026-12-08 "the
                                  # dots should be larger" (was 1.0 mm on 2026-12-06)
OVERLAY_HALO_PT = 0.3             # thin white halo (marker edge)
OVERLAY_Z = {"not_assessable": 3.0, "motility": 3.1, "no_feature": 3.2}   # rarest class on top
MIN_DE_NORMAL, MIN_DE_CVD = 15.0, 8.0
OUT_NAME = {"kingdom": "Fig_archaellin_unrooted_main", "niche": "Fig_archaellin_unrooted_main_niche"}
OVERLAY_SET = "≥ {cut} aa with a cut domain (lab list)"   # step 13's small-pie term (SMALL_NAME + SMALL_SOURCE)
MEMBER_TABLE = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"   # step 09: list member -> tree leaf
M12B = MANIFESTS / "12b_length_histogram_supp_figure.json"
M13 = MANIFESTS / "13_niche_pies.json"
M14B = MANIFESTS / "14b_unrooted_trees_archaellin.json"
M14D = MANIFESTS / "14d_annotated_tree_circular.json"


def load_14b():
    """Step 14b as a module (its logger silenced so no 14b log file is created)."""
    name = "14b_unrooted_trees"
    logging.getLogger(name).addHandler(logging.NullHandler())
    spec = importlib.util.spec_from_file_location("step14b", Path(__file__).parent / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.log = log
    return mod


def check(ok: bool, msg: str):
    if not ok:
        raise SystemExit(f"CHECK FAILED: {msg}")


# --------------------------------------------------------------------------- #
# Data
# --------------------------------------------------------------------------- #
def list_leaves(df, cfg: dict, cut: int, tree: str) -> tuple[set, dict]:
    """2026-12-13: the tree leaves of the lab's list of long archaellins with a hand-cut extra domain (config
    inputs.structure_clusters via lib.cluster_list.load_cluster_list), mapped through step 09's member table and checked
    as step 13 does (scripts/13_niche_pies.py cut_domain_selection): one distinct leaf per member, = the leaf table's
    leaves with structural_clusters, every one >= cut aa."""
    clist = load_cluster_list(cfg=cfg)
    mt = read_csv_table(MEMBER_TABLE)
    check(sorted(mt["member"].str.lower()) == sorted(m.lower() for m in clist.members),
          f"{MEMBER_TABLE.name}: members differ from the cluster list {clist.facts['file']}: re-run step 09")
    col = f"leaf_{tree}"
    check(not (mt[col] == "").any(), f"{int((mt[col] == '').sum())} list members are not leaves of the {tree} tree")
    check(not mt[col].duplicated().any(), f"{MEMBER_TABLE.name}: several list members on one leaf")
    leaves = set(mt[col])
    check(len(leaves) == len(clist.members), f"{len(leaves)} member leaves for {len(clist.members)} list members")
    check(leaves <= set(df["leaf_id"]), "member leaves missing from the leaf table / tree")
    check(set(df.loc[df["structural_clusters"] != "", "leaf_id"]) == leaves,
          "leaf table structural_clusters differ from the member table: re-run step 09")
    exp = ((cfg.get("inputs", {}) or {}).get("structure_clusters_expected") or {}).get("members_on_tree")
    check(exp is None or len(leaves) == int(exp), f"{len(leaves)} list members on the tree, config says {exp}")
    sub = df[df["leaf_id"].isin(leaves)]
    short = sub[(sub["length_aa"].astype(int) < cut) | (sub["length_ge_280"] != "yes")]
    check(short.empty, f"list leaves shorter than {cut} aa: {sorted(short['leaf_id'])}")
    lens = sub["length_aa"].astype(int)
    n_ge = int((df["length_ge_280"] == "yes").sum())
    return leaves, {"cluster_list": clist.facts["file"], "cluster_list_sha256": clist.facts["sha256"],
                    "cluster_list_loader": "lib.cluster_list.load_cluster_list", "member_table": rel(MEMBER_TABLE),
                    "n_list_members": len(clist.members), "n_list_members_on_tree": len(leaves),
                    "config_members_on_tree": exp, "list_equals_member_table": True,
                    "member_leaves_equal_leaf_table_structural_clusters": True,
                    "list_length_aa_range": [int(lens.min()), int(lens.max())],
                    f"n_leaves_ge_{cut}_aa_context": n_ge}


def overlay_classes(df, leaves: set) -> dict:
    """Class of every list leaf (shared rule) and the independent recount from step 11's criteria_combination."""
    long_ = df[df["leaf_id"].isin(leaves)]
    check(set(long_["leaf_id"]) == leaves, "list leaves missing from the leaf table")
    cls = {r["leaf_id"]: motility_class(any(r[c] == "True" for _, c in CRITERIA), r["window_status"])
           for _, r in long_.iterrows()}
    counts = Counter(cls.values())
    # independent path: step 11's combination label (no criterion = one of the NONE_COMBINATION labels)
    none_labels = {v: w for w, v in NONE_COMBINATION.items()}
    sub = Counter(none_labels[c] for c in long_["criteria_combination"] if c in none_labels)
    wins = motility_class_windows()
    recount = {"motility": int(sum(c not in none_labels for c in long_["criteria_combination"])),
               **{k: sum(sub.get(w, 0) for w in wins[k]) for k in ("no_feature", "not_assessable")}}
    check({k: counts.get(k, 0) for k in MOTILITY_CLASSES} == recount,
          f"overlay classes {dict(counts)} != criteria_combination recount {recount}")
    check(sum(counts.values()) == len(long_) == len(leaves), "overlay classes do not add up to the list leaves")
    subgroups = {"full window examined": sub.get(WINDOW_FULL, 0), "contig ends inside window":
                 sub.get(WINDOW_TRUNCATED, 0), "no genomic location": sub.get(WINDOW_NONE, 0)}
    return {"cls": cls, "counts": {k: counts.get(k, 0) for k in MOTILITY_CLASSES}, "n_long": len(long_),
            "no_criterion_subgroups": subgroups}


def check_12b() -> dict:
    """Step 12b's manifest: same colours, same switch (2026-12-13: its >= cut counts per class are no longer compared;
    the overlay is the lab's list, not every leaf >= cut aa)."""
    m = json.loads(M12B.read_text(encoding="utf-8"))
    cols = {s["key"]: s["colour"].upper() for s in m["params"]["series_bottom_first"]}
    check(cols == {k: v.upper() for k, v in MOTILITY_CLASS_COLOURS.items()},
          f"step 12b drew other colours {cols}: re-run step 12b")
    check(m["params"].get("absence_needs_full_window") == ABSENCE_NEEDS_FULL_WINDOW,
          "step 12b ran with another ABSENCE_NEEDS_FULL_WINDOW: re-run step 12b")
    return {"manifest": rel(M12B), "run_utc": m["run_utc"], "colours": cols, "counts_compared": False}


def check_13(ov: dict, lst: dict) -> dict:
    """2026-12-13: step 13's manifest (pies, 'the 430 proteins'): same list, same list size, its motility-view count
    (list members with >= 1 criterion) = the overlay's '>= 1 motility criterion' class, the rest = the other two."""
    m = json.loads(M13.read_text(encoding="utf-8"))
    c13 = m["stats"]["cut_domain_list_checks"]
    check(c13["cluster_list_sha256"] == lst["cluster_list_sha256"], "step 13 read another cluster list: re-run 13")
    check(c13["n_list_members_on_tree"] == ov["n_long"] == lst["n_list_members_on_tree"],
          f"list leaves: overlay {ov['n_long']}, step 13 {c13['n_list_members_on_tree']}")
    views = {layer: m["stats"][layer]["motility"]["n_cut_domain_list"] for layer in ("niche", "kingdom")}
    n_mot = c13["n_list_with_ge1_criterion"]
    check(all(v == n_mot for v in views.values()), f"step 13: motility-view counts {views} != {n_mot}")
    check(ov["counts"]["motility"] == n_mot,
          f"overlay '>= 1 motility criterion' {ov['counts']['motility']} != step 13's motility view {n_mot}")
    n_none = ov["counts"]["no_feature"] + ov["counts"]["not_assessable"]
    check(n_none == c13["n_list_without_criterion"],
          f"overlay without criterion {n_none} != step 13's {c13['n_list_without_criterion']}")
    return {"manifest": rel(M13), "run_utc": m["run_utc"], "n_list_members_on_tree": c13["n_list_members_on_tree"],
            "n_list_with_ge1_criterion": n_mot, "motility_view_n_cut_domain_list": views,
            "n_list_without_criterion": c13["n_list_without_criterion"], "equal": True}


def select_structures(df) -> tuple[dict, dict]:
    """Published-in-other-papers structures only; 'both' (ArlA2) per ARLA2_AS_THIS_STUDY."""
    allst = la.structure_leaves(df)
    pdb = dict(zip(df["leaf_id"], df["structure_pdb_ids"]))
    keep, left_out = {}, {}
    for lf, r in allst.items():
        if r["status"] == "published":
            keep[lf] = r
        elif r["status"] == "both" and not ARLA2_AS_THIS_STUDY:
            found = re.findall(r"\b\d[A-Z0-9]{3}\b", f"{pdb.get(lf, '')} {r['tag']}")
            ids = ", ".join(dict.fromkeys(i for i in found if re.search(r"[A-Z]", i)))   # PDB IDs, not years
            check(bool(ids), f"{lf}: no PDB ID for the 'both' structure")
            keep[lf] = {**r, "status": "published", "colour": REF_STATUS_COLOURS["published"].upper(), "tag": ids,
                        "short": f"{r['protein']} ({ids})"}
        else:
            left_out[lf] = r["caption"]
    check(all(r["colour"] == "#000000" for r in keep.values()), "a kept structure is not black")
    return keep, left_out


def colour_checks(delta_e, branch_colours: dict, neutral: str) -> dict:
    """Overlay colours against each other, the version's branch colours, black and the branch grey."""
    ov = {f"overlay {k}": v.upper() for k, v in MOTILITY_CLASS_COLOURS.items()}
    others = {**{f"branch {k}": v.upper() for k, v in branch_colours.items()}, "published structure": "#000000",
              "branch grey": neutral.upper()}
    rows = []
    for (a, ca), (b, cb) in [*itertools.combinations(ov.items(), 2),
                             *[(x, y) for x in ov.items() for y in others.items()]]:
        n = round(delta_e(ca, cb), 1)
        c = round(min(delta_e(ca, cb, "protan"), delta_e(ca, cb, "deutan")), 1)
        rows.append({"a": a, "b": b, "dE_normal": n, "dE_cvd": c})
    bad = [r for r in rows if r["dE_normal"] < MIN_DE_NORMAL or r["dE_cvd"] < MIN_DE_CVD]
    check(not bad, f"overlay colours too close: {bad}")
    return {"pairs": rows, "worst_normal": min(rows, key=lambda r: r["dE_normal"]),
            "worst_cvd": min(rows, key=lambda r: r["dE_cvd"])}


def structure_crowding(structs: dict, X, Y, idx: dict, ov: dict) -> dict:
    """Per published structure (2026-12-08, larger overlay dots): its own overlay dot (if the leaf is on the list), the
    coloured rim of that dot left visible outside the structure dot's white halo, the other overlay dots whose disc
    (with halo) touches the structure disc (with halo), those centred under it, and the nearest other overlay dot."""
    r_ov = (OVERLAY_MM * MM + OVERLAY_HALO_PT) / 2
    r_st = (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    rim = (OVERLAY_MM * MM - OVERLAY_HALO_PT) / 2 - r_st          # fill radius of the overlay dot - halo radius
    ov_leaves = list(ov["cls"])
    oxy = np.array([(X[idx[lf]], Y[idx[lf]]) for lf in ov_leaves])
    out = {}
    for lf, rec in sorted(structs.items()):
        d = np.hypot(oxy[:, 0] - X[idx[lf]], oxy[:, 1] - Y[idx[lf]])
        other = np.array([o != lf for o in ov_leaves])
        own = ov["cls"].get(lf)
        out[rec["short"]] = {"leaf": lf, "own_overlay_class": own,
                             "own_dot_rim_outside_halo_mm": round(max(0.0, rim) / MM, 3) if own else None,
                             "other_overlay_dots_touching": int(((d < r_ov + r_st) & other).sum()),
                             "other_overlay_dots_centred_under": int(((d < r_st) & other).sum()),
                             "nearest_other_overlay_dot_mm": round(float(d[other].min()) / MM, 2)}
    return out


def svg_paint_order(path: Path) -> dict:
    """Every overlay marker (<use> with an overlay colour) that touches a black structure marker (<use> without fill,
    i.e. black) must come before it in the SVG, i.e. be painted under it."""
    import xml.etree.ElementTree as ET
    ns = "{http://www.w3.org/2000/svg}"
    ovc = {c.upper() for c in MOTILITY_CLASS_COLOURS.values()}
    uses = []
    for k, u in enumerate(ET.parse(path).getroot().iter(f"{ns}use")):
        m = re.search(r"fill:\s*(#[0-9a-fA-F]{6})", u.get("style") or "")
        uses.append((k, float(u.get("x")), float(u.get("y")), m.group(1).upper() if m else "#000000"))
    r = (OVERLAY_MM * MM + OVERLAY_HALO_PT) / 2 + (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    black = [u for u in uses if u[3] == "#000000"]
    pairs = [(o[0], b[0]) for b in black for o in uses if o[3] in ovc and np.hypot(o[1] - b[1], o[2] - b[2]) < r]
    above = [p for p in pairs if p[0] > p[1]]
    check(not above, f"{path.name}: {len(above)} overlay markers painted over a black structure marker")
    return {"black_markers": len(black), "overlay_markers_touching_black": len(pairs), "painted_under": len(pairs)}


# --------------------------------------------------------------------------- #
# Legend
# --------------------------------------------------------------------------- #
def overlay_paragraph(ov: dict, lst: dict, cut: int, kb: int, width_mm: float) -> str:
    c, n, sg, lab = MOTILITY_CLASS_COLOUR_NAMES, ov["counts"], ov["no_criterion_subgroups"], motility_class_labels()
    if ABSENCE_NEEDS_FULL_WINDOW:
        nf = f"none of the three was found and the whole ±{kb}-kb window lies inside the contig"
        na = (f"none was found, but a contig end lies inside the window, so an absent gene may lie beyond it "
              f"({sg['contig ends inside window']:,}), or the gene has no genomic location "
              f"({sg['no genomic location']:,})")
    else:
        nf = (f"none of the three was found in the examined window, whole ({sg['full window examined']:,}) or cut by "
              f"a contig end ({sg['contig ends inside window']:,})")
        na = "the gene has no genomic location"
    # the class total after the text; '(n in all)' only where the text already gives the subgroup counts
    nf_n = f" ({n['no_feature']:,})" if ABSENCE_NEEDS_FULL_WINDOW else f" ({n['no_feature']:,} in all)"
    na_n = f" ({n['not_assessable']:,} in all)" if ABSENCE_NEEDS_FULL_WINDOW else f" ({n['not_assessable']:,})"
    lo, hi = lst["list_length_aa_range"]
    n_ge = lst[f"n_leaves_ge_{cut}_aa_context"]
    return (f"Dots (filled, {OVERLAY_MM:g} mm across at the {width_mm:g}-mm page width, thin white halo): the "
            f"{ov['n_long']:,} long archaellins with a cut domain (key \"{OVERLAY_SET.format(cut=cut)}\"): the "
            f"archaellins of at least {cut} aa with an additional (inserted) domain that the lab cut out by hand (lab "
            f"list {Path(lst['cluster_list']).name}; all are leaves of this tree, {lo}–{hi} aa; the set of the small "
            f"pies of the pie charts, Figure X), by motility-associated genomic context: {c['motility']}, "
            f"{lab['motility']} (a FlaH gene within ±{kb} kb, a tandem archaellin, or a chemotaxis gene within "
            f"±{kb} kb; {n['motility']:,}); {c['no_feature']}, no motility feature: {nf}{nf_n}; "
            f"{c['not_assessable']}, not assessable: {na}{na_n}. Leaves not on the list carry no dot (the list "
            f"covers {ov['n_long']:,} of the {n_ge:,} leaves of at least {cut} aa). The same three groups and colours "
            "are used in the length histogram (Supplementary Figure SX). Not every listed archaellin has a motility "
            f"criterion: {n['motility']:,} have at least one, the other {n['no_feature'] + n['not_assessable']:,} "
            "have none (as in the pie charts).")


def structure_paragraph(structs: dict, left_out: dict, table_name: str, n_on_long: int) -> str:
    out = (f"Black dots ({STRUCT_MM:g} mm, drawn on top of the coloured dots) mark the {len(structs):,} leaves with a "
           f"structure published in other papers (column structure_status of results/tables/{table_name}), each "
           "labelled with the protein and its PDB ID: " + "; ".join(sorted(r["short"] for r in structs.values())) + ".")
    if n_on_long:
        out += (f" Where such a leaf is itself on the list ({n_on_long:,}), its coloured dot shows only as a thin "
                "rim around the black dot.")
    if left_out:
        out += (f" Structures of this study are not marked ({len(left_out):,}: "
                + "; ".join(sorted(left_out.values())) + ").")
    return out


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--branches", choices=["kingdom", "niche", "both"], default="both")
    ap.add_argument("--test-dir", default=None, help="write the figures there; no manifest")
    args = ap.parse_args()
    versions = ["kingdom", "niche"] if args.branches == "both" else [args.branches]
    B = load_14b()
    cfg = load_config()
    cut = int(cfg["hits"]["long_length_flag_aa"])
    kb = int(cfg["genomic_context"]["window_bp"]) // 1000
    tree = B.TREES[0]
    check(len(B.TREES) == 1, "one tree expected (config funnel.trees)")
    delta_e = B._delta_e()                  # before setup_matplotlib (step 14 imports pyCirclize)
    font = Font(log)
    rc = setup_matplotlib(font, STEP)
    out_dir = Path(args.test_dir) / "figures" if args.test_dir else RESULTS / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    m07 = json.loads((MANIFESTS / "07_funnel_filter.json").read_text(encoding="utf-8"))
    m08 = json.loads((MANIFESTS / f"08_msa_tree_{tree}.json").read_text(encoding="utf-8"))
    m14b = json.loads(M14B.read_text(encoding="utf-8"))
    m14d = json.loads(M14D.read_text(encoding="utf-8"))
    cluster_cols = {h.upper() for h in m14d["stats"]["structural_clusters"]["colour_assignment"]["colours"].values()}

    # ---- tree, layout (14b's defaults), leaf table
    nwk = RESULTS / "tree" / tree / f"{tree_base(tree)}.nwk"
    table = la.leaf_table_path(tree, cfg)
    bio_tree = Phylo.read(nwk, "newick")
    lay = B.unrooted_layout(bio_tree, passes=B.LAYOUT["passes"], min_leaves=B.LAYOUT["min_leaves"], log=log)
    B.LAYOUT["used_min_leaves"] = lay["min_leaves"] if B.LAYOUT["passes"] else 0
    T, P = lay["T"], lay["P"]
    par = T["parent"]
    leaves = [T["name"][i] for i in T["leaf_idx"]]
    idx = {nm: i for i, nm in enumerate(T["name"]) if nm is not None}
    df = la.read_leaf_table(tree, cfg, leaves)
    views = la.leaf_views(df, cfg)

    # ---- overlay and structures
    lst_leaves, lst = list_leaves(df, cfg, cut, tree)              # 2026-12-13: the lab's list (step 13's set)
    ov = overlay_classes(df, lst_leaves)
    log.info("overlay (lab list, %d leaves): %s; no-criterion subgroups %s; ABSENCE_NEEDS_FULL_WINDOW=%s",
             ov["n_long"], ov["counts"], ov["no_criterion_subgroups"], ABSENCE_NEEDS_FULL_WINDOW)
    h12 = check_12b()
    h13 = check_13(ov, lst)
    log.info("step 13 cross-check: %s", h13)
    structs, left_out = select_structures(df)
    log.info("structures: %d published kept; left out %s", len(structs), left_out)
    labels_ov = motility_class_labels()
    ov_entries = [{"label": labels_ov[k], "colour": MOTILITY_CLASS_COLOURS[k], "n": ov["counts"][k], "swatch": "dot",
                   "ms": OVERLAY_MM * MM * 1.5, "mec": "#ffffff", "mew": OVERLAY_HALO_PT} for k in MOTILITY_CLASSES]
    okl = key_layout(font, OVERLAY_SET.format(cut=cut), ov_entries, ov["n_long"])   # 2026-12-13 (was "Leaves ≥ 280 aa")
    skl = key_layout(font, "Solved structure", structure_key_entries(structs), None) if structs else None

    # ---- branch versions (14b's spec and rule)
    prep = {}
    for v in versions:
        spec = B.variant_spec(v, views, df["leaf_id"].tolist())
        bc = B.branch_colours(T, bio_tree, spec)
        counts = Counter(spec["leaf_cat"][lf] for lf in leaves)
        check(dict(counts) == spec["counts"], f"{v}: key counts differ from the leaf table")
        sha = B.branch_sha(T, bc["node_cat"])
        sha14b = m14b["stats"]["variants"].get(v, {}).get("branch_categories_sha256")
        check(sha == sha14b, f"{v}: branch categories differ from step 14b's ({sha14b}): re-run step 14b")
        entries = [{"label": k, "colour": spec["colours"][k], "n": counts[k], "swatch": "line", "lw": 2.0}
                   for k in spec["order"] if k in spec["colours"] and counts.get(k)]
        entries += [{"label": f"{k} (not coloured)", "colour": B.NEUTRAL, "n": counts[k], "swatch": "line", "lw": 1.0}
                    for k in spec["order"] if k not in spec["colours"] and counts.get(k)]
        entries.append({"label": spec["mixed_label"], "colour": B.NEUTRAL, "n": None, "swatch": "line", "lw": 1.0})
        check(sum(e["n"] for e in entries if e["n"] is not None) == len(leaves), f"{v}: key counts != leaves")
        prep[v] = {"spec": spec, "bc": bc, "counts": counts, "sha": sha,
                   "kl": key_layout(font, f"Branches: {spec['title'].lower()}", entries, len(leaves)),
                   "colours": colour_checks(delta_e, spec["colours"], B.NEUTRAL)}

    # ---- one geometry for every version (branch-key slot = the larger key)
    slot_w = max(p["kl"]["w"] for p in prep.values())
    slot_h = max(p["kl"]["h"] for p in prep.values())
    width_mm = float(cfg["figures"]["supp_width_mm"])
    pad = STRUCT_MM * MM + STRUCT_HALO_PT + 1.0                       # as 14b

    def blocks_fn(s, W):
        sl = scalebar_layout(font, s, W)
        b = [{"name": "key", "w": slot_w, "h": slot_h, "prefs": ["bottom-right", "top-left", "top-right",
                                                                 "bottom-left"]},
             {"name": "overlay", "w": okl["w"], "h": okl["h"], "prefs": ["top-right", "top-left", "bottom-right",
                                                                       "bottom-left"]}]
        if skl:
            b.append({"name": "structures", "w": skl["w"], "h": skl["h"], "prefs": ["top-left", "top-right",
                                                                                   "bottom-right", "bottom-left"]})
        b.append({"name": "scalebar", "w": sl["w"], "h": sl["h"], "sl": sl,
                  "prefs": ["bottom-left", "bottom-right", "top-left", "top-right"]})
        return b
    g = B.compose(P, T, width_mm, pad, blocks_fn)
    X, Y, s = g["X"], g["Y"], g["s"]
    sl = g["blocks"]["scalebar"]["sl"]
    leaf_sha = B.coords_sha(X[T["leaf_idx"]], Y[T["leaf_idx"]])
    g14b = m14b["stats"]["geometry"]
    same_as_14b = {"rotation_deg": g["rot"]["deg"] == g14b["rotation_deg"],
                   "mm_per_subst": abs(s / MM - g14b["mm_per_subst"]) < 1e-9,
                   "leaf_xy_sha256": leaf_sha == g14b["leaf_xy_sha256"]}
    log.info("geometry: page %.1f x %.1f mm, rotation %.1f, %.3f mm/subst, placement %s; same as 14b: %s",
             g["W"] / MM, g["H"] / MM, g["rot"]["deg"], s / MM, {k: v[0] for k, v in g["placed"].items()},
             same_as_14b)

    # ---- labels of the published structures: avoid circles, overlay dots and the blocks
    r_ov = (OVERLAY_MM * MM + OVERLAY_HALO_PT) / 2
    r_struct = (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    ov_idx = {k: np.array(sorted(idx[lf] for lf, c in ov["cls"].items() if c == k), int) for k in MOTILITY_CLASSES}
    spts = [(X[idx[lf]], Y[idx[lf]], rec) for lf, rec in sorted(structs.items())]
    boxes = [(X[i], Y[i], r_ov + 0.3) for ii in ov_idx.values() for i in ii] + \
            [(x, y, r_struct + 0.5) for x, y, _ in spts]
    occ_hard = occupancy(np.zeros((0, 4)), np.array(boxes), g["W"], g["H"])
    for name, pos in g["placed"].items():
        b = g["blocks"][name]
        occ_hard[max(0, int(pos[2]) - 2):int(pos[2] + b["h"]) + 3, max(0, int(pos[1]) - 2):int(pos[1] + b["w"]) + 3] = True
    occ_soft = occupancy(np.column_stack([X[par[1:]], Y[par[1:]], X[1:], Y[1:]]), np.zeros((0, 3)), g["W"], g["H"])
    s_items = [{"text": rec["short"], "pts": [(x, y)], "r": r_struct, "kind": "structure", "box": True,
                "leader_after": 2.0} for x, y, rec in spts]
    s_labels = place_labels(s_items, occ_hard, occ_soft, font, g["W"], g["H"], g["M"], (float(np.mean(X)),
                                                                                       float(np.mean(Y))), B.LABEL_PT)
    crowd = structure_crowding(structs, X, Y, idx, ov)            # 2026-12-08: larger overlay dots
    n_rim = sum(1 for c in crowd.values() if c["own_dot_rim_outside_halo_mm"])
    log.info("structure dots vs overlay dots (%.1f mm): %s", OVERLAY_MM, crowd)

    # ---- draw every version
    stats_v, outputs, drawn = {}, [], {}
    for v in versions:
        p = prep[v]
        spec, bc, counts = p["spec"], p["bc"], p["counts"]
        out = {ext: out_dir / f"{OUT_NAME[v]}.{ext}" for ext in ("svg", "png")}
        out_legend = out_dir / f"{OUT_NAME[v]}_legend.txt"
        fig, ax = new_page(g["W"], g["H"])
        cats = np.array([c if c is not None else "" for c in bc["node_cat"]], dtype=object)
        nodes = np.arange(1, T["n"])
        drawn_nodes = [nodes[cats[1:] == ""]]
        B.branch_patch(ax, X, Y, par, drawn_nodes[0], B.NEUTRAL, B.NEUTRAL_PT, 1)
        for k in spec["order"]:
            sel = nodes[cats[1:] == k]
            if len(sel):
                B.branch_patch(ax, X, Y, par, sel, spec["colours"][k], B.COLOURED_PT, 2)
                drawn_nodes.append(sel)
        alln = np.concatenate(drawn_nodes)
        check(len(alln) == T["n"] - 1 and set(alln.tolist()) == set(range(1, T["n"])), f"{v}: branches not once")
        svg_expect = Counter()
        for k in MOTILITY_CLASSES:
            ii = ov_idx[k]
            if len(ii):
                ax.scatter(X[ii], Y[ii], s=(OVERLAY_MM * MM) ** 2, marker="o", facecolors=MOTILITY_CLASS_COLOURS[k],
                           edgecolors="#ffffff", linewidths=OVERLAY_HALO_PT, clip_on=False, zorder=OVERLAY_Z[k])
                svg_expect[MOTILITY_CLASS_COLOURS[k].upper()] += len(ii)
        check(sum(len(ii) for ii in ov_idx.values()) == ov["n_long"] == len(lst_leaves), "overlay dots != list leaves")
        check({T["name"][i] for ii in ov_idx.values() for i in ii} == lst_leaves, "overlay leaves != member-table leaves")
        svg_expect.update(draw_structure_circles(ax, spts))
        draw_labels(ax, s_labels, B.LABEL_PT)
        for name, pos in g["placed"].items():
            if name == "scalebar":
                bar_x = draw_scalebar(ax, pos[1], pos[2], sl)
            elif name == "key":
                draw_key(ax, p["kl"], pos[1], pos[2])
            elif name == "overlay":
                draw_key(ax, okl, pos[1], pos[2])
            else:
                draw_key(ax, skl, pos[1], pos[2])
        for kl in (p["kl"], okl, skl):
            for e in ([e for c in kl["spec"] for e in c["entries"]] if kl else []):
                if e["swatch"] == "dot":
                    svg_expect[e["colour"].upper()] += 1
        check(abs((bar_x[1] - bar_x[0]) / s - sl["value"]) < 1e-9, "scale bar length")
        bl_diff = float(np.max(np.abs(np.hypot(X[1:] - X[par[1:]], Y[1:] - Y[par[1:]]) / s - T["bl"][1:])))
        check(bl_diff < B.BL_TOL, f"drawn branch lengths differ from the Newick by {bl_diff:g}")
        px = save_outputs(fig, out, g["W"], g["H"], out["svg"].stem, STEP)
        expected_text = key_texts(p["kl"]) + key_texts(okl) + (key_texts(skl) if skl else []) + [sl["label"]] + \
            [lb["text"] for lb in s_labels]
        ver = verify_outputs(out, g["W"], g["H"], px, expected_text)
        got = svg_use_colours(out["svg"])
        check(got == dict(svg_expect), f"{v}: SVG markers per colour {got} != expected {dict(svg_expect)}")
        paint = svg_paint_order(out["svg"])                     # overlay dots under the black structure dots
        svg_txt = out["svg"].read_text(encoding="utf-8").upper()
        texts = svg_texts(out["svg"])
        check(not any("this study" in t.lower() for t in texts), f"{v}: 'this study' text in the SVG")
        check(REF_STATUS_COLOURS["this_study"].upper() not in svg_txt, f"{v}: this-study yellow in the SVG")
        bad = sorted(c for c in cluster_cols if c in svg_txt)
        check(not bad, f"{v}: structural-cluster colours in the SVG: {bad}")
        legend = B.category_legend(v, tree, len(leaves), spec, bc, counts, cfg, m07, m08, sl["label"], nwk, table.name)
        paras = legend.rstrip("\n").split("\n\n")
        paras[0] = paras[0].rstrip(".") + (f", with the long archaellins with a cut domain (lab list, n = "
                                           f"{ov['n_long']:,}) marked by motility context and the structures "
                                           "published in other papers.")
        paras.insert(3, overlay_paragraph(ov, lst, cut, kb, round(g["W"] / MM, 1)))
        paras.insert(4, structure_paragraph(structs, left_out, table.name, n_rim))
        out_legend.write_text("\n\n".join(paras) + "\n", encoding="utf-8")
        outputs += [*out.values(), out_legend]
        drawn[v] = {"page": (g["W"], g["H"]), "leaf_xy": leaf_sha, "labels": B.coords_sha(
            np.array([lb["lx"] for lb in s_labels]), np.array([lb["ly"] for lb in s_labels])),
            "svg_page_pt": (round(ver["svg_width_pt"], 3), round(ver["svg_height_pt"], 3)),
            "png_px": (ver["png_width_px"], ver["png_height_px"])}
        stats_v[v] = {"outputs": [rel(o) for o in out.values()] + [rel(out_legend)],
                      "branches": spec["title"], "coloured": bc["stats"],
                      "leaves_per_category": {k: counts[k] for k in spec["order"] if counts.get(k)},
                      "branch_categories_sha256": p["sha"], "branch_categories_equal_14b": True,
                      "overlay_colour_checks": p["colours"], "svg_markers_per_colour": got,
                      "svg_paint_order_overlay_under_structures": paint,
                      "branch_length_max_abs_diff": bl_diff, "verification": ver}
        log.info("%s: %s; worst overlay pair normal %s, CVD %s", v, out["svg"].name,
                 p["colours"]["worst_normal"], p["colours"]["worst_cvd"])
    ref = next(iter(drawn.values()))
    same = {k: all(d[k] == ref[k] for d in drawn.values()) for k in ref}
    check(all(same.values()), f"versions differ in shared geometry: {same}")
    if args.test_dir:
        return
    stats = {"tree": tree, "n_leaves": len(leaves), "cut_aa": cut,
             "overlay_set": OVERLAY_SET.format(cut=cut) + " (since 2026-12-13; until then every leaf >= cut aa)",
             "overlay_counts": ov["counts"], "overlay_total": ov["n_long"],
             "overlay_leaves_equal_member_table": True, "cut_domain_list": lst,
             "no_criterion_subgroups": ov["no_criterion_subgroups"],
             "absence_needs_full_window": ABSENCE_NEEDS_FULL_WINDOW, "step12b_cross_check": h12,
             "step13_cross_check": h13,
             "structures_drawn": {lf: r["short"] for lf, r in sorted(structs.items())},
             "structures_left_out": left_out, "arla2_as_this_study": ARLA2_AS_THIS_STUDY,
             "geometry": {"page_mm": [round(g["W"] / MM, 3), round(g["H"] / MM, 3)], "rotation_deg": g["rot"]["deg"],
                          "mm_per_subst": s / MM, "placement": {k: v[0] for k, v in g["placed"].items()},
                          "scalebar": sl["label"], "leaf_xy_sha256": leaf_sha, "same_as_14b": same_as_14b},
             "identity_checks": {"versions": list(drawn), **same},
             "structure_labels": {"n": len(s_labels), "with_leader": sum(lb["leader"] for lb in s_labels),
                                  "crossings": sum(lb["crossings"] for lb in s_labels)},
             "structure_dot_crowding": {"overlay_mm": OVERLAY_MM, "structure_mm": STRUCT_MM,
                                        "n_structures_on_list_leaves": sum(1 for c in crowd.values()
                                                                           if c["own_overlay_class"]),
                                        "n_with_visible_rim": n_rim, "per_structure": crowd},
             "versions": stats_v}
    params = {"branches": versions, "width_mm": width_mm, "dpi": DPI, "overlay_mm": OVERLAY_MM,
              "overlay_mm_history": {"2026-12-06": 1.0, "2026-12-08": OVERLAY_MM},
              "overlay_key_swatch_mm": OVERLAY_MM * 1.5, "structure_mm": STRUCT_MM,
              "structure_halo_pt": STRUCT_HALO_PT, "overlay_halo_pt": OVERLAY_HALO_PT, "overlay_colours": MOTILITY_CLASS_COLOURS,
              "overlay_colour_source": "lib.tree_helpers.MOTILITY_CLASS_COLOURS (shared with step 12b)",
              "overlay_labels": labels_ov, "overlay_key_title": OVERLAY_SET.format(cut=cut), "min_dE": [MIN_DE_NORMAL, MIN_DE_CVD],
              "layout": {"daylight_passes": B.LAYOUT["passes"], "daylight_min_leaves": B.LAYOUT["min_leaves"]},
              "branch_pt": {"neutral": B.NEUTRAL_PT, "coloured": B.COLOURED_PT}, "neutral": B.NEUTRAL,
              "font_family_used": font.family, **rc, "matplotlib": matplotlib.__version__}
    write_step_manifest(STEP, params=params, stats=stats, outputs=outputs,
                        inputs=[nwk, table, CONFIG_PATH, MEMBER_TABLE, ROOT / lst["cluster_list"], M12B, M13, M14B,
                                M14D, MANIFESTS / "07_funnel_filter.json", MANIFESTS / f"08_msa_tree_{tree}.json"],
                        notes=["USER 2026-12-06: main-figure unrooted tree, branches by kingdom, black dots for "
                               "published structures, overlay dots on >= 280 aa leaves by motility context; same day: "
                               "an identical tree with niche branch colours.",
                               "ABSENCE_NEEDS_FULL_WINDOW (lib.tree_helpers) and ARLA2_AS_THIS_STUDY (this script): "
                               "team-lead switches of 2026-12-06 that the user may reverse.",
                               'USER 2026-12-08: "in the unrooted tree with the >=280 aa dots, the dots should be '
                               'larger" -> OVERLAY_MM 1.6 (was 1.0); halo and the 1.2-mm black structure dots '
                               'unchanged, structure dots painted on top (checked in the SVG).',
                               'USER 2026-12-13: "I see this: Fig_archaellin_unrooted_main.png and it has the 700 '
                               'something >=280 and not the shorter list. this figure is outdated. I need the new '
                               'figures with their legends and the outdated ones to move out of that folder" -> overlay '
                               '= the lab list of long archaellins with a cut domain (430; step 13\'s small-pie set) '
                               'instead of the 719 leaves >= 280 aa; checks: overlay leaves = member-table leaves, '
                               'classes add up, >= 1 criterion = step 13\'s motility-view count. Outdated figures and '
                               'a copy of their manifest: results/archive/outdated_2026-12-13/ '
                               '(logs/archive_2026-12-13_moved_paths.tsv).'])


if __name__ == "__main__":
    main()
