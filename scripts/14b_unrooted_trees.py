"""Step 14b: unrooted tree, three annotated versions (user 2026-11-23), of each tree of config funnel.trees.

USER 2026-11-24: ONE tree, archaellin = all 6,943 archaellin-class sequences, no redundancy reduction (until then four
trees: archaellin with the FlaH-locus filter, archaellin_motility, archaellin_all, helix_all; their figures were
deleted, logs/single_tree_2026-11-24_deleted_paths.tsv). Versions:
  niche           branches coloured by ecological niche     -> results/figures/unrooted_niche_<tree>.*
  kingdom         branches coloured by NCBI Taxonomy kingdom -> results/figures/unrooted_kingdom_<tree>.*
  structclusters  markers for the structural clusters of the hand-cut extra domains
                  -> results/figures/unrooted_structclusters_<tree>_first_seq_ge4.* (default since 2026-12-10: MMseqs2 ->
                     Foldseek clustering, clusters >= 4 domains; the lab-list version unrooted_structclusters_<tree>.*
                     only with --clustering lab)
Each: .svg (live text), .png (600 dpi), _legend.txt (no PDF since USER 2026-11-24 "stop exporting images as PDF. png and
svg is sufficient"). Manifest per tree: results/manifests/14b_unrooted_trees_<tree>.json (the default run: niche, kingdom
and the first_seq >= 4 structclusters version).

DEFAULTS since the 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py; USER 2026-12-10 "clean up the old files
and keep the most recent trees and plots"): --clustering first_seq --min-cluster-size 4 (were: the lab list). The default
run draws all three versions; niche / kingdom are byte-identical to the lab-default run (checked: the geometry comes from
the lab keys, see lab_struct_key). Any other choice (--clustering lab, another clustering or size) draws ONLY the
structclusters version and writes the manifest 14b_unrooted_trees_<tree>_lab.json / _<key>_ge<N>.json, so that every
figure belongs to exactly one manifest. The identity check does not compare the page size of the UNIQUE structclusters
version (its page may be extended downwards for its larger key).

Annotations (since 2026-11-24; no iTOL files): the step-09 leaf table results/tables/tree_leaf_annotations.csv and the
structural-cluster member table results/tables/structural_cluster_members_on_trees.csv (step 09), read through
lib/leaf_annotations.py: leaf categories and colours (leaf_views; colours lib.tree_helpers), branch colours
(junction_branch_categories), solved-structure circles and labels (structure_leaves), structural-cluster markers
(struct_markers). The per-branch categories of each branch-coloured version are recorded as a checksum
(stats.variants.<v>.branch_categories_sha256); step 14c recomputes them with the same library call and stops if they
differ. Key counts = leaf-table counts, adding up to the leaves.

Layout: lib.tree_layout (pure equal-angle from the FastTree central node by default since 2026-11-23 - the former 3
equal-daylight passes made odd-angled tip forks; optional deep-node daylight with --daylight-passes 3
--daylight-min-leaves auto; 0 crossing branches checked; rotation to the narrowest width at figures.supp_width_mm,
page <= A4). ONE GEOMETRY PER TREE (user 2026-11-23: every figure of a tree is the same picture, only the annotation
colours change): rotation, scale, scale bar, page size, tree position and the slots of the annotation key (sized to the
largest key of the three versions; each version draws its key at the slot's top-left), the solved-structure key and
the scale bar are computed once from all three versions' keys; the structure labels are placed once (avoiding the
markers of every version); cluster numbers are drawn below the structure circles. Checked per tree and recorded in
the manifest (identity_checks): page, rotation, scale, leaf positions, structure-label positions, slots, SVG page size,
PNG size, and the positions of the structure circles, structure texts and scale bar in the written SVGs. The manifest
also records the page transform (stats.geometry) that step 14c uses. Branch lengths to scale; scale bar in
substitutions per site; no leaf labels. Solved-structure circles (this study / this study and published
independently / published elsewhere) with protein + PDB / 'this study' labels in every version.

Branch colouring (niche, kingdom): lib.leaf_annotations.junction_branch_categories (the rule of the former iTOL
TREE_COLORS niche files): a branch gets a category colour only if every leaf below it has that category, "below" = away
from the central node of the unrooted FastTree Newick (its basal trifurcation, the node the layout starts from); a
single-category clade is coloured including the branch leading to it; where categories mix, branches stay neutral.
Unknown niche / no data / lumped 'other' kingdom are never coloured and count as their own categories.

Structural clusters (step 09's member table; list config inputs.structure_clusters, read only, by the shared loader
lib.cluster_list.load_cluster_list; USER 2026-12-02 input/archellins_280plus_table_filtered.xlsx, one row per protein,
96 clusters, 430 members; numbers not comparable with the 117-cluster file of 2026-11-29 that the lab's tab20 order was
made for): each cluster member (a cut domain) -> its PSI-BLAST hit by UniParc ID
or NCBI accession (lib.leaf_annotations.map_members; other IDs and a cross-check through step 15's table
results/tables/cut_domains_id_map.csv) -> the leaf (without redundancy reduction the hit itself). A leaf carries a
marker if any domain maps to it. Marker colours (2026-12-02; team lead after USER 2026-11-29 rejected the tab20
light/dark pairs, "similar shades suggest the same domain in two places"): the clusters that step 14d colours, in 14d's
colours, read from 14d's manifest (stats.structural_clusters.colour_assignment.colours; the single colour source of
14b, 14c and 14d; 14d's recorded inputs must be the files read here), numbered next to their markers (one number per
group of nearby markers); every other cluster shares one dark neutral marker (lib.leaf_annotations.STRUCT_OTHER_COLOUR);
a leaf with domains of several structural clusters gets a ring labelled with the cluster numbers. The marker colours are
checked pairwise (dataviz validator maths, step 14's delta_e): >= 15 normal / >= 8 CVD, except the pairs 14d calls
'near' on its circle (>= 12 / 6, as 14d allows); recorded against the branch grey and the solved-structure colours.
Until 2026-12-02: clusters 1-15 in the lab's tab20 colours (lib.leaf_annotations.TAB20_15, retired).

Other clusterings (added 2026-12-10; USER: "I need the trees that show the clusters to use the MMS->foldseek clustering
with a cutoff of >=4 domains per cluster in an svg format"): --clustering KEY --min-cluster-size N (as step 14d; until the
2026-12-10 cleanup, without them the script drew the lab list; now first_seq >= 4 is the default, see DEFAULTS above).
Outside the default run only the structclusters version is drawn (niche / kingdom are not rewritten; their keys still
size the shared key slot). Leaf -> cluster of the clustering through step 09's member table (as steps
14c / 14d); markers: the clusters with >= N members (all of them, each its own colour) in the colours of step 14d's colour
table results/tables/structural_cluster_colours_<key>_ge<N>.csv (checked against 14d's manifest of that run, which must
have read the same files), numbered as before; the smaller clusters share the dark neutral marker; a leaf whose cut
domain (lab list) is not in the clustering gets no marker (key: a row without a symbol, "not in clustering, not
marked", with the count). Until 2026-12-10 (same day) an open neutral circle; removed, USER standing rule: no
open / empty circles on dense trees (they stack into unreadable grey); as on the circular tree, where they are neutral.
Marker colours are checked pairwise as above, except the pairs that step 14d lists as below their requirement (one
colour per cluster cannot meet every requirement; recorded, not re-judged). Outputs:
unrooted_structclusters_<tree>_<key>_ge<N>.{svg,png}, _legend.txt; manifest 14b_unrooted_trees_<tree>_<key>_ge<N>.json
(the default first_seq >= 4 run: 14b_unrooted_trees_<tree>.json, with niche and kingdom).
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import logging
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import Bio
import fontTools
import matplotlib
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath

sys.path.insert(0, str(Path(__file__).parent))
from lib.common import (CONFIG_PATH, INTERIM, MANIFESTS, RESULTS, ROOT, get_logger, load_config,  # noqa: E402
                        nterm_region_length, sha256_file, write_step_manifest)
from lib.figure_kit import (DPI, INK, INK2, MM, STRUCT_HALO_PT, STRUCT_MM, SVG_NS, Font, box_free, draw_key,  # noqa: E402
                            draw_labels, draw_scalebar, draw_structure_circles, group_points, key_layout, key_texts,
                            new_page, occupancy, place, place_labels, save_outputs, scalebar_layout, setup_matplotlib,
                            structure_key_entries, structure_sentence, svg_use_colours, verify_outputs)
import lib.leaf_annotations as la  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-02: one loader for the cluster list)
from lib.cluster_list import LAB_KEY, clustering_labels, load_clustering  # noqa: E402  (2026-12-10: --clustering)
from lib.common import read_csv_table  # noqa: E402
from lib.tree_helpers import rel, tree_base  # noqa: E402
from lib.tree_layout import DAYLIGHT_PASSES, choose_rotation, crowded_fraction, rotate, unrooted_layout  # noqa: E402

STEP = "14b_unrooted_trees"
log = get_logger(STEP)

TREES = list(load_config()["funnel"]["trees"])   # USER 2026-11-24: one tree (archaellin)
VARIANTS = ["niche", "kingdom", "structclusters"]
MEMBER_TABLE = RESULTS / "tables" / "structural_cluster_members_on_trees.csv"   # step 09
OUT = {"figures": RESULTS / "figures"}                                         # --test-dir redirects it
LAYOUT = {"passes": DAYLIGHT_PASSES, "min_leaves": "auto"}             # from the command line (main)
MARGIN_MM, PAGE_MAX_H_MM = 3.0, 297.0
BAND_GAP_PT = 16.0
NEUTRAL = "#8f8d87"                   # mixed / uncoloured branches (light neutral; the key and legend say "grey")
NEUTRAL_PT, COLOURED_PT = 0.2, 0.35   # branch strokes
STRUCT_BRANCH = "#a8a6a0"             # structural-cluster version: thin light branches under the markers
STRUCT_BRANCH_PT = 0.2
# Cluster marker colours: step 14d's (2026-12-02; the lab's tab20 colours TAB20_15 retired), read from its manifest
M14D = MANIFESTS / "14d_annotated_tree_circular.json"
OTHER_MARKER = la.STRUCT_OTHER_COLOUR   # every cluster without a colour of its own: one dark neutral marker
DELTA_E = {}                            # step 14's delta_e, loaded in main() before setup_matplotlib
MIN_DE_NORMAL, MIN_DE_CVD = 15.0, 8.0   # dataviz validator floors (marker colours pairwise; 14d's 'far' requirement);
                                        # pairs that 14d calls interleaved / near: 14d's recorded requirement
MARKER_MM, OTHER_MM, RING_MM = 1.5, 1.1, 1.9
MARKER_EDGE_PT, RING_EDGE_PT = 0.4, 0.8
LABEL_PT = 7.0
GROUP_MM = 10.0                       # markers of one cluster closer than this share one number label
CROWD_MM = 0.3
BL_TOL = 1e-9
# 2026-12-10: other clusterings (module docstring)
DEFAULT_MIN_CLUSTER_SIZE = 4
DEFAULT_CLUSTERING = "first_seq"      # 2026-12-10 cleanup: the default (was LAB_KEY); the lab list via --clustering lab
MANIFEST_SUFFIX = {"s": ""}           # set in main(): "" for the default run, else _lab / _<key>_ge<N>
COLOUR_TABLE = RESULTS / "tables" / "structural_cluster_colours_{key}_ge{n}.csv"     # step 14d (single colour source)
UNIQUE = {}                           # set in main(): key, min_size, suffix, clustering, colour table, 14d manifest


def _delta_e():
    """Step 14's delta_e (OKLab x100, unsimulated or Machado protan / deutan; the dataviz validator maths), loaded as
    in steps 14c / 14d (its logger silenced, so no log file of step 14 is created). Call BEFORE setup_matplotlib:
    step 14 imports pyCirclize, which sets savefig.bbox = 'tight' and pad 0.5 in on import (2026-12-02: loaded after
    it, the first run wrote a page 72 pt too large and stopped in verify_outputs)."""
    name = "14_supp_archaellin_tree_circular"
    logging.getLogger(name).addHandler(logging.NullHandler())
    spec = importlib.util.spec_from_file_location("step14", Path(__file__).parent / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.log = log
    return mod.delta_e


# --------------------------------------------------------------------------- #
# Structural-cluster colours: step 14d's (single source)
# --------------------------------------------------------------------------- #
def _manifest_sha(man: dict, path: Path) -> str | None:
    want = path.relative_to(ROOT).as_posix()
    hits = [i.get("sha256") for i in man["inputs"] if i["path"].replace("\\", "/") == want]
    return hits[0] if hits else None


def cluster_colours_14d(paths: list[Path]) -> tuple[dict, dict]:
    """{cluster: colour} of the clusters step 14d colours (stats.structural_clusters.colour_assignment.colours), after
    checking that 14d read the same files (sha256 of `paths`: leaf table, member table, cluster list, Newick); and
    14d's pair classes and requirements (interleaved / near) for the colour check."""
    m = json.loads(M14D.read_text(encoding="utf-8"))
    stale = [rel(p) for p in paths if _manifest_sha(m, p) != sha256_file(p)]
    if stale:
        raise SystemExit(f"step 14d's manifest was made from other versions of {stale}: re-run step 14d first")
    sc = m["stats"]["structural_clusters"]
    cols = {int(c): h.upper() for c, h in sc["colour_assignment"]["colours"].items()}
    if sorted(cols) != sorted(int(c) for c in sc["coloured_clusters"]) or \
            any(not re.fullmatch(r"#[0-9A-F]{6}", h) for h in cols.values()):
        raise SystemExit("step 14d's manifest: colour assignment and coloured_clusters disagree")
    req = m["params"]["colour_assignment"]["requirements"]
    pairs = {(min(r["a"], r["b"]), max(r["a"], r["b"])): r["class"]
             for r in sc["colour_assignment"].get("interleaved_or_near_pairs", [])}
    return cols, {"run_utc": m["run_utc"], "manifest_sha256": sha256_file(M14D), "requirements": req,
                  "pair_class": pairs}


def cluster_colours_table(paths: list[Path]) -> tuple[dict, dict]:
    """UNIQUE mode (2026-12-10): {cluster: colour} from step 14d's colour table (UNIQUE['table']), after checking that
    the table is the one 14d's manifest of that run records (sha256), that 14d read the same files (`paths`, as
    cluster_colours_14d) and that table and manifest agree; 14d's pair classes / requirements and the pairs it lists as
    below their requirement."""
    man, tab = UNIQUE["manifest"], UNIQUE["table"]
    m = json.loads(man.read_text(encoding="utf-8"))
    stale = [rel(p) for p in paths if _manifest_sha(m, p) != sha256_file(p)]
    if stale:
        raise SystemExit(f"{man.name} was made from other versions of {stale}: re-run step 14d with the same options")
    u = m["stats"]["unique_mode"]
    if u["colour_table"]["sha256"] != sha256_file(tab):
        raise SystemExit(f"{tab.name} differs from the table step 14d wrote: re-run step 14d")
    t = pd.read_csv(tab, dtype=str, keep_default_na=False)
    cols = {int(c): h.upper() for c, h in zip(t["cluster"], t["colour_hex"])}
    if cols != {int(c): h.upper() for c, h in m["stats"]["structural_clusters"]["colour_assignment"]["colours"].items()} \
            or len(set(cols.values())) != len(cols) or any(not re.fullmatch(r"#[0-9A-F]{6}", h) for h in cols.values()):
        raise SystemExit(f"{tab.name}: colours differ from step 14d's manifest or are not unique")
    req = m["params"]["colour_assignment"]["requirements"]
    pairs = {(min(r["a"], r["b"]), max(r["a"], r["b"])): r["class"]
             for r in m["stats"]["unique_mode"]["pairs_all"] if r["class"] != "far"}
    below = {(min(r["a"], r["b"]), max(r["a"], r["b"])) for r in u["pairs_below_requirement"]["pairs"]}
    n_members = {int(c): int(n) for c, n in zip(t["cluster"], t["n_members"])}
    return cols, {"run_utc": m["run_utc"], "manifest": rel(man), "manifest_sha256": sha256_file(man),
                  "colour_table": rel(tab), "colour_table_sha256": sha256_file(tab), "requirements": req,
                  "pair_class": pairs, "accepted_below": below, "n_members": n_members}


def lab_struct_key(font: Font, df: pd.DataFrame, mt: pd.DataFrame, tree: str, paths: list[Path]) -> dict:
    """UNIQUE mode: the lab version's structural-cluster key (as run_tree builds it without the options), only to size
    the shared key slot, so that the tree geometry (rotation, scale, position) is the lab figures'."""
    colour_of, _ = cluster_colours_14d(paths)
    sm = la.struct_markers(df, mt, tree, coloured=set(colour_of))
    named = sorted(c for c in colour_of if sm["members_placed"].get(c))
    others = sorted(c for c in sm["members_placed"] if c not in colour_of)
    entries = [{"label": f"Cluster {c}", "colour": colour_of[c], "n": sm["members_placed"][c], "swatch": "dot",
                "ms": MARKER_MM * MM, "mec": "#ffffff", "mew": MARKER_EDGE_PT} for c in named]
    if others:
        entries.append({"label": f"{len(others)} other clusters", "colour": OTHER_MARKER,
                        "n": sum(sm["members_placed"][c] for c in others), "swatch": "dot", "ms": OTHER_MM * MM,
                        "mec": "#ffffff", "mew": MARKER_EDGE_PT})
    if sm["collisions"]:
        entries.append({"label": "several clusters on one leaf", "colour": INK, "n": None, "swatch": "ring",
                        "ms": RING_MM * MM, "mew": RING_EDGE_PT})
    return key_layout(font, "Structural cluster", entries, sum(sm["members_placed"].values()), ncol=2,
                      count_header="domains")


def unique_key_place(g: dict, font: Font, key: dict, segs: np.ndarray, pads: list, labels: list) -> dict:
    """UNIQUE mode: the (larger) key on the lab geometry without moving the tree. Candidates: the key typeset in 2-4
    columns; positions on a 2-pt grid inside the page margins, the page possibly extended downwards up to
    PAGE_MAX_H_MM; a position is free if the key box, with lib.figure_kit's clearance, touches no branch, leaf pad
    (marker / structure circle), label or leader, and no other block (solved-structure key, scale bar). Chosen: the
    smallest page height, then the lowest and right-most position. Returns {kl, xy, H, ncol, candidates}."""
    W, M, H0 = g["W"], g["M"], g["H"]
    H_max = PAGE_MAX_H_MM * MM
    occ = occupancy(segs, np.array(pads).reshape(-1, 3), W, H_max)
    lead = [(lb["x"], lb["y"], lb["lx"], lb["ly"]) for lb in labels if lb.get("leader")]
    if lead:
        occ |= occupancy(np.array(lead), np.zeros((0, 3)), W, H_max)
    for lb in labels:
        occ[max(0, int(lb["ly"] - lb["h"] / 2)):int(lb["ly"] + lb["h"] / 2) + 2,
            max(0, int(lb["lx"] - lb["w"] / 2)):int(lb["lx"] + lb["w"] / 2) + 2] = True
    for name, pos in g["placed"].items():
        if name != "key":
            b = g["blocks"][name]
            occ[max(0, int(pos[2])):int(pos[2] + b["h"]) + 2, max(0, int(pos[1])):int(pos[1] + b["w"]) + 2] = True
    best, cands = None, []
    for ncol in (2, 3, 4):
        kl = key_layout(font, key["title"], key["entries"], key["total"], ncol=ncol, count_header="domains")
        if kl["w"] > W - 2 * M:
            continue
        found = None
        for y in np.arange(M, H_max - M - kl["h"] + 1e-9, 2.0)[::-1]:          # lowest first ...
            for x in np.arange(W - M - kl["w"], M - 1e-9, -2.0):                 # ... right-most first
                if box_free(occ, x, y, kl["w"], kl["h"]):
                    Hn = max(H0, y + kl["h"] + M)
                    if found is None or Hn < found[0] - 1e-9:
                        found = (Hn, float(x), float(y))
                    break
        if found:
            cands.append({"ncol": ncol, "w": round(kl["w"], 1), "h": round(kl["h"], 1), "page_h_mm": round(float(found[0]) / MM, 1)})
            if best is None or found[0] < best["H"] - 1e-9:
                best = {"kl": kl, "xy": (found[1], found[2]), "H": found[0], "ncol": ncol}
    if best is None:
        raise SystemExit("UNIQUE mode: the key does not fit on an A4 page next to the tree")
    best["candidates"] = cands
    return best


def unique_markers(mt: pd.DataFrame, tree: str, cl, shown: set) -> dict:
    """UNIQUE mode: struct_markers' structure for the clustering `cl` (leaf -> cluster through step 09's member table,
    one member per leaf, as steps 14c / 14d): kind = cluster number if shown, 'other' (smaller cluster), 'notin' (a cut
    domain of the lab list that the clustering does not contain; listed in 'notin', not in kind: no marker)."""
    leaf_of = {m.lower(): lf for m, lf in zip(mt["member"], mt[f"leaf_{tree}"])}
    leaf_cl = {}
    for m in cl.members:
        lf = leaf_of.get(m.lower())
        if not lf or lf in leaf_cl:
            raise SystemExit(f"{cl.key}: member {m} has no tree leaf in step 09's member table, or shares one")
        leaf_cl[lf] = {cl.cluster(m): 1}
    kind = {lf: (next(iter(cs)) if next(iter(cs)) in shown else "other") for lf, cs in leaf_cl.items()}
    lab_leaves = {lf for lf in mt[f"leaf_{tree}"] if lf}
    notin = sorted(lab_leaves - set(leaf_cl))
    if len(notin) != cl.facts.get("n_lab_members_not_in_clustering", 0):
        raise SystemExit(f"{cl.key}: {len(notin)} lab-list leaves not in the clustering, the loader says "
                         f"{cl.facts.get('n_lab_members_not_in_clustering')}")
    # the 'notin' leaves get no marker (2026-12-10, USER rule: no open circles on dense trees): not in `kind`
    placed = Counter(next(iter(cs)) for cs in leaf_cl.values())
    if dict(placed) != cl.counts:
        raise SystemExit(f"{cl.key}: domains per cluster on the leaves != the loader's members per cluster")
    mem = {m.lower() for m in cl.members}
    sub = mt[[m.lower() in mem for m in mt["member"]]]
    return {"leaf_clusters": leaf_cl, "kind": kind, "members_placed": placed, "collisions": {},
            "status_per_cluster": {}, "status_total": dict(Counter(sub[f"status_{tree}"])), "notin": notin}


def marker_colour_checks(colour_of: dict, info: dict, delta_e) -> dict:
    """Every pair of marker colours (the coloured clusters and the shared neutral marker): normal dE and the worse of
    protan / deutan (validator maths) >= the requirement of 14d's pair class (interleaved / near as recorded by 14d;
    every other pair, incl. the neutral marker, MIN_DE_NORMAL / MIN_DE_CVD); stops otherwise. Also recorded: each
    colour against the branch grey and the solved-structure colours."""
    req = info["requirements"]
    accepted = info.get("accepted_below", set())      # UNIQUE mode: pairs step 14d lists as below their requirement
    cols = {**{f"cluster {c}": h for c, h in sorted(colour_of.items())}, "other clusters": OTHER_MARKER.upper()}
    keys = {f"cluster {c}": c for c in colour_of}

    def d(a, b):
        return round(delta_e(a, b), 1), round(min(delta_e(a, b, "protan"), delta_e(a, b, "deutan")), 1)
    rows, bad = [], []
    for a, b in itertools.combinations(cols, 2):
        ca, cb = keys.get(a), keys.get(b)
        cls = info["pair_class"].get((min(ca, cb), max(ca, cb))) if ca and cb else None
        rn, rc = ((req[cls]["dE_normal"], req[cls]["dE_cvd"]) if cls else (MIN_DE_NORMAL, MIN_DE_CVD))
        n, c = d(cols[a], cols[b])
        rows.append({"a": a, "b": b, "class_14d": cls or "far", "dE_normal": n, "dE_cvd": c, "required": [rn, rc]})
        if (n < rn or c < rc) and ca and cb and (min(ca, cb), max(ca, cb)) in accepted:
            rows[-1]["below_requirement_recorded_by_14d"] = True
        elif n < rn or c < rc:
            bad.append(rows[-1])
    if bad:
        raise SystemExit(f"marker colours below their requirement: {bad}")
    others = {"branch grey": STRUCT_BRANCH.upper(), "structure: this study": "#CCBB44", "structure: published": "#000000"}
    vs = [{"a": a, "b": b, **dict(zip(("dE_normal", "dE_cvd"), d(ca, cb)))}
          for a, ca in cols.items() for b, cb in others.items()]
    return {"colours": cols, "pairs": rows, "worst_normal": min(rows, key=lambda r: r["dE_normal"]),
            "worst_cvd": min(rows, key=lambda r: r["dE_cvd"]),
            "vs_branch_and_structures_closest": sorted(vs, key=lambda r: r["dE_normal"])[:6]}


# --------------------------------------------------------------------------- #
# Inputs (step-09 leaf table + lib.leaf_annotations)
# --------------------------------------------------------------------------- #
def variant_spec(variant: str, views: dict, leaves_in_table: list[str]) -> dict:
    """Leaf categories (lib.leaf_annotations.leaf_views labels), colours of the coloured categories, the uncoloured
    categories (never coloured) and the key order."""
    v = views[variant]
    unc = la.BRANCH_UNCOLOURED[variant]
    colours = {k: c for k, c in v["legend"] if k not in unc}
    order = [k for k, _ in v["legend"]]
    return {"leaf_cat": dict(zip(leaves_in_table, v["labels"])), "colours": colours, "uncoloured": unc,
            "order": order, "title": "Ecological niche" if variant == "niche" else "Kingdom",
            "mixed_label": "mixed niches below" if variant == "niche" else "mixed kingdoms below",
            "counts": v["counts"]}


def branch_colours(T: dict, tree, spec: dict) -> dict:
    """Category of the branch into each layout node (None = neutral): lib.leaf_annotations.junction_branch_categories
    on the Newick as read; per-category statistics of the maximal coloured nodes."""
    cats, stats = la.junction_branch_categories(tree, spec["leaf_cat"], spec["uncoloured"])
    node_cat = [cats[id(c)] for c in T["clades"]]
    return {"node_cat": node_cat, "stats": stats}


def branch_sha(T: dict, node_cat: list) -> str:
    """Checksum of the per-branch categories in layout (preorder) order, keyed by the leaf set below each node;
    step 14c recomputes it."""
    import hashlib
    h = hashlib.sha256()
    for i in range(1, T["n"]):
        h.update(f"{T['name'][i] or i}\t{node_cat[i] or ''}\n".encode())
    return h.hexdigest()


# --------------------------------------------------------------------------- #
# Page and drawing
# --------------------------------------------------------------------------- #
def compose(P: np.ndarray, T: dict, width_mm: float, pad: float, blocks_fn) -> dict:
    """Rotation and scale (page <= A4), page coordinates (pt, y down), blocks (keys, scale bar) in free corners of
    the tree's box, else in a band below."""
    W, M, H_max = width_mm * MM, MARGIN_MM * MM, PAGE_MAX_H_MM * MM
    par, leaf_idx = T["parent"], T["leaf_idx"]
    reserve = 0.0
    for attempt in range(3):
        rot = choose_rotation(P, W - 2 * M - pad, H_max - 2 * M - pad - reserve)
        s = rot["pt_per_subst"]
        Q = rotate(P, rot["deg"])
        x_shift, y_shift = M + pad / 2 + ((W - 2 * M - pad) - rot["w_subst"] * s) / 2, M + pad / 2
        X = (Q[:, 0] - Q[:, 0].min()) * s + x_shift
        Y = (Q[:, 1].max() - Q[:, 1]) * s + y_shift
        tree_h = rot["h_subst"] * s + pad
        H_tree = 2 * M + tree_h
        segs = np.column_stack([X[par[1:]], Y[par[1:]], X[1:], Y[1:]])
        occ = occupancy(segs, np.column_stack([X[leaf_idx], Y[leaf_idx], np.full(len(leaf_idx), pad / 2)]), W, H_tree)
        area = (M, M, W - M, M + tree_h)
        blocks = blocks_fn(s, W)
        placed, taken, unplaced = {}, set(), []
        for b in blocks:
            pos = place(occ, area, b["w"], b["h"], b["prefs"], taken)
            if pos is None:
                unplaced.append(b)
                continue
            placed[b["name"]] = pos
            taken.add(pos[0])
            occ[max(0, int(pos[2])):int(pos[2] + b["h"]) + 2, max(0, int(pos[1])):int(pos[1] + b["w"]) + 2] = True
        band, H = 0.0, H_tree
        if unplaced:
            x = M
            for b in unplaced:
                placed[b["name"]] = ("band", x, H_tree)
                x += b["w"] + BAND_GAP_PT
            if x - BAND_GAP_PT > W - M + 1e-6:
                raise SystemExit("keys do not fit in one band below the tree")
            band = max(b["h"] for b in unplaced) + M
            H = H_tree + band
        if H <= H_max + 1e-6:
            break
        reserve = band
    else:
        log.warning("page height %.1f mm exceeds %.0f mm", H / MM, PAGE_MAX_H_MM)
    return {"W": W, "H": H, "M": M, "X": X, "Y": Y, "s": s, "rot": rot, "tree_h": tree_h, "H_tree": H_tree,
            "x_shift": x_shift, "y_shift": y_shift,
            "band": band, "blocks": {b["name"]: b for b in blocks}, "placed": placed, "attempts": attempt + 1}


def branch_patch(ax, X, Y, par, nodes, colour, lw, z):
    nodes = np.asarray(nodes, int)
    if not len(nodes):
        return
    verts = np.empty((2 * len(nodes), 2))
    verts[0::2] = np.column_stack([X[par[nodes]], Y[par[nodes]]])
    verts[1::2] = np.column_stack([X[nodes], Y[nodes]])
    codes = np.tile([MplPath.MOVETO, MplPath.LINETO], len(nodes))
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor="none", edgecolor=colour, linewidth=lw,
                           capstyle="round", joinstyle="round", clip_on=False, zorder=z))


# --------------------------------------------------------------------------- #
# Legend text
# --------------------------------------------------------------------------- #
def tree_label(tree: str, m07: dict) -> str:
    t07 = m07["stats"]["trees"][tree]
    if t07.get("best_ref_class") == ["archaellin"] and "archaellum_locus" not in t07.get("stages", []):
        return f"{tree} (all archaellin-class sequences)"
    return tree


def tree_set_sentence(tree: str, cfg: dict, m07: dict) -> str:
    """What the tree set is (checked against the step-07 manifest, so the wording cannot silently go stale)."""
    t07, red = m07["stats"]["trees"][tree], m07["stats"]["redundancy"][tree]
    st = t07.get("stages", [])
    qc = ["exclude_incomplete_sequences", "exclude_multi_copy_helix", "exclude_curated_artefacts", "helix_coverage"]
    hc = next(s for s in m07["params"]["funnel"]["stages"] if s["name"] == "helix_coverage")
    cover = (f"pass the sequence filters (no unknown residue in the signal peptide and α1 helix, intact N-terminus, a "
             f"single copy of the signal peptide and α1 helix) and cover at least {float(hc['min']):.0%} of the signal "
             f"peptide + α1-helix query ({nterm_region_length(cfg)} aa)")
    n, forced = t07["n_total"], int(t07.get("n_forced") or 0)
    if st == qc and t07.get("best_ref_class") == ["archaellin"] and not red.get("enabled"):
        s = (f"all {n - forced:,} PSI-BLAST hits that {cover} and whose best full-length match in the reference set is "
             "an archaellin, irrespective of genomic context (the motility-associated genomic context is an "
             "annotation, not a filter)"
             + (f", plus {forced:,} reference archaellins of known structure added outside these filters" if forced else ""))
        return (f"Tree set ({tree_label(tree, m07)}): {s} (see Methods). Each leaf is one unique sequence (no "
                f"redundancy reduction; {red['n_clusters']:,} leaves).")
    raise SystemExit(f"tree set definition of {tree} changed: update tree_set_sentence()")


def tree_method_sentence(m08: dict) -> str:
    st, p = m08["stats"], m08["params"]
    mv = re.search(r"muscle (\d+(?:\.\d+)+)", p["muscle"], re.I)
    fv = re.search(r"FastTree (\d+(?:\.\d+)+)", p["fasttree"])
    tr = st["trimming"]
    return (f"Full-length sequences were aligned with MUSCLE {mv.group(1) if mv else '?'} ({st['muscle_mode']}); "
            f"columns with more than {tr['max_gap_fraction']:.0%} gaps were removed ({tr['columns_after']:,} of "
            f"{tr['columns_before']:,} kept); the tree was inferred with FastTree {fv.group(1) if fv else '?'} "
            f"(options {' '.join(p['fasttree_args'])}).")


def layout_sentence(n_leaves: int, sl_label: str) -> str:
    k, m = LAYOUT["passes"], LAYOUT.get("used_min_leaves", 0)
    if k == 0:
        extra = ""
    elif m > 0:
        extra = (f", followed by {k} equal-daylight {plural(k, 'pass', 'passes')} applied only at deep nodes (every "
                 f"subtree around the node has at least {m:,} leaves), so the forks near the tips keep their "
                 "equal-angle shape")
    else:
        extra = f", followed by {k} equal-daylight {plural(k, 'pass', 'passes')}"
    return (f"Approximate maximum-likelihood tree (FastTree) of {n_leaves:,} protein sequences, drawn unrooted with "
            "branch lengths to scale: equal-angle layout from the central node of the tree (the basal trifurcation "
            f"of the FastTree tree){extra}; no branches cross. Scale bar, {sl_label}. Leaf labels are not shown.")


def category_legend(variant, tree, n_leaves, spec, bc, counts, cfg, m07, m08, sl_label, nwk, table_name) -> str:
    what = "ecological niche" if variant == "niche" else "NCBI Taxonomy kingdom"
    unc = sorted(spec["uncoloured"] & set(counts)) or sorted(spec["uncoloured"])
    title = f"Unrooted tree of the {tree_label(tree, m07)} set, branches coloured by {what}."
    rule = (f"Branch colour: a branch is coloured with a {'niche' if variant == 'niche' else 'kingdom'} only if every "
            "leaf below it, i.e. on its side away from the central node of the tree, has that "
            f"{'niche' if variant == 'niche' else 'kingdom'}; a clade of one {'niche' if variant == 'niche' else 'kingdom'} "
            "is therefore coloured including the branch leading to it. Branches above a junction that joins leaves of "
            f"different {'niches' if variant == 'niche' else 'kingdoms'} stay grey, and so do leaves and clades of "
            + " / ".join(f'"{u}"' for u in unc) + ", which are never coloured and count as their own category (no "
            f"{'niche' if variant == 'niche' else 'kingdom'} is inferred for them). Coloured: "
            + "; ".join(f"{k} {v['clades']:,} {plural(v['clades'], 'clade')} and {v['single_leaves']:,} single "
                        f"{plural(v['single_leaves'], 'leaf', 'leaves')} ({v['leaves']:,} leaves)"
                        for k, v in sorted(bc["stats"].items(), key=lambda kv: spec["order"].index(kv[0]))) + ".")
    if variant == "niche":
        # 2026-11-29 (USER "unknown and no data should be the same niche category"): no niche "no data" any more
        src = ("Niche of a leaf: the ecological niche of the sequence's genome (Thermophile, Halophile, Mesophile or "
               '"Unknown"; step 06, from BioSample metadata and taxonomy rules; see Methods); "Unknown" also covers '
               "the sequences without an NCBI record (UniParc only), for which no niche could be assigned.")
        if la.NO_DATA_LABEL in counts:
            raise SystemExit('niche "no data" in the leaf table: the legend says Unknown covers it (step 09)')
        files = f"results/tables/{table_name} (column niche; step 09, from results/annotation/ecology.tsv)"
    else:
        src = ("Kingdom of a leaf: the NCBI Taxonomy kingdom of the sequence's organism (ecology table of step "
               '06, else the hit metadata of step 04); "no data", no kingdom available.')
        files = f"results/tables/{table_name} (column kingdom; step 09)"
    p_n = (f"Leaves per {'niche' if variant == 'niche' else 'kingdom'}: "
           + "; ".join(f"{k} {counts[k]:,}" for k in spec["order"] if counts.get(k)) + f" (total {n_leaves:,}).")
    p_src = f"Source data: tree {nwk.name} (results/tree/{tree}/); {files}."
    return "\n\n".join([title, layout_sentence(n_leaves, sl_label), rule, src, tree_set_sentence(tree, cfg, m07),
                        tree_method_sentence(m08), p_n, p_src]) + "\n"


def plural(n: int, one: str, many: str | None = None) -> str:
    return one if n == 1 else (many or one + "s")


def struct_legend(tree, n_leaves, sm, mt, clusters, csv_path, cfg, m07, m08, sl_label, nwk, colour_of,
                  table_name) -> str:
    st = Counter(mt[f"status_{tree}"])
    n_mem = len(mt)
    n_cl = len(clusters)
    coloured = sorted(colour_of)
    n_other = n_cl - len(coloured)
    clustered = bool(m07["stats"]["redundancy"][tree].get("enabled"))
    title = f"Unrooted tree of the {tree_label(tree, m07)} set with the structural clusters of the extra domains."
    on_leaf = st.get("leaf_representative", 0) + st.get("in_leaf_cluster", 0)
    p = (f"Markers: leaves that carry a protein whose hand-cut extra domain is in one of the {n_cl:,} structural "
         f"clusters (Foldseek; {n_mem:,} domains; file {csv_path.name}). The {len(coloured)} clusters with the most "
         f"domains on the tree (clusters {', '.join(map(str, coloured))}; "
         f"{sum(sm['members_placed'].get(c, 0) for c in coloured):,} domains) have the colours of the annotated "
         "circular tree (Figure SX; colours assigned there by tree position, clearly different hues for clusters whose "
         "leaves interleave) and are numbered next to their markers (one number per group of nearby markers); the "
         f"other {n_other:,} clusters ({sum(v for c, v in sm['members_placed'].items() if c not in colour_of):,} "
         "domains) share one dark grey marker. Each domain's protein was mapped to its PSI-BLAST hit by its UniParc ID "
         "or NCBI protein accession (cut-domain file names through the CUT-domain ID table of step 15, which also "
         "served as a cross-check) and then to the leaf ")
    if on_leaf == n_mem and not clustered:      # 2026-12-02: the new list holds only tree leaves
        p += (f"of that hit (one leaf per sequence): all {n_mem:,} domains of the list are on the tree, "
              f"on {len(sm['kind']):,} leaves.")
    else:
        p += ((f"whose 90%-identity cluster contains the hit: {st.get('leaf_representative', 0):,} domains are leaf "
               f"representatives, {st.get('in_leaf_cluster', 0):,} are in a leaf's cluster, " if clustered else
               f"of that hit (one leaf per sequence): {st.get('leaf_representative', 0):,} domains are on a leaf, ")
              + f"{st.get('hit_not_in_tree', 0):,} are hits that are not in this tree set, "
              f"{st.get('not_a_hit', 0):,} are not PSI-BLAST hits"
              + (f" and {st['not_in_id_map']:,} are not in the step-15 table" if st.get("not_in_id_map") else "")
              + f". {len(sm['kind']):,} leaves carry a marker.")
    if sm["collisions"]:
        items = "; ".join(f"{lf} (clusters " + ", ".join(f"{c} ({k} {plural(k, 'domain')})"
                                                         for c, k in sorted(cs.items())) + ")"
                          for lf, cs in sorted(sm["collisions"].items(), key=lambda kv: sorted(kv[1])))
        p += (f" A ring marks a leaf that carries domains of more than one structural cluster, "
              f"labelled with their numbers ({len(sm['collisions'])} {plural(len(sm['collisions']), 'leaf', 'leaves')}): "
              f"{items}.")
    else:
        p += " No leaf carries domains of more than one structural cluster."
    absent = [c for c in coloured if not sm["members_placed"].get(c)]
    if absent:
        p += f" Clusters {', '.join(map(str, absent))} have no domain in this tree."
    p_src = (f"Source data: tree {nwk.name} (results/tree/{tree}/); {csv_path.relative_to(ROOT).as_posix()} (read "
             f"only); data/interim/hits.tsv and results/tables/cut_domains_id_map.csv; one row per domain with its hit, "
             f"status and leaf: "
             f"{MEMBER_TABLE.relative_to(ROOT).as_posix()}; per leaf: results/tables/{table_name} (columns "
             "structural_clusters, structural_cluster_n_domains); both written by step 09.")
    return "\n\n".join([title, layout_sentence(n_leaves, sl_label), p, tree_set_sentence(tree, cfg, m07),
                        tree_method_sentence(m08), p_src]) + "\n"


def struct_legend_unique(tree, n_leaves, sm, cfg, m07, m08, sl_label, nwk, colour_of, table_name, lab_path) -> str:
    """Legend of the UNIQUE-mode structclusters version (2026-12-10; module docstring)."""
    cl, n_min = UNIQUE["cl"], UNIQUE["min_size"]
    shown = sorted(colour_of)
    small = sorted(c for c in cl.counts if c not in colour_of)
    n_shown, n_small = sum(cl.counts[c] for c in shown), sum(cl.counts[c] for c in small)
    n_lab = len(load_cluster_list(lab_path, cfg).members)
    title = (f"Unrooted tree of the {tree_label(tree, m07)} set with the {cl.label} structural clusters of the extra "
             f"domains (clusters with ≥ {n_min} domains).")
    p = (f"Markers: leaves that carry a protein whose hand-cut extra domain is in the {cl.label} clustering "
         f"({cl.method.split(' (lab')[0]}; file {cl.path.name}: {len(cl.counts)} clusters, {len(cl.members):,} "
         f"domains). The {len(shown)} clusters with at least {n_min} domains ({n_shown:,} domains) each have their own "
         "colour, the colours of the annotated circular tree drawn with the same clustering (Figure SX; colour table "
         f"{rel(UNIQUE['table'])}), and are numbered next to their markers (one number per group of nearby markers); "
         f"the other {len(small)} clusters ({n_small:,} domains) share one dark grey marker, and the "
         f"{len(sm['notin']):,} of the lab's {n_lab:,} cut domains that are not in this clustering are not marked "
         "(listed in the key without a symbol). Each domain's protein was mapped to its PSI-BLAST hit by its UniParc ID or NCBI protein "
         "accession (cut-domain file names through the CUT-domain ID table of step 15) and then to the leaf of that "
         f"hit (one leaf per sequence): all {len(cl.members):,} domains of the clustering are on the tree, one per "
         "leaf. With this many colours, some clusters far apart on the tree have similar colours; the numbers identify "
         "the clusters.")
    p_src = (f"Source data: tree {nwk.name} (results/tree/{tree}/); {rel(cl.path)} (read only; clustering "
             f"{cl.label}); member -> leaf: {MEMBER_TABLE.relative_to(ROOT).as_posix()} (step 09; lab list "
             f"{lab_path.relative_to(ROOT).as_posix()}); colours: {rel(UNIQUE['table'])} (step 14d); per leaf: "
             f"results/tables/{table_name}.")
    return "\n\n".join([title, layout_sentence(n_leaves, sl_label), p, tree_set_sentence(tree, cfg, m07),
                         tree_method_sentence(m08), p_src]) + "\n"


# --------------------------------------------------------------------------- #
# One tree
# --------------------------------------------------------------------------- #
def run_tree(tree: str, variants: list[str], cfg: dict, font: Font, rc: dict, mt: pd.DataFrame, clusters: list[dict],
             csv_path: Path, m07: dict) -> dict:
    """One geometry per tree (user 2026-11-23: every figure of a tree is the same picture, only the annotation colours
    change): rotation, scale, page size, tree position, and the slots of the annotation key (sized to the largest key
    of the three versions), the solved-structure key and the scale bar are computed once, from all three versions'
    keys, whichever versions are drawn; the structure labels are placed once (avoiding every version's markers)."""
    tdir = RESULTS / "tree" / tree
    nwk = tdir / f"{tree_base(tree)}.nwk"
    table = la.leaf_table_path(tree, cfg)
    width_mm = float(cfg["figures"]["supp_width_mm"])
    bio_tree = Phylo.read(nwk, "newick")
    lay = unrooted_layout(bio_tree, passes=LAYOUT["passes"], min_leaves=LAYOUT["min_leaves"], log=log)
    LAYOUT["used_min_leaves"] = lay["min_leaves"] if LAYOUT["passes"] else 0
    T, P = lay["T"], lay["P"]
    leaves = [T["name"][i] for i in T["leaf_idx"]]
    if len(set(leaves)) != len(leaves):
        raise SystemExit(f"{tree}: leaf names not unique")
    df = la.read_leaf_table(tree, cfg, leaves)
    views = la.leaf_views(df, cfg)
    m08 = json.loads((MANIFESTS / f"08_msa_tree_{tree}.json").read_text(encoding="utf-8"))
    pad = STRUCT_MM * MM + STRUCT_HALO_PT + 1.0
    par = T["parent"]
    out_dir = OUT["figures"]
    out_dir.mkdir(parents=True, exist_ok=True)
    res = {"newick": rel(nwk), "n_leaves": len(leaves), "n_nodes": T["n"], "layout": {
        "daylight_passes": lay["passes"], "daylight_min_leaves": lay["min_leaves"],
        "per_pass": lay["per_pass"], "crossings_equal_angle":
        lay["crossings_equal_angle"], "crossings_final": lay["crossings_final"]}, "variants": {}}
    outputs = []
    structs = la.structure_leaves(df)
    if set(structs) - set(leaves):
        raise SystemExit(f"{tree}: structure leaves not in the tree: {set(structs) - set(leaves)}")
    skl = key_layout(font, "Solved structure", structure_key_entries(structs), None) if structs else None
    idx = {nm: i for i, nm in enumerate(T["name"]) if nm is not None}

    # ---- 1. data and key of every version (all three, so the geometry never depends on which are drawn)
    prep = {}
    for variant in VARIANTS:
        if variant in ("niche", "kingdom"):
            spec = variant_spec(variant, views, df["leaf_id"].tolist())
            bc = branch_colours(T, bio_tree, spec)
            counts = Counter(spec["leaf_cat"][lf] for lf in leaves)
            if dict(counts) != spec["counts"]:
                raise SystemExit(f"{tree} {variant}: key counts differ from the leaf table")
            entries = [{"label": k, "colour": spec["colours"][k], "n": counts[k], "swatch": "line", "lw": 2.0}
                       for k in spec["order"] if k in spec["colours"] and counts.get(k)]
            entries += [{"label": k, "colour": NEUTRAL, "n": counts[k], "swatch": "line", "lw": 1.0}
                        for k in spec["order"] if k not in spec["colours"] and counts.get(k)]
            entries.append({"label": spec["mixed_label"], "colour": NEUTRAL, "n": None, "swatch": "line", "lw": 1.0})
            if sum(e["n"] for e in entries if e["n"] is not None) != len(leaves):
                raise SystemExit("key counts do not add up to the leaves")
            prep[variant] = {"spec": spec, "bc": bc, "counts": counts,
                             "kl": key_layout(font, spec["title"], entries, len(leaves))}
        else:
            # 2026-12-02: step 14d's clusters and colours (its manifest; 14d read the same files), others neutral
            if UNIQUE:     # 2026-12-10: 14d's colour table of the clustering / minimum size (module docstring)
                colour_of, info14d = cluster_colours_table([table, MEMBER_TABLE, csv_path, nwk, UNIQUE["cl"].path])
                shown_u = {c for c, n in UNIQUE["cl"].counts.items() if n >= UNIQUE["min_size"]}
                if set(colour_of) != shown_u:
                    raise SystemExit("colour table: clusters != the clustering's clusters with >= N members")
                sm = unique_markers(mt, tree, UNIQUE["cl"], shown_u)
            else:
                colour_of, info14d = cluster_colours_14d([table, MEMBER_TABLE, csv_path, nwk])
                sm = la.struct_markers(df, mt, tree, coloured=set(colour_of))
            if set(colour_of) - set(sm["members_placed"]):
                raise SystemExit(f"step 14d colours clusters without a domain on the tree: "
                                 f"{set(colour_of) - set(sm['members_placed'])}")
            named = sorted(c for c in colour_of if sm["members_placed"].get(c))
            others = sorted(c for c in sm["members_placed"] if c not in colour_of)
            n_other = sum(sm["members_placed"][c] for c in others)
            mcheck = marker_colour_checks(colour_of, info14d, DELTA_E["f"])
            entries = [{"label": f"Cluster {c}", "colour": colour_of[c], "n": sm["members_placed"][c],
                        "swatch": "dot", "ms": MARKER_MM * MM, "mec": "#ffffff", "mew": MARKER_EDGE_PT} for c in named]
            if n_other:
                entries.append({"label": (f"{len(others)} clusters < {UNIQUE['min_size']} domains" if UNIQUE
                                          else f"{len(others)} other clusters"), "colour": OTHER_MARKER, "n": n_other,
                                "swatch": "dot", "ms": OTHER_MM * MM, "mec": "#ffffff", "mew": MARKER_EDGE_PT})
            if UNIQUE and sm["notin"]:
                entries.append({"label": "not in clustering, not marked", "colour": OTHER_MARKER,
                                "n": len(sm["notin"]), "swatch": "none"})
            if sm["collisions"]:
                entries.append({"label": "several clusters on one leaf", "colour": INK, "n": None, "swatch": "ring",
                                "ms": RING_MM * MM, "mew": RING_EDGE_PT})
            groups = {"other": [], "multiple": [], "notin": []}
            for lf, k in sm["kind"].items():
                groups.setdefault(k, []).append(idx[lf])
            if sum(e["n"] for e in entries if e["n"] is not None) != sum(sm["members_placed"].values()) +                     (len(sm["notin"]) if UNIQUE else 0):
                raise SystemExit(f"{tree} structclusters: key counts do not add up to the domains on the tree")
            prep[variant] = {"sm": sm, "named": named, "groups": groups, "colour_of": colour_of,
                             "info14d": info14d, "marker_colours": mcheck, "others": others,
                             "kl": key_layout(font, (f"Cluster (≥ {UNIQUE['min_size']} domains)"
                                                     if UNIQUE else "Structural cluster"), entries,
                                              None if UNIQUE else sum(sm["members_placed"].values()),
                                              ncol=2, count_header="domains")}
            if UNIQUE:     # the tree geometry of the lab version (same picture); this key is placed by unique_key_place
                prep[variant]["kl_geom"] = lab_struct_key(font, df, mt, tree, [table, MEMBER_TABLE, csv_path, nwk])
                # no Total row (it does not fit on A4 next to the lab tree); the 430 are in the legend text
                prep[variant]["key"] = {"title": prep[variant]["kl"]["title"], "entries": entries, "total": None}

    # ---- 2. one geometry: annotation-key slot = the largest key of the three versions (UNIQUE mode: of the lab
    # versions, so that the tree is drawn exactly as in the lab figures; the larger key is placed in draw_page_key)
    slot_w = max(p.get("kl_geom", p["kl"])["w"] for p in prep.values())
    slot_h = max(p.get("kl_geom", p["kl"])["h"] for p in prep.values())

    def blocks_fn(s, W):
        sl = scalebar_layout(font, s, W)
        b = [{"name": "key", "w": slot_w, "h": slot_h, "prefs": ["top-left", "top-right", "bottom-left",
                                                                 "bottom-right"]}]
        if skl:
            b.append({"name": "structures", "w": skl["w"], "h": skl["h"], "kl": skl,
                      "prefs": ["top-right", "bottom-right", "top-left", "bottom-left"]})
        b.append({"name": "scalebar", "w": sl["w"], "h": sl["h"], "prefs": ["bottom-left", "bottom-right",
                                                                           "top-left", "top-right"], "sl": sl})
        return b
    g = compose(P, T, width_mm, pad, blocks_fn)
    X, Y, s = g["X"], g["Y"], g["s"]
    sl = g["blocks"]["scalebar"]["sl"]

    # ---- 3. shared label placement: structure labels avoid the circles, every version's markers and the blocks
    ms_other, ms, ms_ring = OTHER_MM * MM, MARKER_MM * MM, RING_MM * MM
    groups = prep["structclusters"]["groups"]
    size_of = lambda k: ms_other if k in ("other", "notin") else (ms_ring if k == "multiple" else ms)  # noqa: E731
    marker_boxes = [(X[i], Y[i], size_of(k) / 2 + 0.5) for k, ii in groups.items() for i in ii]
    spts = [(X[idx[lf]], Y[idx[lf]], rec) for lf, rec in sorted(structs.items())]
    r_struct = (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    occ_hard = occupancy(np.zeros((0, 4)), np.array(marker_boxes + [(x, y, r_struct + 0.5) for x, y, _ in spts])
                         if (marker_boxes or spts) else np.zeros((0, 3)), g["W"], g["H"])
    for name, pos in g["placed"].items():
        b = g["blocks"][name]
        occ_hard[max(0, int(pos[2]) - 2):int(pos[2] + b["h"]) + 3, max(0, int(pos[1]) - 2):int(pos[1] + b["w"]) + 3] = True
    segs = np.column_stack([X[par[1:]], Y[par[1:]], X[1:], Y[1:]])
    occ_soft = occupancy(segs, np.zeros((0, 3)), g["W"], g["H"])
    centre = (float(np.mean(X)), float(np.mean(Y)))
    s_items = [{"text": rec["short"], "pts": [(x, y)], "r": r_struct, "kind": "structure", "box": True,
                "leader_after": 2.0} for x, y, rec in spts]
    s_labels = place_labels(s_items, occ_hard, occ_soft, font, g["W"], g["H"], g["M"], centre, LABEL_PT)
    c_items = []
    for c in prep["structclusters"]["named"]:
        ids = sorted(groups.get(c, []))
        if not ids:
            continue
        pts = np.column_stack([X[ids], Y[ids]])
        for grp in group_points(pts, GROUP_MM * MM):
            c_items.append({"text": str(c), "pts": [tuple(p) for p in pts[grp]], "r": ms / 2, "kind": "cluster"})
    for i in sorted(groups["multiple"]):
        cs = prep["structclusters"]["sm"]["leaf_clusters"][T["name"][i]]
        c_items.append({"text": "/".join(str(c) for c in sorted(cs)), "pts": [(X[i], Y[i])], "r": ms_ring / 2,
                        "kind": "multiple"})
    c_labels = place_labels(c_items, occ_hard, occ_soft, font, g["W"], g["H"], g["M"], centre, LABEL_PT)
    geometry = {"page_mm": [round(g["W"] / MM, 3), round(g["H"] / MM, 3)], "rotation_deg": g["rot"]["deg"],
                "height_limited": g["rot"]["height_limited"], "mm_per_subst": s / MM, "pt_per_subst": s,
                "scalebar": sl["label"], "scalebar_mm": sl["length_pt"] / MM,
                "slots_pt": {k: [round(v[1], 3), round(v[2], 3), round(g["blocks"][k]["w"], 3),
                                 round(g["blocks"][k]["h"], 3), v[0]] for k, v in g["placed"].items()},
                # 2026-12-10 cleanup: the key that sized the slot (UNIQUE mode: the lab key, kl_geom; was kl)
                "key_slot_from": {v: [round(p.get("kl_geom", p["kl"])["w"], 2), round(p.get("kl_geom", p["kl"])["h"], 2)]
                                  for v, p in prep.items()},
                "page_transform": {"note": "X = (Qx - min Qx) * pt_per_subst + x_shift_pt; Y = (max Qy - Qy) * "
                                           "pt_per_subst + y_shift_pt; Q = equal-angle layout rotated by rotation_deg",
                                   "x_shift_pt": g["x_shift"], "y_shift_pt": g["y_shift"]},
                "leaf_xy_sha256": coords_sha(X[T["leaf_idx"]], Y[T["leaf_idx"]]),
                "structure_labels_sha256": coords_sha(np.array([lb["lx"] for lb in s_labels]),
                                                      np.array([lb["ly"] for lb in s_labels]))}
    res["geometry"] = geometry
    log.info("%s geometry: page %s mm, rotation %.1f, %.3f mm/subst, slots %s", tree, geometry["page_mm"],
             geometry["rotation_deg"], geometry["mm_per_subst"], {k: v[4] for k, v in geometry["slots_pt"].items()})

    # ---- 4. draw every requested version in that frame
    drawn_geo, svg_shared = {}, {}
    for variant in variants:
        sfx = UNIQUE["suffix"] if UNIQUE and variant == "structclusters" else ""
        out = {ext: out_dir / f"unrooted_{variant}_{tree}{sfx}.{ext}" for ext in ("svg", "png")}
        out_legend = out_dir / f"unrooted_{variant}_{tree}{sfx}_legend.txt"
        kl = prep[variant]["kl"]
        key_xy, H_page = (g["placed"]["key"][1], g["placed"]["key"][2]), g["H"]
        if UNIQUE and variant == "structclusters":
            kp = unique_key_place(g, font, prep[variant]["key"], segs,
                                  marker_boxes + [(x, y, r_struct + 0.5) for x, y, _ in spts], s_labels + c_labels)
            kl, key_xy, H_page = kp["kl"], kp["xy"], kp["H"]
            log.info("UNIQUE key: %d columns at %s pt, page height %.1f mm (candidates %s)", kp["ncol"],
                     tuple(round(v, 1) for v in key_xy), H_page / MM, kp["candidates"])
        fig, ax = new_page(g["W"], H_page)
        drawn_nodes, stats, svg_expect = [], {}, Counter()
        expected_text = key_texts(kl) + (key_texts(skl) if skl else []) + [sl["label"]]
        labels = list(s_labels)
        extra_labels = []
        if variant in ("niche", "kingdom"):
            spec, bc, counts = prep[variant]["spec"], prep[variant]["bc"], prep[variant]["counts"]
            cats = np.array([c if c is not None else "" for c in bc["node_cat"]], dtype=object)
            nodes = np.arange(1, T["n"])
            neutral = nodes[cats[1:] == ""]
            branch_patch(ax, X, Y, par, neutral, NEUTRAL, NEUTRAL_PT, 1)
            drawn_nodes.append(neutral)
            for k in spec["order"]:
                sel = nodes[cats[1:] == k]
                if len(sel):
                    branch_patch(ax, X, Y, par, sel, spec["colours"][k], COLOURED_PT, 2)
                    drawn_nodes.append(sel)
            stats.update({"coloured": bc["stats"], "leaves_per_category": {k: counts[k] for k in spec["order"]
                                                                           if counts.get(k)},
                          "key_counts_equal_leaf_table": True, "leaves_total": sum(counts.values()),
                          "branch_categories_sha256": branch_sha(T, bc["node_cat"])})
            legend = category_legend(variant, tree, len(leaves), spec, bc, counts, cfg, m07, m08, sl["label"], nwk,
                                     table.name)
        else:
            sm, named, colour_of = prep[variant]["sm"], prep[variant]["named"], prep[variant]["colour_of"]
            nodes = np.arange(1, T["n"])
            branch_patch(ax, X, Y, par, nodes, STRUCT_BRANCH, STRUCT_BRANCH_PT, 1)
            drawn_nodes.append(nodes)
            if groups["other"]:
                sel = np.array(sorted(groups["other"]))
                ax.scatter(X[sel], Y[sel], s=ms_other ** 2, marker="o", facecolors=OTHER_MARKER, edgecolors="#ffffff",
                           linewidths=MARKER_EDGE_PT, clip_on=False, zorder=3)
                svg_expect[OTHER_MARKER.upper()] += len(sel)
            for c in sorted(named, key=lambda c: (-len(groups.get(c, [])), c)):
                sel = np.array(sorted(groups.get(c, [])))
                if not len(sel):
                    continue
                ax.scatter(X[sel], Y[sel], s=ms ** 2, marker="o", facecolors=colour_of[c], edgecolors="#ffffff",
                           linewidths=MARKER_EDGE_PT, clip_on=False, zorder=4)
                svg_expect[colour_of[c].upper()] += len(sel)
            if groups["multiple"]:
                sel = np.array(sorted(groups["multiple"]))
                ax.scatter(X[sel], Y[sel], s=ms_ring ** 2, marker="o", facecolors="#ffffff", edgecolors=INK,
                           linewidths=RING_EDGE_PT, clip_on=False, zorder=5)
                svg_expect["#FFFFFF"] += len(sel)
            marked = sorted(i for grp in groups.values() for i in grp)
            if len(marked) != len(set(marked)) or len(marked) != len(sm["kind"]):
                raise SystemExit(f"{tree}: markers drawn {len(marked)} for {len(sm['kind'])} marked leaves")
            extra_labels = c_labels
            stats.update({"status_total": sm["status_total"], "members_placed_per_cluster":
                          dict(sorted(sm["members_placed"].items())), "leaves_with_marker": len(sm["kind"]),
                          "leaves_per_marker_kind": dict(Counter(str(k) for k in sm["kind"].values())),
                          "collisions": sm["collisions"],
                          "status_per_cluster": {str(c): dict(v) for c, v in sm["status_per_cluster"].items()},
                          "colours_from_14d": {"manifest": rel(M14D) if not UNIQUE else
                                               prep[variant]["info14d"]["manifest"],
                                               **{k: v for k, v in prep[variant]["info14d"].items()
                                                  if k not in ("pair_class", "accepted_below", "manifest")},
                                               **({"pairs_below_requirement_recorded_by_14d": sorted(
                                                   f"{a}-{b}" for a, b in prep[variant]["info14d"]["accepted_below"])}
                                                  if UNIQUE else {}),
                                               "pairs_14d_interleaved_or_near": [
                                                   f"{a}-{b} {c}" for (a, b), c in
                                                   sorted(prep[variant]["info14d"]["pair_class"].items())]},
                          "coloured_clusters": named, "colours": {str(c): colour_of[c] for c in named},
                          "other_clusters": {"n": len(prep[variant]["others"]),
                                             "domains": sum(sm["members_placed"][c] for c in prep[variant]["others"]),
                                             "marker": OTHER_MARKER},
                          "marker_colour_checks": prep[variant]["marker_colours"],
                          "cluster_labels": {"n": len([lb for lb in c_labels if lb["kind"] == "cluster"]),
                                             "per_cluster": dict(Counter(lb["text"] for lb in c_labels
                                                                         if lb["kind"] == "cluster"))}})
            if UNIQUE:
                legend = struct_legend_unique(tree, len(leaves), sm, cfg, m07, m08, sl["label"], nwk, colour_of,
                                              table.name, csv_path)
            else:
                legend = struct_legend(tree, len(leaves), sm, mt, clusters, csv_path, cfg, m07, m08, sl["label"], nwk,
                                       colour_of, table.name)
        svg_expect.update(draw_structure_circles(ax, spts))
        draw_labels(ax, labels, LABEL_PT)                 # structure labels: shared, above everything
        # cluster numbers and their leaders below the structure circles, so shared elements stay pixel-identical
        draw_labels(ax, extra_labels, LABEL_PT, weight=lambda lb: "bold" if lb["kind"] == "cluster" else "normal",
                    z=5.4)
        labels = labels + extra_labels
        expected_text += [lb["text"] for lb in labels]
        for name, pos in g["placed"].items():
            if name == "scalebar":
                bar_x = draw_scalebar(ax, pos[1], pos[2], sl)
            elif name == "structures":
                draw_key(ax, skl, pos[1], pos[2])
            else:
                draw_key(ax, kl, *key_xy)                 # this version's key, at the top-left of the shared slot
        key_entries = [e for c in kl["spec"] for e in c["entries"]]
        if skl:
            key_entries += [e for c in skl["spec"] for e in c["entries"]]
        for e in key_entries:
            if e["swatch"] in ("dot", "ring"):
                svg_expect[(e["colour"] if e["swatch"] == "dot" else "#ffffff").upper()] += 1
        allnodes = np.concatenate(drawn_nodes)
        if len(allnodes) != T["n"] - 1 or set(allnodes.tolist()) != set(range(1, T["n"])):
            raise SystemExit(f"{tree} {variant}: branches not drawn exactly once")
        bl_diff = float(np.max(np.abs(np.hypot(X[1:] - X[par[1:]], Y[1:] - Y[par[1:]]) / s - T["bl"][1:])))
        if bl_diff > BL_TOL:
            raise SystemExit(f"{tree}: drawn branch lengths differ from the Newick by {bl_diff:g}")
        if abs((bar_x[1] - bar_x[0]) / s - sl["value"]) > 1e-9:
            raise SystemExit(f"{tree}: scale bar length wrong")
        px = save_outputs(fig, out, g["W"], H_page, out["svg"].stem, STEP)
        ver = verify_outputs(out, g["W"], H_page, px, expected_text)
        got = svg_use_colours(out["svg"])
        if got != dict(svg_expect):
            raise SystemExit(f"{tree} {variant}: SVG markers per colour {got} != expected {dict(svg_expect)}")
        ver["svg_markers_per_colour"] = got
        shared_texts = [lb["text"] for lb in s_labels]
        if skl:
            shared_texts += [skl["title"]] + [e["label"] for c in skl["spec"] for e in c["entries"]]
        svg_shared[variant] = svg_shared_elements(out["svg"], {r["colour"].upper() for r in structs.values()},
                                                  shared_texts, sl["label"])
        legend = legend.rstrip("\n") + "\n\n" + structure_sentence(structs, table.name) + "\n"
        out_legend.write_text(legend, encoding="utf-8")
        drawn_geo[variant] = {"page_pt": (g["W"], H_page), "rotation": g["rot"]["deg"], "scale": s,
                              "leaf_xy": coords_sha(X[T["leaf_idx"]], Y[T["leaf_idx"]]),
                              "structure_labels": coords_sha(np.array([lb["lx"] for lb in s_labels]),
                                                             np.array([lb["ly"] for lb in s_labels])),
                              "slots": {k: tuple(v[1:]) for k, v in g["placed"].items()},
                              "svg_page_pt": (round(ver["svg_width_pt"], 3), round(ver["svg_height_pt"], 3)),
                              "png_px": (ver["png_width_px"], ver["png_height_px"])}
        crowd = crowded_fraction(np.column_stack([X[T["leaf_idx"]], Y[T["leaf_idx"]]]), CROWD_MM * MM)
        stats.update({"page_mm": geometry["page_mm"], "rotation_deg": geometry["rotation_deg"],
                      "height_limited": geometry["height_limited"], "mm_per_subst": geometry["mm_per_subst"],
                      "placement": {k: v[0] for k, v in g["placed"].items()}, "scalebar": sl["label"],
                      "scalebar_mm": sl["length_pt"] / MM, "branches_drawn": int(len(allnodes)),
                      "leaves": len(leaves), "branch_length_max_abs_diff": bl_diff,
                      "structure_circles": dict(Counter(r["status"] for r in structs.values())),
                      "labels": len(labels), "labels_with_leader": sum(lb["leader"] for lb in labels),
                      f"tips_with_another_tip_within_{CROWD_MM}mm": round(crowd, 4), "verification": ver})
        res["variants"][variant] = stats
        outputs += [*out.values(), out_legend]
        log.info("%s %s: page %.1f x %.1f mm; %s", tree, variant, g["W"] / MM, g["H"] / MM,
                 {k: stats[k] for k in ("coloured", "leaves_per_category", "status_total", "collisions",
                                        "itol_tree_colors_check") if k in stats})

    # ---- 5. the versions are the same picture: compare what was drawn and what was written
    # 2026-12-10 cleanup: in UNIQUE mode the structclusters page may be extended downwards for its larger key
    # (unique_key_place); its page size is then not compared with niche / kingdom (the tree, its position and every
    # shared element are: y is measured from the top of the page)
    page_keys = ("page_pt", "svg_page_pt", "png_px")
    same = {}
    for k in ("page_pt", "rotation", "scale", "leaf_xy", "structure_labels", "slots", "svg_page_pt", "png_px"):
        ds = [d for v, d in drawn_geo.items() if not (UNIQUE and v == "structclusters" and k in page_keys)]
        same[k] = all(d[k] == ds[0][k] for d in ds) if ds else True
    sref = next(iter(svg_shared.values()))
    same["svg_structure_circles_xy"] = all(v["circles"] == sref["circles"] for v in svg_shared.values())
    same["svg_structure_labels_and_scalebar_xy"] = all(v["texts"] == sref["texts"] for v in svg_shared.values())
    res["identity_checks"] = {"versions_compared": list(drawn_geo), **same}
    if not all(same.values()):
        raise SystemExit(f"{tree}: versions differ in shared geometry: {same}")
    log.info("%s: identical across %s: %s", tree, list(drawn_geo), same)
    res["structures"] = {lf: {k: r[k] for k in ("status", "colour", "short")} for lf, r in sorted(structs.items())}
    res["outputs"] = outputs
    res["inputs"] = [nwk, tdir / "leaf_map.tsv", table, MEMBER_TABLE, MANIFESTS / f"08_msa_tree_{tree}.json"]
    return res


def coords_sha(x: np.ndarray, y: np.ndarray) -> str:
    """Checksum of coordinates (pt, rounded to 1e-6 pt) -- equal checksums = the same positions."""
    import hashlib
    a = np.round(np.column_stack([np.asarray(x, float), np.asarray(y, float)]), 6)
    return hashlib.sha256(a.tobytes()).hexdigest()


def svg_shared_elements(path: Path, struct_fills: set, texts: list[str], bar_label: str) -> dict:
    """Positions in the written SVG of the structure circles (<use> with a structure fill or the white halo) and of
    the structure-label / structure-key / scale-bar texts; identical between the versions of a tree."""
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    circles = []
    for u in root.iter(f"{SVG_NS}use"):
        m = re.search(r"fill:\s*(#[0-9a-fA-F]{6})", u.get("style") or "")
        fill = m.group(1).upper() if m else "#000000"
        if fill in struct_fills:
            circles.append((fill, u.get("x"), u.get("y")))
    want = set(texts) | {bar_label}
    tx = sorted(("".join(t.itertext()), t.get("x"), t.get("y")) for t in root.iter(f"{SVG_NS}text")
                if "".join(t.itertext()) in want)
    return {"circles": sorted(circles), "texts": tx}


# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tree", nargs="+", choices=TREES, default=TREES)
    ap.add_argument("--variant", nargs="+", choices=VARIANTS, default=VARIANTS)
    ap.add_argument("--daylight-passes", type=int, default=DAYLIGHT_PASSES)
    ap.add_argument("--daylight-min-leaves", default="auto",
                    help="'auto' = max(50, 1%% of the leaves) in every subtree around a node; 0 = every node")
    ap.add_argument("--test-dir", default=None, help="write figures and the member table there; no manifest")
    ap.add_argument("--clustering", choices=list(clustering_labels(load_config())), default=DEFAULT_CLUSTERING,
                    help=f"2026-12-10: structural clustering of the markers (default {DEFAULT_CLUSTERING} since the "
                         f"2026-12-10 cleanup; '{LAB_KEY}' = the lab list's figure)")
    ap.add_argument("--min-cluster-size", type=int, default=None,
                    help=f"2026-12-10: markers in their own colour for every cluster with >= N members (step 14d's "
                         f"colour table; default {DEFAULT_MIN_CLUSTER_SIZE} for a clustering other than lab)")
    args = ap.parse_args()
    unique = args.clustering != LAB_KEY or args.min_cluster_size is not None
    n_min = (args.min_cluster_size if args.min_cluster_size is not None else DEFAULT_MIN_CLUSTER_SIZE) if unique \
        else None
    # 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py): the DEFAULT run (first_seq, >= 4) draws niche, kingdom
    # and the structclusters version and writes the manifest 14b_unrooted_trees_<tree>.json; any other choice (the lab
    # list, another clustering or size) draws only the structclusters version, manifest suffix _lab / _<key>_ge<N>, so
    # that every figure has exactly one manifest
    default_run = unique and args.clustering == DEFAULT_CLUSTERING and n_min == DEFAULT_MIN_CLUSTER_SIZE
    if not default_run and set(args.variant) != {"structclusters"}:
        if args.variant != VARIANTS:
            raise SystemExit("--clustering / --min-cluster-size other than the default draw only the structclusters "
                             "version (niche / kingdom belong to the default run)")
        args.variant = ["structclusters"]
    MANIFEST_SUFFIX["s"] = "" if default_run else (f"_{args.clustering}_ge{n_min}" if unique else f"_{LAB_KEY}")
    if unique:
        sfx = f"_{args.clustering}_ge{n_min}"
        UNIQUE.update({"key": args.clustering, "min_size": n_min, "suffix": sfx,
                       "cl": load_clustering(args.clustering, load_config()),
                       "table": Path(str(COLOUR_TABLE).format(key=args.clustering, n=n_min)),
                       "manifest": MANIFESTS / f"14d_annotated_tree_circular{sfx}.json"})
    LAYOUT.update({"passes": args.daylight_passes, "min_leaves": args.daylight_min_leaves})
    if args.test_dir:
        OUT["figures"] = Path(args.test_dir) / "figures"
    cfg = load_config()
    csv_path = ROOT / cfg["inputs"]["structure_clusters"]
    DELTA_E["f"] = _delta_e()          # before setup_matplotlib (pyCirclize changes savefig rcParams on import)
    font = Font(log)
    rc = setup_matplotlib(font, STEP)
    m07 = json.loads((MANIFESTS / "07_funnel_filter.json").read_text(encoding="utf-8"))
    clusters = load_cluster_list(csv_path, cfg).clusters   # 2026-12-02: one row per protein (upi, Cluster_ID)
    mt = read_csv_table(MEMBER_TABLE)                      # step 09 (one row per cut domain)
    if sorted(mt["member"]) != sorted(m for c in clusters for m in c["members"]):
        raise SystemExit(f"{rel(MEMBER_TABLE)} does not match {rel(csv_path)}: re-run step 09")
    log.info("structural clusters: %s, %d clusters, %d members; match basis %s (member table of step 09)",
             rel(csv_path), len(clusters), len(mt), dict(Counter(mt["match_basis"])))
    for tree in args.tree:
        res = run_tree(tree, args.variant, cfg, font, rc, mt, clusters, csv_path, m07)
        params = {"tree": tree, "variants": args.variant, "width_mm": float(cfg["figures"]["supp_width_mm"]),
                  "page_max_height_mm": PAGE_MAX_H_MM, "margin_mm": MARGIN_MM, "dpi": DPI,
                  "daylight_passes": LAYOUT["passes"], "daylight_min_leaves": LAYOUT["min_leaves"],
                  "branch_pt": {"neutral": NEUTRAL_PT, "coloured": COLOURED_PT,
                                                                    "structclusters": STRUCT_BRANCH_PT},
                  "colours": {"neutral": NEUTRAL, "struct_branches": STRUCT_BRANCH,
                              "struct_coloured": "step 14d's coloured clusters and colours, read from "
                                                 f"{rel(M14D)} (stats.structural_clusters.colour_assignment.colours; "
                                                 "since 2026-12-02, was the lab's tab20 for clusters 1-15)",
                              "struct_other": OTHER_MARKER,
                              "marker_floors": {"far_and_neutral": [MIN_DE_NORMAL, MIN_DE_CVD],
                                                "interleaved_near": "step 14d's recorded requirement"}},
                  "marker_mm": {"named": MARKER_MM, "other": OTHER_MM, "ring": RING_MM}, "label_pt": LABEL_PT,
                  "label_group_mm": GROUP_MM, "structure_clusters_csv": rel(csv_path), "font_family_used": font.family,
                  **rc, "software": {"matplotlib": matplotlib.__version__, "biopython": Bio.__version__,
                                     "numpy": np.__version__, "pandas": pd.__version__,
                                     "fonttools": fontTools.version}}
        inputs = res.pop("inputs") + [CONFIG_PATH, MANIFESTS / "07_funnel_filter.json"]
        if "structclusters" in args.variant:
            # UNIQUE mode also reads M14D (lab_struct_key: the lab key sizes the shared key slot; added 2026-12-10)
            inputs += [csv_path] + ([UNIQUE["cl"].path, UNIQUE["table"], UNIQUE["manifest"], M14D] if UNIQUE
                                    else [M14D])
        if UNIQUE:
            params.update({"clustering": UNIQUE["key"], "min_cluster_size": UNIQUE["min_size"],
                           "clustering_file": rel(UNIQUE["cl"].path), "colour_table": rel(UNIQUE["table"])})
            params["colours"] = {**params["colours"], "struct_coloured": f"step 14d's colour table {rel(UNIQUE['table'])}",
                                 "notin_marker": "none (key text row only)"}
        outputs = res.pop("outputs")
        if args.test_dir:
            continue
        write_step_manifest(f"{STEP}_{tree}{MANIFEST_SUFFIX['s']}", params=params, inputs=inputs, outputs=outputs,
                            stats=res,
                            notes=["Branch colouring: lib.leaf_annotations.junction_branch_categories (the rule of the "
                                   "former iTOL TREE_COLORS files); annotations from the step-09 leaf table (no iTOL "
                                   "files since 2026-11-24).",
                                   "SVG + PNG only (no PDF since 2026-11-24).",
                                   "Structural-cluster list read from config inputs.structure_clusters (read only) by "
                                   "lib.cluster_list.load_cluster_list; since 2026-12-02 "
                                   "input/archellins_280plus_table_filtered.xlsx (one row per protein).",
                                   "2026-12-02: structural-cluster markers in step 14d's colours (its coloured clusters; "
                                   "the others one neutral marker); the lab's tab20 colours retired (USER 2026-11-29 "
                                   "rejected tab20 light/dark pairs)."])


if __name__ == "__main__":
    main()
