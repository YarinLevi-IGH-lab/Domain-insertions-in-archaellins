"""Step 14d: circular archaellin tree with kingdom, niche, the three motility tracks and structural-cluster branch colours.

USER 2026-11-29: "I want a circular tree with these annotations: kingdom, niche, the 3 motility factors (green/red/white),
and structural cluster" (with the new Foldseek cluster file input/clusters_with_ids_updated.xlsx, config
inputs.structure_clusters); then, same day: "the branch colors in the circular tree should use the structural domain
coloring, every 2 nodes that meet with the same color, color their parent branch until 2 nodes of 2 different colors
meet. we can skip the outer ring annotation for the structural nodes". Then (same day): "leaves without domain do stop
the color. only nodes with the same color (or lack of) continue the branch color" -> STRICT rule (below); "there are
multiple cluster colors that look very similar ... this might suggest the same domain is on 2 different part of the
tree" -> new cluster palette, cluster-number labels; "it's better the clusters that are close to eachother on the tree
will have the closer the color" -> colours assigned by tree position (below). The supplementary figure of step 14
(SuppFig_archaellin_tree_circular: phylum ring + motility tracks) is kept.

The SAME picture as step 14 (USER 2026-11-23: all figures of one tree have the same rotation, scale and tree position;
only annotation colours differ): the drawing pieces are step 14's own functions (init_tree, add_motility_tracks,
add_ring, place_circle, add_structures, draw_track_labels, track_slivers, check_drawing, png_track_check; module loaded
from scripts/14_supp_archaellin_tree_circular.py), the page width and outer ring radius (step 14 R_OUTER) are the same,
and the layout fingerprint (leaf order around the circle, every drawn branch vertex, radius limits, pt per radius unit,
circle centre) must equal the one in step 14's manifest (checked; re-run step 14 first after any change there).

Rings, outer -> inner (radius units; the tree ends at 84):
  kingdom  94.4-97.0   NCBI Taxonomy kingdom (lib.leaf_annotations.leaf_views 'kingdom'; colours lib.tree_helpers)
  niche    91.0-93.6   ecological niche (leaf_views 'niche')
  FlaH / tandem / Che  88.7-90.0 / 86.85-88.15 / 85.0-86.3   step 14's motility tracks, unchanged (same radii, states and
           rule -- step 11's window rule for all three since 2026-11-29 --, colours: present #00C800, absent #C60000,
           not assessable = nothing drawn inside a #CCCCCC hairline frame)
Order and gaps: the motility tracks stay next to the tree exactly as in step 14; the kingdom colours are only dE 12.6
(normal vision) from the absent red, below the validator floor 15, so the niche ring sits next to the tracks and the
kingdom ring outermost. Since 2026-11-29 the niche colours (lib.tree_helpers.NICHE_COLOURS) were chosen so that no
ring is confusable with its neighbour: every niche colour >= MIN_DE_NORMAL (normal) and >= MIN_DE_CVD (protan, deutan)
from every kingdom colour and from the track green and red (checked here, niche_ring_checks; and step 14's
track_colour_checks against the adjacent ring). The 0.8-unit gap between niche and kingdom (first chosen because the
former Halophile and Methanobacteriati were both blue, dE 4.6) is kept. Every ring is named in the ring opening.

Branch colours (STRICT rule, USER 2026-11-29 "leaves without domain do stop the color"): lib.leaf_annotations.
junction_branch_categories (the niche/kingdom rule) on the tree as drawn (the midpoint-rooted Newick, as pyCirclize
draws it, so 'below' = the clade drawn outside a branch). Leaf categories: the leaf's structural cluster number (leaf
table column structural_clusters, step 09), 'no cluster' (no cut domain) or 'several clusters'; the last two are never
coloured and block. A branch is coloured only if every leaf below it carries the same cluster (decided on cluster
numbers, never on display colours). A cluster can therefore appear in several separate places (maximal single-cluster
clades or single leaves), wherever leaves without a domain lie between its members.
Which clusters are coloured and with which colour (USER 2026-11-29 "as the color pallet is limited, it's better the
clusters that are close to eachother on the tree will have the closer the color ... closer in the tree so the focus is
on both and we can tell the difference"): candidate palette lib.leaf_annotations.STRUCT_CLUSTER_COLOURS (9 hue
families x 2 shades). Clusters are ranked by domains on tree leaves (ties: cluster number); the N_COLOURED_MAX largest
are candidates. Places of a cluster = the angular ranges of its maximal coloured nodes on the drawn circle. Pair
classes (team-lead rule after USER 2026-11-29 on clusters 2 and 4, whose branches interleave: "seem like the same
cluster. this is too close of a color and distance on the tree"; it replaced the same day's close/far rule, close =
Hausdorff <= 15 deg with dE >= 8 / CVD >= 4):
  INTERLEAVED  the shortest arcs covering the two clusters' places overlap on the circle (wrap-around at 0/360 deg
               handled), or the smallest gap between a place of one and a place of the other is < INTERLEAVE_GAP_DEG:
               a different hue family, normal dE >= 20, CVD dE >= 8; their separation is maximised first;
  NEAR         not interleaved and the Hausdorff distance of the places (the largest angular gap from any place of one
               to the nearest place of the other, both ways) <= CLOSE_DEG (15 deg = 23 mm of arc at the leaf tips,
               about 3 deg of visual angle at reading distance): neighbours side by side, may share a hue family,
               normal dE >= 12, CVD dE >= 6;
  FAR          otherwise: a different hue family, normal dE >= 15, CVD dE >= 8 (dataviz validator maths).
Branch and bound, for N = N_COLOURED_MAX down: stage 1 finds an assignment meeting every requirement with the worst
interleaved-pair score maximised; stage 2 maximises the worst score over all pairs with the interleaved pairs held at
that optimum. N = the largest number of clusters for which every pair meets its requirement. The other clusters are not coloured (neutral branches)
and still block: one shared colour for them would again suggest one domain in several places. Every coloured place is
labelled with its cluster number (one label per group of places of one cluster closer than GROUP_MM; white-boxed,
placed clear of the structure circles and labels, inside the tracks); the key gives per coloured cluster its domains on
tree leaves (its number of places is in the manifest only; USER 2026-11-29 dropped the 'places' column): "N of M"
(on the tree of in the list) while some members of the list are not leaves (2026-11-30), plain counts and one note row
"All <n> members of the list are on the tree" when every member is a leaf (2026-12-02, the new list). Coloured
branches are drawn thicker (BRANCH_COLOURED_PT) and on top (zorder);
neutral: step 14's colour and width. The same rule on the basal-trifurcation rooting of the unrooted FastTree Newick
(the rooting of the 14b/14c branch rule) is computed too; the branches whose colour differs are counted in the manifest.

Checks (the script stops if one fails): everything step 14 checks for its rings, tracks, scale and files (leaves once
in the ring order; ring rectangles per colour = leaf-table counts = keys; track states = step 11's table; PNG slivers);
the layout fingerprint equals step 14's; niche colours vs kingdom and track colours (niche_ring_checks); the structural
clusters of the leaf table equal step 09's member table (lib.leaf_annotations.struct_markers) and the key counts; the
branch rule, re-derived independently from the categories of all leaves below every node (coloured iff all leaves
below carry one coloured cluster); every leaf of a coloured cluster is coloured; every pair of coloured clusters meets
its colour requirement; the drawn branch lines per colour and width = 2 x the coloured nodes per colour (one arc + one
radial line each); every coloured place has a label; the key's domains = the leaf table's.

Other clusterings, one colour per cluster (added 2026-12-10; USER: "I need the trees that show the clusters to use the
MMS->foldseek clustering with a cutoff of >=4 domains per cluster in an svg format ... I want a pie chart of these
clusters using the same colors as the tree annotations"). Options --clustering KEY (lib.cluster_list.clustering_labels:
lab = the default until the 2026-12-10 cleanup; first_seq = MMseqs2 -> Foldseek, first_foldseek = Foldseek -> MMseqs2) and
--min-cluster-size N (default DEFAULT_MIN_CLUSTER_SIZE = 4 for an alternative clustering; with the lab list only if
given). With --clustering lab and no size (the default until 2026-12-10) it runs as before (lab list, at most N_COLOURED_MAX clusters, colours
re-used by the solver from STRUCT_CLUSTER_COLOURS). Otherwise, incl. the default first_seq >= 4 (UNIQUE mode):
  leaves     each member of the clustering -> its leaf through step 09's member table (as step 14c does for its
             structclusters_<key> views; one member per leaf, checked); leaves with a cut domain of the lab list that is
             NOT in the clustering get the category NOT_IN (never coloured, blocks like 'no cluster'); clusters below N
             keep their numbers as categories (not coloured, block other clusters);
  shown      every cluster with >= N members in the clustering file (n_members; the count of step 14c's 'Clusters with
             >= N domains' filter; all members are tree leaves), ALL coloured, each with its OWN colour (no re-use: the
             pie of step 14g and the nt-vs-aa plot use the colours one-to-one);
  palette    lib.leaf_annotations.STRUCT_CLUSTER_COLOURS_UNIQUE (26 colours; scripts/cluster_palette_search_20261210.py);
             hue family = OKLCH hues closer than STRUCT_UNIQUE_HUE_FAMILY_DEG;
  solver     the same pair classes and requirements (REQ), the same branch and bound (bnb_maximin, deterministic budget),
             N fixed = the number of shown clusters: stage 1 maximises the worst interleaved-pair score, stage 2 the worst
             near-pair score (interleaved held at min(optimum, 1)), stage 3 the worst score over all pairs (both held).
             Interleaved pairs must differ in hue family; far pairs MAY share a hue family here (23 colours from 26
             cannot all differ by >= 25 deg of hue; their dE requirement still counts); if a requirement cannot be met,
             the best assignment is kept and every pair below its requirement is listed (manifest, colour table, log);
             no cluster is dropped;
  outputs    <BASENAME>_<key>_ge<N>.{svg,png}, _legend.txt; manifest 14d_annotated_tree_circular_<key>_ge<N>.json; the
             colour table results/tables/structural_cluster_colours_<key>_ge<N>.csv (THE colour source of step 14b's
             markers, step 14g's pie and the nt-vs-aa plot; columns in docs/RESULT_TABLES.md).

Input:  results/tree/archaellin/archaellins_full.midpoint.nwk (drawn) and archaellins_full.nwk, leaf_map.tsv;
        results/tables/tree_leaf_annotations.csv and structural_cluster_members_on_trees.csv (step 09); config
        inputs.structure_clusters (file name, date, sha256 in the legend; read by the shared loader
        lib.cluster_list.load_cluster_list; USER 2026-12-02 input/archellins_280plus_table_filtered.xlsx, one row per
        protein, 96 clusters, 430 members: 'in cluster' = the list's rows per cluster, the old file's Count column is
        gone); the inputs of step 14 (motility tracks,
        legend paragraphs); results/manifests/14_supp_archaellin_tree_circular.json (layout fingerprint)
Output (default run since 2026-12-10): results/figures/Fig_archaellin_tree_circular_annotated_first_seq_ge4.{svg,png}
        (PNG 600 dpi; no PDF), _legend.txt, results/tables/structural_cluster_colours_first_seq_ge4.csv;
        results/manifests/14d_annotated_tree_circular_first_seq_ge4.json.
        --clustering lab: results/figures/Fig_archaellin_tree_circular_annotated.{svg,png}, _legend.txt;
        results/manifests/14d_annotated_tree_circular.json (the lab colours read by steps 14b, 14c, 14e, 14f, 26, 27).

DEFAULTS since the 2026-12-10 cleanup (scripts/cleanup_20261210_superseded.py; USER 2026-12-10 "clean up the old files
and keep the most recent trees and plots"): --clustering first_seq --min-cluster-size 4 (were: the lab list). The lab
figure Fig_archaellin_tree_circular_annotated.* was deleted as superseded; its manifest
results/manifests/14d_annotated_tree_circular.json was KEPT because it is the colour / layout source of steps 14b (key
slot), 14c, 14e, 14f, 26 and 27 (it still lists the three deleted figure files; recorded in the cleanup manifest). A
re-run with --clustering lab (needed only to refresh those colours) writes the lab figure again.
"""
from __future__ import annotations

import argparse
import datetime as dt
import importlib.util
import itertools
import json
import logging
import math
import random
import sys
from collections import Counter
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pycirclize
from Bio import Phylo
from matplotlib.collections import PatchCollection
from matplotlib.colors import to_hex

sys.path.insert(0, str(Path(__file__).parent))
import lib.leaf_annotations as la  # noqa: E402
from lib.cluster_list import load_cluster_list  # noqa: E402  (2026-12-02: one loader for the cluster list)
from lib.cluster_list import LAB_KEY, clustering_labels, load_clustering  # noqa: E402  (2026-12-10: --clustering)
from lib.common import (CONFIG_PATH, INTERIM, MANIFESTS, RESULTS, ROOT, get_logger, load_config,  # noqa: E402
                        read_csv_table, sha256_file, write_step_manifest)
from lib.figure_kit import (COL_GAP_PT, INK, INK2, KEY_COL_SEP_PT, MM, PT_TEXT, ROW_PT, STRUCT_HALO_PT,  # noqa: E402
                            STRUCT_MM, SWATCH_GAP_PT, SWATCH_PT, Font, draw_key, draw_labels, draw_scalebar,
                            draw_swatch, group_points, key_layout, key_texts, occupancy, place_labels, save_outputs,
                            scalebar_layout, setup_matplotlib, structure_key_entries, structure_sentence,
                            svg_use_colours, verify_outputs)
from lib.tree_helpers import rel, tree_base  # noqa: E402

STEP = "14d_annotated_tree_circular"
log = get_logger(STEP)
S14_STEP = "14_supp_archaellin_tree_circular"
logging.getLogger(S14_STEP).addHandler(logging.NullHandler())   # step 14's module logs into this step's log
_spec = importlib.util.spec_from_file_location("step14", Path(__file__).parent / f"{S14_STEP}.py")
s14 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s14)
s14.log = log

BASENAME = "Fig_archaellin_tree_circular_annotated"
RING_NICHE_R = (91.0, 93.6)
RING_KINGDOM_R = (94.4, 97.0)
# (key, text in the ring opening, key title, radius limits), outer -> inner
CAT_RINGS = [("kingdom", "kingdom", "Kingdom (outer ring)", RING_KINGDOM_R),
             ("niche", "niche", "Niche (middle ring)", RING_NICHE_R)]
BRANCH_COLOURED_PT = 0.4                 # coloured branches (neutral: step 14 BRANCH_PT 0.12 pt)
BRANCH_COLOURED_Z = 1.5                  # above the neutral branches (pyCirclize collection, zorder 1)
KEY_LINE_PT = 1.5                        # line swatches in the branch key
KEY_GAP_PT = 12.0                        # gaps between key blocks
TOP_LARGE_CLADES = 8                     # largest coloured clades (reported)
NO_CLUSTER, SEVERAL = "no cluster", "several clusters"   # uncoloured leaf categories (they block the colour)
GREY_MIN_CVD = 6.0                       # niche Unknown / no data greys vs neighbouring rings: validator CVD floor
# Colour assignment by tree position (USER 2026-11-29; module docstring)
N_COLOURED_MAX = 15                      # at most this many clusters coloured (the largest by domains on tree leaves)
# Pair classes (team-lead rule after USER 2026-11-29 on clusters 2 and 4, "seem like the same cluster. this is too close
# of a color and distance on the tree"; replaces the close/far rule of the same day, close = Hausdorff <= 15 deg with
# normal dE >= 8 / CVD >= 4): requirements (normal dE, CVD dE = min protan, deutan; dataviz validator maths)
INTERLEAVED, NEAR, FAR = "interleaved", "near", "far"
INTERLEAVE_GAP_DEG = 2.0                 # interleaved: covering arcs overlap, or the smallest place-to-place gap < this
CLOSE_DEG = 15.0                         # near: not interleaved and Hausdorff angular separation of the places <= this
REQ = {INTERLEAVED: (20.0, 8.0),         # always a different hue family; their separation is maximised first
       NEAR: (12.0, 6.0),                # may share a hue family (neighbours, side by side but not mixed)
       FAR: (15.0, 8.0)}                 # different hue family
SAME_FAMILY_OK = {INTERLEAVED: False, NEAR: True, FAR: False}
BNB_BUDGET = 2_000_000                   # branch-and-bound nodes per search (deterministic; reported; 2026-11-29: every
                                         # larger N proven infeasible within it, about 30 s)
GROUP_MM = 10.0                          # places of one cluster closer than this share one number label (as 14b)
CLUSTER_LABEL_PT = 6.5                   # cluster-number labels (bold, ink, white box)
# UNIQUE mode (2026-12-10; module docstring): another clustering and / or a minimum cluster size, one colour per cluster
NOT_IN = "not in clustering"             # leaf with a cut domain of the lab list that the clustering does not contain
DEFAULT_MIN_CLUSTER_SIZE = 4             # USER 2026-12-10 "a cutoff of >=4 domains per cluster"
DEFAULT_CLUSTERING = "first_seq"          # 2026-12-10 cleanup: the default (was LAB_KEY); the lab list via --clustering lab
SAME_FAMILY_OK_UNIQUE = {INTERLEAVED: False, NEAR: True, FAR: True}   # far pairs may share a hue family (docstring)
COLOUR_TABLE = RESULTS / "tables" / "structural_cluster_colours_{key}_ge{n}.csv"


# --------------------------------------------------------------------------- #
# Structural clusters on the leaves, the strict branch rule and the places of each cluster
# --------------------------------------------------------------------------- #
def leaf_clusters(df: pd.DataFrame) -> dict:
    """{leaf: cluster number} from the leaf table column structural_clusters; a leaf with several clusters -> SEVERAL."""
    out = {}
    for lf, cs in zip(df["leaf_id"], df["structural_clusters"]):
        if cs:
            ids = [int(c) for c in cs.split(";")]
            out[lf] = ids[0] if len(ids) == 1 else SEVERAL
    return out


def strict_categories(tree, lc: dict, leaves: list[str]) -> dict:
    """lib.leaf_annotations.junction_branch_categories with every cluster as a category and NO_CLUSTER / SEVERAL as
    uncoloured categories: {id(clade): cluster or None} for the branch into each clade (all clusters, before the
    choice of the coloured ones). NOT_IN (UNIQUE mode: a cut domain the clustering does not contain) is uncoloured
    too; it never occurs with the lab list."""
    cat = {lf: lc.get(lf, NO_CLUSTER) for lf in leaves}
    out, _ = la.junction_branch_categories(tree, cat, {NO_CLUSTER, SEVERAL, NOT_IN}, missing=NO_CLUSTER)
    return out


def cluster_places(tree, out_all: dict, order: list[str]) -> dict:
    """{cluster: [place]} with place = a maximal single-cluster node (its parent is not of that cluster, or the root):
    {node, i0, i1 (ring-order leaf range, end exclusive), deg0, deg1 (angle from the start of the circle), leaves}."""
    pos = {lf: i for i, lf in enumerate(order)}
    step = (s14.END_DEG - s14.START_DEG) / len(order)
    parent = {id(c): p for p in tree.find_clades() for c in p.clades}
    places = {}
    for n in tree.find_clades():
        c, p = out_all[id(n)], parent.get(id(n))
        if c is None or (p is not None and out_all[id(p)] is not None):
            continue
        ii = [pos[t.name] for t in n.get_terminals()]
        if max(ii) - min(ii) + 1 != len(ii):
            raise SystemExit(f"clade {n.name}: its leaves are not contiguous in the ring order")
        places.setdefault(c, []).append({"node": n, "i0": min(ii), "i1": max(ii) + 1, "deg0": min(ii) * step,
                                         "deg1": (max(ii) + 1) * step, "leaves": len(ii)})
    return {c: sorted(v, key=lambda d: d["i0"]) for c, v in places.items()}


def angular_gap(a: dict, b: dict) -> float:
    """Angular gap (deg) between two places on the circle (0 if they overlap)."""
    if a["deg0"] < b["deg1"] and b["deg0"] < a["deg1"]:
        return 0.0
    return min((b["deg0"] - a["deg1"]) % 360, (a["deg0"] - b["deg1"]) % 360)


def separation(pa: list, pb: list) -> float:
    """Hausdorff distance of two clusters' places: max over the places of each of the gap to the nearest place of the
    other (both ways). Small only if wherever one cluster appears, the other is nearby."""
    return max(max(min(angular_gap(a, b) for b in pb) for a in pa), max(min(angular_gap(a, b) for a in pa) for b in pb))


def hull(pl: list) -> tuple[float, float]:
    """The shortest arc of the circle covering all places of a cluster: (start deg, length deg), i.e. the circle minus
    the largest gap between consecutive places (wrap-around at 0/360 deg handled)."""
    p = sorted(pl, key=lambda d: d["deg0"])
    gaps = [((p[(k + 1) % len(p)]["deg0"] - p[k]["deg1"]) % 360, k) for k in range(len(p))]
    if len(p) == 1:
        return p[0]["deg0"], p[0]["deg1"] - p[0]["deg0"]
    g, k = max(gaps)
    start = p[(k + 1) % len(p)]["deg0"]
    return start % 360, 360 - g


def arcs_overlap(a: tuple, b: tuple) -> bool:
    """Two arcs (start, length) share a point (circle)."""
    return (b[0] - a[0]) % 360 <= a[1] + 1e-9 or (a[0] - b[0]) % 360 <= b[1] + 1e-9


def pair_relation(pa: list, pb: list) -> dict:
    """INTERLEAVED (USER 2026-11-29 on clusters 2 and 4: "seem like the same cluster. this is too close of a color and
    distance on the tree"): the arcs covering the two clusters' places overlap, or the smallest gap between a place
    of one and a place of the other is < INTERLEAVE_GAP_DEG; NEAR: not interleaved and Hausdorff <= CLOSE_DEG; FAR:
    otherwise."""
    gap = min(angular_gap(a, b) for a in pa for b in pb)
    hd = separation(pa, pb)
    overlap = arcs_overlap(hull(pa), hull(pb))
    cls = INTERLEAVED if overlap or gap < INTERLEAVE_GAP_DEG else (NEAR if hd <= CLOSE_DEG else FAR)
    return {"class": cls, "gap_deg": gap, "hausdorff_deg": hd, "hulls_overlap": overlap}


def branch_rule(tree, lc: dict, out_all: dict, coloured: set) -> dict:
    """Final branch categories (only the coloured clusters), the independent rule check and per-cluster statistics."""
    out = {k: (v if v in coloured else None) for k, v in out_all.items()}
    parent = {id(c): p for p in tree.find_clades() for c in p.clades}
    below, n_term = {}, {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            below[id(node)] = {lc.get(node.name, NO_CLUSTER)}
            n_term[id(node)] = 1
        else:
            below[id(node)] = set().union(*(below[id(k)] for k in node.clades))
            n_term[id(node)] = sum(n_term[id(k)] for k in node.clades)
    bad = []
    for node in tree.find_clades():
        b = below[id(node)]
        exp = next(iter(b)) if len(b) == 1 and next(iter(b)) in coloured else None
        if out[id(node)] != exp:
            bad.append(f"{node.name}: drawn {out[id(node)]}, categories below {sorted(map(str, b))[:4]}")
        if node.is_terminal() and lc.get(node.name) in coloured and out[id(node)] != lc[node.name]:
            bad.append(f"leaf {node.name}: cluster {lc[node.name]} not coloured")
    if bad:
        raise SystemExit(f"branch rule check failed ({len(bad)}): {bad[:5]}")
    maximal = [n for n in tree.find_clades() if out[id(n)] is not None
               and (parent.get(id(n)) is None or out[id(parent[id(n)])] is None)]
    clades = sorted(({"cluster": out[id(n)], "leaves": n_term[id(n)], "node": n.name} for n in maximal),
                    key=lambda d: (-d["leaves"], d["cluster"]))
    return {"branch": out, "maximal": maximal, "clades": clades, "n_term": n_term,
            "n_coloured_nodes": sum(1 for n in tree.find_clades() if out[id(n)] is not None),
            "leaves_coloured": sum(n_term[id(n)] for n in maximal),
            "check": {"nodes_checked": len(out), "violations": 0,
                      "rule": "coloured iff every leaf below carries one and the same coloured cluster"}}


# --------------------------------------------------------------------------- #
# Colour assignment by tree position
# --------------------------------------------------------------------------- #
def colour_pool() -> list[dict]:
    """lib.leaf_annotations.STRUCT_CLUSTER_COLOURS as [{hex, family, shade}] (main shades first)."""
    fams = list(la.STRUCT_CLUSTER_COLOURS.items())
    return [{"hex": cols[k].upper(), "family": f, "shade": "main" if k == 0 else "variant"}
            for k in (0, 1) for f, cols in fams]


def de_pair(a: str, b: str) -> tuple[float, float]:
    return s14.delta_e(a, b), min(s14.delta_e(a, b, "protan"), s14.delta_e(a, b, "deutan"))


def perfect_matching(ok: np.ndarray) -> bool:
    """True if every row (cluster) can get its own column (colour) among its True cells (Kuhn's augmenting paths):
    the all-different bound of the colour search."""
    owner = [-1] * ok.shape[1]

    def augment(r, seen):
        for c in np.flatnonzero(ok[r]):
            if not seen[c]:
                seen[c] = True
                if owner[c] < 0 or augment(owner[c], seen):
                    owner[c] = r
                    return True
        return False
    return all(augment(r, [False] * ok.shape[1]) for r in range(ok.shape[0]))


def pair_scores(pool: list[dict], same_family: np.ndarray | None = None, family_ok: dict | None = None) -> dict:
    """{class: P x P matrix of min(normal dE / required, CVD dE / required)}, 0 where the class forbids one hue family,
    -1 on the diagonal (one colour per cluster). `same_family` (P x P bool; default: the pool's family labels are
    equal) and `family_ok` (default SAME_FAMILY_OK): UNIQUE mode passes the hue relation and SAME_FAMILY_OK_UNIQUE."""
    P = len(pool)
    dn = np.zeros((P, P)); dc = np.zeros((P, P))
    for i, j in itertools.combinations(range(P), 2):
        a, b = de_pair(pool[i]["hex"], pool[j]["hex"])
        dn[i, j] = dn[j, i] = a
        dc[i, j] = dc[j, i] = b
    if same_family is None:
        fam = np.array([p["family"] for p in pool])
        same_family = fam[:, None] == fam[None, :]
    family_ok = family_ok or SAME_FAMILY_OK
    out = {}
    for cls, (rn, rc) in REQ.items():
        s = np.minimum(dn / rn, dc / rc)
        if not family_ok[cls]:
            s = np.where(same_family, 0.0, s)
        np.fill_diagonal(s, -1.0)
        out[cls] = s
    return out


def bnb_maximin(cl: list, floor: float, Sx: dict, rel_of: dict, P: int) -> tuple[float, list | None, int]:
    """Maximise the worst pair score above `floor` (branch and bound of assign_colours, module level since 2026-12-10
    so that the UNIQUE mode uses the same search): depth-first, the most constrained cluster next (fewest colours
    still above the bound), colours by score; forward checking (every unassigned cluster must keep a colour above
    the bound, given the colours assigned so far) and an all-different matching bound. Budget BNB_BUDGET nodes."""
    n = len(cl)
    cls = [[rel_of[(a, b)]["class"] if a != b else FAR for b in cl] for a in cl]
    best = {"val": floor, "assign": None}
    nodes = [0]

    def rec(M, assign, cur):
        # M[r, c]: best achievable score of cluster r with colour c, given the assignment (-1 = colour used)
        if nodes[0] >= BNB_BUDGET:
            return
        nodes[0] += 1
        todo = [r for r in range(n) if r not in assign]
        if not todo:
            best["val"], best["assign"] = cur, [assign[r] for r in range(n)]
            return
        ok = M[todo] > best["val"] + 1e-12
        if not ok.any(axis=1).all() or not perfect_matching(ok):
            return
        r = todo[int(np.argmin(ok.sum(axis=1)))]
        for c in sorted(np.flatnonzero(M[r] > best["val"] + 1e-12), key=lambda c: (-M[r, c], c)):
            s = min(cur, float(M[r, c]))
            if s <= best["val"] + 1e-12:
                break
            rows = np.stack([Sx[cls[r][k]][c] for k in range(n)])                # (n, P)
            M2 = np.minimum(M, rows)
            M2[:, c] = -1.0
            assign[r] = int(c)
            rec(M2, assign, s)
            del assign[r]
    rec(np.full((n, P), np.inf), {}, math.inf)
    return best["val"], best["assign"], nodes[0]


def assign_colours(ranked: list, rel_of: dict, pool: list[dict]) -> dict:
    """Branch and bound (module docstring) in stages, for N = N_COLOURED_MAX down to 1: (1) feasibility with the
    interleaved pairs' worst score maximised first (the other pairs only have to meet their requirement); (2) with
    the interleaved pairs held at that optimum, the worst score over all pairs maximised. Returns {n, assignment
    {cluster: pool index}, objective (worst score over all pairs), objective_interleaved, searches}."""
    P = len(pool)
    S = pair_scores(pool)
    BIG = 1e6
    # stage 1: interleaved scores as they are; the others count only when they miss their requirement
    S1 = {INTERLEAVED: S[INTERLEAVED],
          **{c: np.where(S[c] >= 1.0 - 1e-9, BIG, S[c]) for c in (NEAR, FAR)}}

    def search(cl: list, floor: float, Sx: dict) -> tuple[float, list | None, int]:
        return bnb_maximin(cl, floor, Sx, rel_of, P)

    def worst(cl, assign, classes=None):
        vals = [S[rel_of[(cl[i], cl[j])]["class"]][assign[i], assign[j]]
                for i, j in itertools.combinations(range(len(cl)), 2)
                if classes is None or rel_of[(cl[i], cl[j])]["class"] in classes]
        return min(vals) if vals else None

    searches = []
    for n in range(min(N_COLOURED_MAX, len(ranked), P), 0, -1):
        cl = ranked[:n]
        val1, assign, nodes = search(cl, 1.0 - 1e-9, S1)    # stage 1: feasible, interleaved separation maximised
        searches.append({"n_clusters": n, "feasible": assign is not None, "nodes": nodes,
                         "budget_exhausted": nodes >= BNB_BUDGET})
        if assign is None:
            continue
        t_int = worst(cl, assign, {INTERLEAVED})            # None if no interleaved pair among the n clusters
        # stage 2: interleaved pairs held at >= their optimum, worst score over all pairs maximised
        S2 = {**S, INTERLEAVED: (np.where(S[INTERLEAVED] >= t_int - 1e-9, S[INTERLEAVED], -1.0)
                                 if t_int is not None else S[INTERLEAVED])}
        val2, assign2, nodes2 = search(cl, (worst(cl, assign) or BIG) - 1e-9, S2)
        searches[-1].update({"stage2_nodes": nodes2, "stage2_budget_exhausted": nodes2 >= BNB_BUDGET})
        if assign2 is not None:
            assign = assign2
        return {"n": n, "assignment": dict(zip(cl, assign)), "objective": round(float(worst(cl, assign)), 4),
                "objective_interleaved": None if t_int is None else round(float(worst(cl, assign, {INTERLEAVED})), 4),
                "searches": searches}
    raise SystemExit("no colour assignment meets the requirements, not even for one cluster")


def colour_pool_unique() -> tuple[list[dict], np.ndarray]:
    """UNIQUE mode: lib.leaf_annotations.STRUCT_CLUSTER_COLOURS_UNIQUE as [{hex, family (OKLCH hue, deg), shade}] and
    the hue-family relation (P x P bool: hues closer than STRUCT_UNIQUE_HUE_FAMILY_DEG)."""
    pool = []
    for h in la.STRUCT_CLUSTER_COLOURS_UNIQUE:
        L, C, hue = s14.oklch(h.upper())
        pool.append({"hex": h.upper(), "family": f"hue {hue:.0f}", "shade": f"L {L:.2f} C {C:.2f}", "hue": hue})
    if len({p["hex"] for p in pool}) != len(pool):
        raise SystemExit("STRUCT_CLUSTER_COLOURS_UNIQUE: a colour twice")
    hue = np.array([p["hue"] for p in pool])
    d = np.abs((hue[:, None] - hue[None, :] + 180) % 360 - 180)
    return pool, d < la.STRUCT_UNIQUE_HUE_FAMILY_DEG


def hue_diff(a: str, b: str) -> float:
    return abs((s14.oklch(a)[2] - s14.oklch(b)[2] + 180) % 360 - 180)


def assign_colours_unique(shown: list, rel_of: dict, pool: list[dict], same_family: np.ndarray) -> dict:
    """UNIQUE mode (module docstring): every shown cluster its own colour, N fixed. Stage 1: worst interleaved-pair
    score maximised (the other pairs ignored); stage 2: worst near-pair score maximised with the interleaved pairs held
    at >= min(stage-1 optimum, 1); stage 3: worst score over all pairs maximised with both held. Each stage keeps the
    previous stage's assignment if the search finds nothing better within BNB_BUDGET. Returns the dict of
    assign_colours (n, assignment, objective, objective_interleaved, searches) + per-class worst scores."""
    P, n = len(pool), len(shown)
    if n > P:
        raise SystemExit(f"{n} clusters to colour, only {P} candidate colours (STRUCT_CLUSTER_COLOURS_UNIQUE)")
    S = pair_scores(pool, same_family, SAME_FAMILY_OK_UNIQUE)
    BIG = 1e6

    def worst(assign, classes=None):
        vals = [S[rel_of[(shown[i], shown[j])]["class"]][assign[i], assign[j]]
                for i, j in itertools.combinations(range(n), 2)
                if classes is None or rel_of[(shown[i], shown[j])]["class"] in classes]
        return min(vals) if vals else None

    def held(cls_, h):
        return np.where(S[cls_] >= h - 1e-9, BIG, -1.0) if h is not None else np.full_like(S[cls_], BIG)
    searches, assign, holds = [], None, {}
    stages = [("1 interleaved", INTERLEAVED), ("2 near", NEAR), ("3 all pairs", None)]
    for name, target in stages:
        Sx = {}
        for c in REQ:
            if target is None:                                   # stage 3: all classes, held ones masked below h
                Sx[c] = np.where(S[c] >= holds[c] - 1e-9, S[c], -1.0) if holds.get(c) is not None else S[c]
            elif c == target:
                Sx[c] = S[c]
            else:
                Sx[c] = held(c, holds.get(c)) if c in holds else np.full_like(S[c], BIG)
        if target is not None and not any(rel_of[(a, b)]["class"] == target for a, b in itertools.combinations(shown, 2)):
            holds[target] = None
            searches.append({"stage": name, "pairs": 0})
            continue
        floor = -1.0 + 1e-9
        if assign is not None:                                   # incumbent: the previous stage's assignment
            vals = [Sx[rel_of[(shown[i], shown[j])]["class"]][assign[i], assign[j]]
                    for i, j in itertools.combinations(range(n), 2)]
            floor = min(vals) - 1e-9
        val, a2, nodes = bnb_maximin(shown, floor, Sx, rel_of, P)
        searches.append({"stage": name, "nodes": nodes, "budget_exhausted": nodes >= BNB_BUDGET,
                         "improved": a2 is not None})
        if a2 is not None:
            assign = a2
        if assign is None:
            raise SystemExit(f"UNIQUE colour assignment: stage {name} found no assignment")
        if target is not None:
            t = worst(assign, {target})
            holds[target] = min(t, 1.0)
            searches[-1]["optimum"] = round(float(t), 4)
    return {"n": n, "assignment": dict(zip(shown, assign)), "objective": round(float(worst(assign)), 4),
            "objective_interleaved": (None if worst(assign, {INTERLEAVED}) is None
                                      else round(float(worst(assign, {INTERLEAVED})), 4)),
            "worst_by_class": {c: (None if worst(assign, {c}) is None else round(float(worst(assign, {c})), 4))
                               for c in REQ},
            "held": {c: (None if v is None else round(float(v), 4)) for c, v in holds.items()},
            "searches": searches}


def pair_table(coloured: list, colour_of: dict, rel_of: dict, unique: bool = False) -> list[dict]:
    """Every pair of coloured clusters: class (interleaved / near / far), gap and Hausdorff separation, dE (normal,
    worst of protan/deutan), requirement and score; stops if a pair misses its requirement. UNIQUE mode (hue
    families by hue difference, SAME_FAMILY_OK_UNIQUE): records 'meets_requirement' instead of stopping."""
    if unique:
        fam_ok = SAME_FAMILY_OK_UNIQUE
    else:
        fam = {p["hex"]: p["family"] for p in colour_pool()}
        fam_ok = SAME_FAMILY_OK
    rows = []
    for a, b in itertools.combinations(coloured, 2):
        n, c = de_pair(colour_of[a], colour_of[b])
        r = rel_of[(a, b)]
        req = REQ[r["class"]]
        if unique:
            dh = hue_diff(colour_of[a], colour_of[b])
            same = bool(dh < la.STRUCT_UNIQUE_HUE_FAMILY_DEG)
        else:
            same = fam[colour_of[a]] == fam[colour_of[b]]
        score = 0.0 if same and not fam_ok[r["class"]] else min(n / req[0], c / req[1])
        rows.append({"a": a, "b": b, "class": r["class"], "gap_deg": round(r["gap_deg"], 2),
                     "hausdorff_deg": round(r["hausdorff_deg"], 1), "hulls_overlap": r["hulls_overlap"],
                     "colour_a": colour_of[a], "colour_b": colour_of[b], "dE_normal": round(n, 1),
                     "dE_cvd": round(c, 1), "same_family": same, "required": list(req), "score": round(score, 3)})
        if unique:
            rows[-1]["hue_diff_deg"] = round(dh, 1)
            rows[-1]["meets_requirement"] = bool(score >= 1 - 1e-9)
        elif score < 1 - 1e-9:
            raise SystemExit(f"colour pair {rows[-1]} misses its requirement")
    return rows


# --------------------------------------------------------------------------- #
# Drawing helpers
# --------------------------------------------------------------------------- #
def bipartition_colours(tree, cats: dict, leaves: list[str], salt: int = 20261129) -> dict:
    """{canonical bipartition hash: category} for every branch (into a non-root node) of `tree`: Zobrist hash of the
    leaves below, complemented when it holds the first leaf (so both rootings give the same key per edge)."""
    rnd = random.Random(salt)
    h = {lf: rnd.getrandbits(64) for lf in leaves}
    total = 0
    for v in h.values():
        total ^= v
    ref = leaves[0]
    key, has_ref, out = {}, {}, {}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            key[id(node)], has_ref[id(node)] = h[node.name], node.name == ref
        else:
            k = 0
            for c in node.clades:
                k ^= key[id(c)]
            key[id(node)], has_ref[id(node)] = k, any(has_ref[id(c)] for c in node.clades)
    root = tree.root
    for node in tree.find_clades():
        if node is root:
            continue
        k = key[id(node)] ^ total if has_ref[id(node)] else key[id(node)]
        out.setdefault(k, set()).add(cats[id(node)])
    return out


def compare_rootings(t_drawn, cats_drawn: dict, unrooted_nwk: Path, lc: dict, leaves: list[str], coloured: set) -> dict:
    """Branches whose structural-cluster colour differs between the drawn (midpoint) rooting and the basal
    trifurcation of the unrooted FastTree Newick (as Bio.Phylo reads it; the rooting of the 14b/14c branch rule)."""
    t_unr = Phylo.read(unrooted_nwk, "newick")
    cats_unr = {k: (v if v in coloured else None) for k, v in strict_categories(t_unr, lc, leaves).items()}
    a = bipartition_colours(t_drawn, cats_drawn, leaves)
    b = bipartition_colours(t_unr, cats_unr, leaves)
    if set(a) != set(b):
        raise SystemExit(f"rootings: different bipartitions ({len(set(a) ^ set(b))})")
    split = [k for k, v in a.items() if len(v) > 1]
    differ = [k for k in a if a[k] != b[k]]
    return {"edges": len(a), "edges_differing": len(differ), "midpoint_root_edge_halves_disagree": len(split),
            "differing_colours_drawn_vs_unrooted": [(sorted(map(str, a[k])), sorted(map(str, b[k])))
                                                    for k in differ[:10]]}


COLOUR_TABLE_COLUMNS = ["clustering", "clustering_label", "min_cluster_size", "cluster", "n_members",
                        "n_domains_on_tree_leaves", "rank", "colour_hex", "palette_index", "oklch_L", "oklch_C",
                        "oklch_h", "n_places", "angular_range_deg", "closest_cluster_normal", "dE_normal_closest",
                        "closest_cluster_cvd", "dE_cvd_closest", "n_pairs_below_requirement",
                        "pairs_below_requirement"]


def write_colour_table(path: Path, key: str, cl, min_size: int, coloured: list, colour_of: dict, n_file: dict,
                       n_dom: Counter, places: dict, asg: dict, pool: list, pairs: list, ranked: list) -> dict:
    """UNIQUE mode (2026-12-10): THE colour source of the shown clusters (step 14b's markers, step 14g's pie, the
    nt-vs-aa plot): one row per shown cluster (columns COLOUR_TABLE_COLUMNS, docs/RESULT_TABLES.md); read back and
    compared. Returns {rows, below (pairs below their requirement), worst_normal, worst_cvd}."""
    rows = []
    for c in coloured:
        mine = [r for r in pairs if c in (r["a"], r["b"])]
        other = (lambda r: r["b"] if r["a"] == c else r["a"])
        rn = min(mine, key=lambda r: r["dE_normal"]) if mine else None
        rc = min(mine, key=lambda r: r["dE_cvd"]) if mine else None
        below = [r for r in mine if not r["meets_requirement"]]
        L, C, h = s14.oklch(colour_of[c])
        rows.append({"clustering": key, "clustering_label": cl.label, "min_cluster_size": min_size, "cluster": c,
                     "n_members": n_file[c], "n_domains_on_tree_leaves": n_dom[c], "rank": ranked.index(c) + 1,
                     "colour_hex": colour_of[c], "palette_index": asg["assignment"][c], "oklch_L": L, "oklch_C": C,
                     "oklch_h": h, "n_places": len(places[c]),
                     "angular_range_deg": f"{min(pl['deg0'] for pl in places[c]):.2f}-"
                                          f"{max(pl['deg1'] for pl in places[c]):.2f}",
                     "closest_cluster_normal": other(rn) if rn else "", "dE_normal_closest": rn["dE_normal"] if rn else "",
                     "closest_cluster_cvd": other(rc) if rc else "", "dE_cvd_closest": rc["dE_cvd"] if rc else "",
                     "n_pairs_below_requirement": len(below),
                     "pairs_below_requirement": "; ".join(
                         f"{other(r)} {r['class']} {r['dE_normal']}/{r['dE_cvd']} (needs {r['required'][0]:g}/"
                         f"{r['required'][1]:g})" for r in sorted(below, key=lambda r: r["score"]))})
    if [pool[r["palette_index"]]["hex"] for r in rows] != [r["colour_hex"] for r in rows]:
        raise SystemExit("colour table: palette index and colour disagree")
    df = pd.DataFrame(rows, columns=COLOUR_TABLE_COLUMNS)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")
    back = pd.read_csv(path, dtype=str, keep_default_na=False)
    if list(back.columns) != COLOUR_TABLE_COLUMNS or len(back) != len(rows) \
            or {int(a): b for a, b in zip(back["cluster"], back["colour_hex"])} != {c: colour_of[c] for c in coloured} \
            or {int(a): int(b) for a, b in zip(back["cluster"], back["n_members"])} != {c: n_file[c] for c in coloured} \
            or back["colour_hex"].nunique() != len(rows):
        raise SystemExit(f"colour table {path.name}: read back differs from the assignment")
    below = [r for r in pairs if not r["meets_requirement"]]
    return {"rows": len(rows), "sha256": sha256_file(path), "below": below,
            "worst_normal": min(pairs, key=lambda r: r["dE_normal"]), "worst_cvd": min(pairs, key=lambda r: r["dE_cvd"])}


def colour_lines(tv, rule: dict, colour_of: dict) -> dict:
    """pyCirclize line properties: every node below a maximal coloured node (incl. itself) gets the cluster's colour,
    BRANCH_COLOURED_PT and BRANCH_COLOURED_Z (set once per maximal node, descendants included)."""
    n_nodes = Counter()
    for n in rule["maximal"]:
        tv.set_node_line_props(str(n.name), descendent=True, color=colour_of[rule["branch"][id(n)]].lower(),
                               lw=BRANCH_COLOURED_PT, zorder=BRANCH_COLOURED_Z)
    for n in tv.tree.find_clades():
        if n is not tv.tree.root and rule["branch"][id(n)] is not None:
            n_nodes[colour_of[rule["branch"][id(n)]]] += 1
    return dict(n_nodes)


def drawn_branch_lines(pax) -> Counter:
    """Branch lines (vertices at r <= tree radius) per (edge colour, line width pt) as drawn: the neutral lines in
    pyCirclize's PatchCollection, the coloured ones as separate patches."""
    cnt = Counter()
    for coll in pax.collections:
        if isinstance(coll, PatchCollection):
            ecs, lws = coll.get_edgecolors(), coll.get_linewidths()
            fcs = coll.get_facecolors()
            for k, p in enumerate(coll.get_paths()):
                fc = fcs[k % len(fcs)] if len(fcs) else (0, 0, 0, 0)
                if fc[3] == 0 and p.vertices[:, 1].max() <= s14.TREE_R[1] + 1e-9:
                    cnt[(to_hex(ecs[k % len(ecs)]).upper(), round(float(lws[k % len(lws)]), 4))] += 1
    for p in pax.patches:
        v = p.get_path().vertices
        if p.get_facecolor()[3] == 0 and v[:, 1].max() <= s14.TREE_R[1] + 1e-9:
            cnt[(to_hex(p.get_edgecolor()).upper(), round(float(p.get_linewidth()), 4))] += 1
    return cnt


def cluster_labels(p: dict, tv, places: dict, coloured: list, s_labels: list, spts: list, font: Font, g: dict) -> list:
    """One number label per group of places of a coloured cluster (tips closer than GROUP_MM), placed by lib.figure_kit
    place_labels next to the tips of its leaves: clear of the solved-structure circles and labels (and their leaders),
    inside the motility tracks; branches cost (soft). Returns the placed labels (with 'cluster' and 'places')."""
    ax, pax, to_page, cx, cy = p["ax"], p["pax"], p["to_page"], p["cx"], p["cy"]
    W, H, unit = g["W"], g["H"], g["unit_pt"]
    segs = []
    for v, fc, alpha in s14.drawn_patches(pax):
        if alpha == 0 and v[:, 1].max() <= s14.TREE_R[1] + 1e-9:
            q = np.array([to_page(th, r) for th, r in v])
            segs.append(np.column_stack([q[:-1], q[1:]]))
    occ_soft = occupancy(np.vstack(segs), np.zeros((0, 3)), W, H)
    r_struct = (STRUCT_MM * MM + STRUCT_HALO_PT) / 2
    leaders = np.array([(lb["x"], lb["y"], lb["lx"], lb["ly"]) for lb in s_labels if lb["leader"]]).reshape(-1, 4)
    occ_hard = occupancy(leaders, np.array([(x, y, r_struct + 0.5) for x, y, _ in spts]).reshape(-1, 3), W, H)
    for lb in s_labels:
        occ_hard[max(0, int(lb["ly"] - lb["h"] / 2) - 1):int(lb["ly"] + lb["h"] / 2) + 2,
                 max(0, int(lb["lx"] - lb["w"] / 2) - 1):int(lb["lx"] + lb["w"] / 2) + 2] = True
    yy, xx = np.mgrid[0:occ_hard.shape[0], 0:occ_hard.shape[1]]
    r_tracks_in = min(r[0] for *_, r in s14.TRACKS)
    occ_hard |= np.hypot(xx + 0.5 - cx, yy + 0.5 - cy) >= (r_tracks_in - 0.5) * unit
    items = []
    for c in coloured:
        tips = []
        for pl in places[c]:
            tips.append([to_page(tv.track.x_to_rad(tv.name2xr[t.name][0]), tv.name2xr[t.name][1])
                         for t in pl["node"].get_terminals()])
        centres = np.array([np.mean(t, axis=0) for t in tips])
        for grp in group_points(centres, GROUP_MM * MM):
            pts = [pt for k in grp for pt in tips[k]]
            if len(pts) > 60:
                pts = pts[::math.ceil(len(pts) / 60)]
            items.append({"text": str(c), "pts": pts, "r": 0.8, "kind": "cluster", "box": True, "leader_after": 3.0,
                          "cluster": c, "places": len(grp)})
    labels = place_labels(items, occ_hard, occ_soft, font, W, H, g["M"], (cx, cy), CLUSTER_LABEL_PT)
    draw_labels(ax, labels, CLUSTER_LABEL_PT, weight=lambda lb: "bold", z=9.0)
    return labels


# --------------------------------------------------------------------------- #
# Colours: OKLab dE (dataviz validator maths, step 14's delta_e)
# --------------------------------------------------------------------------- #
def de3(a, b):
    return {"normal": round(s14.delta_e(a, b), 1), "protan": round(s14.delta_e(a, b, "protan"), 1),
            "deutan": round(s14.delta_e(a, b, "deutan"), 1)}


def niche_ring_checks(king: dict, niche: dict) -> dict:
    """No ring confusable with its neighbour (2026-11-29): every chromatic niche colour >= s14.MIN_DE_NORMAL (normal)
    and >= s14.MIN_DE_CVD (min protan, deutan) from every kingdom colour (outer neighbour) and from the track green and
    red (inner neighbour); the Unknown / no data greys >= MIN_DE_NORMAL and >= GREY_MIN_CVD (no grey reaches 8 against
    all of them; lib.tree_helpers.NICHE_UNKNOWN)."""
    grey = {"Unknown", la.NO_DATA_LABEL}
    rows, bad = [], []
    others = [(c["label"], c["colour"], "kingdom") for c in king["classes"]] + \
             [("present", s14.TRACK_GREEN, "motility"), ("absent", s14.TRACK_RED, "motility")]
    for nc in niche["classes"]:
        for lab, col, ring in others:
            if nc["label"] == la.NO_DATA_LABEL and lab == la.NO_DATA_LABEL:
                continue
            d = de3(nc["colour"], col)
            row = {"niche": nc["label"], "niche_colour": nc["colour"], "other": lab, "other_colour": col.upper(),
                   "ring": ring, **d, "cvd": min(d["protan"], d["deutan"])}
            rows.append(row)
            floor_cvd = GREY_MIN_CVD if nc["label"] in grey else s14.MIN_DE_CVD
            if d["normal"] < s14.MIN_DE_NORMAL or row["cvd"] < floor_cvd:
                bad.append(row)
    if bad:
        raise SystemExit(f"niche colours confusable with a neighbouring ring: {bad}")
    chrom = [r for r in rows if r["niche"] not in grey]
    return {"floors": {"normal": s14.MIN_DE_NORMAL, "cvd": s14.MIN_DE_CVD},
            "worst_normal": min(chrom, key=lambda r: r["normal"]), "worst_cvd": min(chrom, key=lambda r: r["cvd"]),
            "greys_worst_cvd": min((r for r in rows if r["niche"] in grey), key=lambda r: r["cvd"], default=None),
            "pairs": rows}


def colour_report(king: dict, niche: dict, branch_cols: dict) -> dict:
    def closest(rows: list, n: int = 4) -> dict:
        return {"closest_normal": sorted(rows, key=lambda r: r["normal"])[:n],
                "closest_cvd": sorted(rows, key=lambda r: min(r["protan"], r["deutan"]))[:n]}
    mot = {"present": s14.TRACK_GREEN, "absent": s14.TRACK_RED}
    rings = {"niche": {c["label"]: c["colour"] for c in niche["classes"]},
             "kingdom": {c["label"]: c["colour"] for c in king["classes"]}}
    out = {"method": "OKLab dE x100, unsimulated and Machado 2009 protan/deutan at severity 1 (dataviz validator "
                     "maths; step 14 delta_e)", "order_outer_to_inner": ["kingdom", "niche", "FlaH", "tandem", "Che"]}
    for rname, cols in rings.items():
        out[f"motility_vs_{rname}"] = closest([{"a": a, "b": b, **de3(ca, cb)} for a, ca in mot.items()
                                               for b, cb in cols.items()])
    out["niche_vs_kingdom"] = closest([{"a": a, "b": b, **de3(ca, cb)} for a, ca in rings["niche"].items()
                                       for b, cb in rings["kingdom"].items()
                                       if not (a == la.NO_DATA_LABEL and b == la.NO_DATA_LABEL)])
    neutral = s14.BRANCH_COLOUR.upper()
    out["branch_vs_neutral"] = closest([{"a": k, "b": "neutral", **de3(c, neutral)} for k, c in branch_cols.items()])
    out["branch_vs_branch"] = closest([{"a": a, "b": b, **de3(ca, cb)} for (a, ca), (b, cb)
                                       in itertools.combinations(branch_cols.items(), 2)], 6)
    ring_cols = {**{f"kingdom {k}": v for k, v in rings["kingdom"].items()},
                 **{f"niche {k}": v for k, v in rings["niche"].items()},
                 **{f"motility {k}": v for k, v in mot.items()}}
    out["branch_vs_rings"] = closest([{"a": a, "b": b, **de3(ca, cb)} for a, ca in branch_cols.items()
                                      for b, cb in ring_cols.items()], 8)
    out["branch_vs_structure_markers"] = closest([{"a": a, "b": b, **de3(ca, cb)} for a, ca in branch_cols.items()
                                                  for b, cb in (("this-study yellow", "#CCBB44"),
                                                                ("published black", "#000000"))], 4)
    return out


# --------------------------------------------------------------------------- #
# Branch key (domains on tree leaves per cluster; USER 2026-11-29: no 'places' column, "I don't see a reason for it")
# --------------------------------------------------------------------------- #
BRANCH_KEY_TITLE = "Branch colour: structural cluster (number at the clade)"
# count columns of the branch key: (entry key, header). 2026-11-30 (the user thought the counts did not match the cluster
# file): the cluster file's Count ('in cluster'; since 2026-12-02 the list's rows per cluster, the new list has no Count
# column) next to the domains on tree leaves ('on tree'); until 2026-11-29 also
# 'places', then 'domains' (= on tree) alone
# (two columns made the key too wide for 3 key columns and the page taller than A4, 298.6 mm: one column 'on tree' =
# "38 of 39"; the uncoloured clusters' row is split so that the key keeps 3 columns)
KEY_COUNTS = (("domains", "on tree"),)
# 2026-12-02 (new list, input/archellins_280plus_table_filtered.xlsx: every member is a tree leaf): when every domain of
# the list is on the tree, the key shows plain counts under the header KEY_HEAD_ALL_ON_TREE and one note row says so
# (team lead 2026-12-02); otherwise "N of M" under KEY_COUNTS's header, as before
KEY_HEAD_ALL_ON_TREE = "domains"


def key_value(v) -> str:
    return v if isinstance(v, str) else f"{v:,}"
# step-07 removal stages and step-09 not-a-hit reasons in the legend (domains of the cluster file not on the tree)
STAGE_WORDS = {"exclude_incomplete_sequences": "incomplete sequence", "reference_class": "other reference class",
               "exclude_multi_copy_helix": "base helix twice", "helix_coverage": "α1 helix less than 50% covered",
               "exclude_curated_artefacts": "curated artefact"}
REASON_WORDS = [("not reported by PSI-BLAST", "not reported by PSI-BLAST"),
                ("reported by PSI-BLAST but never included", "reported but never included"),
                ("not in the searched database", "not in the searched database"),
                ("identifier not resolvable", "identifier not resolvable")]


def branch_key_layout(font: Font, entries: list[dict], ncol: int, heads: tuple | None = None) -> dict:
    """Bold title line; per column a header row (KEY_COUNTS, or `heads`) and one row per entry (line swatch, label, the
    counts right-aligned; None = blank). Same type sizes and spacing as lib.figure_kit keys. Column-major. A note row
    ('note': True; no swatch, no count) at the end of the last column does not widen its column: it may run past the
    count column (2026-12-02, "All <n> members of the list are on the tree"); the key's width includes it."""
    rows = math.ceil(len(entries) / ncol)
    cols = [entries[j * rows:(j + 1) * rows] for j in range(ncol)]
    cols = [c for c in cols if c]
    heads = heads or tuple(h for _, h in KEY_COUNTS)
    w_num = [max([font.width(h)] + [font.width(key_value(e[k])) for e in entries if e.get(k) is not None])
             for k, h in KEY_COUNTS]
    x, spec, note_end = 0.0, [], 0.0
    for j, col in enumerate(cols):
        x_lab = x + SWATCH_PT + SWATCH_GAP_PT
        free = [e for e in col if e.get("note") and j == len(cols) - 1 and e.get("swatch") == "none"
                and all(e.get(k) is None for k, _ in KEY_COUNTS)]
        sized = [e for e in col if not any(e is f for f in free)] or col
        xn, xs = x_lab + max(font.width(e["label"]) for e in sized), []
        for w_ in w_num:
            xn += COL_GAP_PT + w_
            xs.append(xn)
        note_end = max([note_end] + [x_lab + font.width(e["label"]) for e in free])
        spec.append({"x0": x, "x_lab": x_lab, "x_num": tuple(xs), "entries": col})
        x = xs[-1] + KEY_COL_SEP_PT
    cap = font.cap()
    head_base = cap + ROW_PT
    row_base = [head_base + ROW_PT * (i + 1) for i in range(rows)]
    w = max(spec[-1]["x_num"][-1], font.width(BRANCH_KEY_TITLE, PT_TEXT, "bold"), note_end)
    return {"w": w, "h": row_base[-1] + font.descent(), "title": BRANCH_KEY_TITLE, "heads": heads, "spec": spec,
            "base0": cap, "head_base": head_base, "row_base": row_base, "cap": cap, "ncol": len(spec)}


def draw_branch_key(ax, kl: dict, x: float, y: float):
    kw = {"fontsize": PT_TEXT, "color": INK, "va": "baseline", "clip_on": False, "zorder": 5}
    ax.text(x, y + kl["base0"], kl["title"], ha="left", fontweight="bold", **kw)
    for col in kl["spec"]:
        for h, xn in zip(kl["heads"], col["x_num"]):
            ax.text(x + xn, y + kl["head_base"], h, ha="right", **{**kw, "color": INK2})
        for e, b in zip(col["entries"], kl["row_base"]):
            if e.get("swatch") != "none":                 # 'none': a continuation row without a swatch
                draw_swatch(ax, e, x + col["x0"], y + b - kl["cap"] / 2)
            ax.text(x + col["x_lab"], y + b, e["label"], ha="left", **kw)
            for (k, _), xn in zip(KEY_COUNTS, col["x_num"]):
                if e.get(k) is not None:
                    ax.text(x + xn, y + b, key_value(e[k]), ha="right", **kw)


def branch_key_texts(kl: dict) -> list[str]:
    out = [kl["title"]] + [h for _ in kl["spec"] for h in kl["heads"]]
    for col in kl["spec"]:
        for e in col["entries"]:
            out += [e["label"]] + [key_value(e[k]) for k, _ in KEY_COUNTS if e.get(k) is not None]
    return out


def all_on_tree(n_dom: Counter, n_file: dict) -> bool:
    """Every domain of the cluster list is on a tree leaf (2026-12-02: the new list holds only tree leaves)."""
    return all(n_dom.get(c, 0) == n for c, n in n_file.items()) and not set(n_dom) - set(n_file)


def branch_key_entries(coloured: list, colour_of: dict, n_dom: Counter, n_file: dict, not_in: int = 0,
                       what: str = "list", others_label: str | None = None) -> list[dict]:
    """Key rows: each coloured cluster with its domains in the cluster list (n_file, its rows per cluster) and on tree
    leaves (n_dom); then all other clusters of the file together (with how many of them have domains on the tree).
    If every domain of the list is on the tree (all_on_tree), plain counts and one note row instead of "N of M".
    UNIQUE mode (2026-12-10): `not_in` = domain leaves of the lab list not in the clustering (one row, not counted
    as in_cluster / on_tree), `what` names the clustering in the note row, `others_label` the other clusters' row."""
    full = all_on_tree(n_dom, n_file)

    def shown(on: int, n_in: int):
        return on if full else f"{on:,} of {n_in:,}"
    ent = [{"label": f"Cluster {c}", "colour": colour_of[c].lower(), "in_cluster": n_file[c], "on_tree": n_dom[c],
            "domains": shown(n_dom[c], n_file[c]), "swatch": "line", "lw": KEY_LINE_PT} for c in sorted(coloured)]
    others = [c for c in n_file if c not in set(coloured)]
    if others:
        n_on = sum(1 for c in others if n_dom.get(c, 0))
        n_in, n_on_d = sum(n_file[c] for c in others), sum(n_dom.get(c, 0) for c in others)
        ent.append({"label": others_label or (f"{len(others)} other clusters" + (" (not coloured)" if full else "")),
                    "colour": s14.BRANCH_COLOUR, "in_cluster": n_in, "on_tree": n_on_d, "domains": shown(n_on_d, n_in),
                    "swatch": "line", "lw": 0.6})
        if not full:
            ent.append({"label": f"{n_on} on the tree; not coloured", "colour": None, "in_cluster": None,
                        "on_tree": None, "domains": None, "swatch": "none"})
    if not_in:
        ent.append({"label": "cut domain not in this clustering", "colour": s14.BRANCH_COLOUR, "in_cluster": None,
                    "on_tree": None, "domains": not_in, "swatch": "line", "lw": 0.6})
    ent.append({"label": "no domain or mixed below", "colour": s14.BRANCH_COLOUR, "in_cluster": None, "on_tree": None,
                "domains": None, "swatch": "line", "lw": 0.6})
    if full:
        ent.append({"label": f"All {sum(n_file.values()):,} members of the {what} are on the tree", "colour": None,
                    "in_cluster": None, "on_tree": None, "domains": None, "swatch": "none", "note": True})
    return ent


def off_tree_breakdown(mt: pd.DataFrame, tree: str) -> dict:
    """Domains of the cluster file not on the tree (member table of step 09): hits removed by the funnel, by step-07
    stage, and proteins that are not hits, by reason. Stops on a stage or reason without wording."""
    st = mt[f"status_{tree}"]
    removed = Counter(mt.loc[st.eq("hit_not_in_tree"), "funnel_removed_at_stage"])
    if set(removed) - set(STAGE_WORDS):
        raise SystemExit(f"removal stages without legend wording: {set(removed) - set(STAGE_WORDS)}")
    reasons = Counter()
    for r in mt.loc[st.eq("not_a_hit"), "not_a_hit_reason"]:
        w = next((w for pat, w in REASON_WORDS if pat in r), None)
        if w is None:
            raise SystemExit(f"not-a-hit reason without legend wording: {r}")
        reasons[w] += 1
    out = {"on_tree": int(st.eq("leaf_representative").sum() + st.eq("in_leaf_cluster").sum()),
           "removed": int(st.eq("hit_not_in_tree").sum()), "removed_by_stage": dict(removed),
           "not_a_hit": int(st.eq("not_a_hit").sum()), "not_a_hit_by_reason": dict(reasons)}
    if out["on_tree"] + out["removed"] + out["not_a_hit"] != len(mt) or sum(removed.values()) != out["removed"] \
            or sum(reasons.values()) != out["not_a_hit"]:
        raise SystemExit(f"off-tree breakdown does not add up to the member table: {out}")
    return out


# --------------------------------------------------------------------------- #
# Page
# --------------------------------------------------------------------------- #
def page_layout(font: Font, mot: dict, king: dict, niche: dict, branch_entries: list, structs: dict, width_mm: float,
                pt_per_subst: float, branch_heads: tuple | None = None) -> dict:
    """Circle on top (same page width, margins and outer radius as step 14); band below in two rows:
    [motility-track key] [niche key] [kingdom key] / [branch key (columns)] [structure key over scale bar]."""
    W, M = width_mm * MM, s14.MARGIN_MM * MM
    D = W - 2 * M
    kl_mot = s14.track_key_layout(font, mot)
    kl_n = key_layout(font, CAT_RINGS[1][2], s14.entries(niche["classes"]), niche["n_leaves"])
    kl_k = key_layout(font, CAT_RINGS[0][2], s14.entries(king["classes"]), king["n_leaves"])
    skl = key_layout(font, "Solved structure", structure_key_entries(structs), None)
    sl = scalebar_layout(font, pt_per_subst, W)
    row1 = [kl_mot, kl_n, kl_k]
    if sum(k["w"] for k in row1) + 2 * KEY_GAP_PT > D:
        raise SystemExit(f"key row 1 too wide: {[round(k['w']) for k in row1]} pt for {D:.0f} pt")
    w_right = max(skl["w"], sl["w"])
    best = None
    for ncol in (1, 2, 3, 4, 5):
        kl = branch_key_layout(font, branch_entries, ncol, branch_heads)
        if kl["w"] + KEY_GAP_PT + w_right <= D and (best is None or kl["h"] < best["h"] - 1e-6):
            best = kl
    if best is None:
        raise SystemExit("branch key does not fit next to the structure key")
    y1 = M + D + s14.BAND_GAP_MM * MM
    free = D - sum(k["w"] for k in row1)
    x1 = [M, M + kl_mot["w"] + free / 2, W - M - kl_k["w"]]
    h1 = max(k["h"] for k in row1)
    y2 = y1 + h1 + s14.BLOCK_GAP_PT
    h2 = max(best["h"], skl["h"] + s14.BLOCK_GAP_PT + sl["h"])
    H = y2 + h2 + M
    if H > s14.PAGE_MAX_H_MM * MM + 1e-6:
        raise SystemExit(f"page height {H / MM:.1f} mm > {s14.PAGE_MAX_H_MM:.0f} mm")
    return {"W": W, "H": H, "M": M, "D": D, "unit_pt": (D / 2) / s14.R_OUTER, "kl_in": kl_mot, "kl_n": kl_n,
            "kl_k": kl_k, "kl_b": best, "skl": skl, "sl": sl, "y_band": y1,
            "pos_in": (x1[0], y1), "pos_n": (x1[1], y1), "pos_k": (x1[2], y1), "pos_b": (M, y2),
            "pos_struct": (W - M - skl["w"], y2), "pos_bar": (W - M - sl["w"], y2 + skl["h"] + s14.BLOCK_GAP_PT)}


# --------------------------------------------------------------------------- #
# Legend
# --------------------------------------------------------------------------- #
def build_legend(cfg, tree, common: dict, mot, king, niche, rule, mt, sc_path, sc_facts, scale_label, mid_nwk, nwk,
                 table_name, structs, cl: dict) -> str:
    n_leaves = mot["n_leaves"]
    title = ("Approximate maximum-likelihood tree of all archaellin-class sequences found by the search, with kingdom, "
             "ecological niche, motility-associated genomic context and the structural clusters of the extra domains.")
    p_show = (f"Circular display of the approximate maximum-likelihood tree (FastTree) of {n_leaves:,} protein "
              "sequences, drawn exactly as in Supplementary Figure SY (same layout, rotation and scale); branch lengths "
              f"are to scale in the radial direction (scale bar, {scale_label}), and clades are ladderized. FastTree "
              "infers an unrooted tree: for this display it was rooted at the midpoint of its longest leaf-to-leaf "
              "path, so the position of the root implies nothing about ancestry. Each leaf is one unique sequence (no "
              "redundancy reduction). Branch colour and the numbers next to coloured clades, structural cluster of the "
              "extra domains; three thin inner tracks, motility-associated genomic context of the sequence's gene "
              "(outer to inner: FlaH, tandem, Che); middle ring, ecological niche; outer ring, NCBI Taxonomy kingdom of "
              "the organism (keys: number of leaves per category). Leaf labels are not shown.")
    st = Counter(mt[f"status_{tree}"])
    n_cl, coloured, n_dom, ot, n_file = (sc_facts["n_clusters"], cl["coloured"], cl["n_dom"], cl["off_tree"],
                                         cl["n_file"])
    n_clustered = sum(n_dom.values())
    others = [c for c in n_dom if c not in set(coloured)]
    oth_f = [c for c in n_file if c not in set(coloured)]
    full = all_on_tree(n_dom, n_file)
    p_branch = (f"Branch colour: structural clusters of the hand-cut extra domains (Foldseek; {n_cl:,} clusters, "
                f"{sc_facts['n_members']:,} domains; file {sc_path.name}). Each domain's protein was mapped to its "
                "PSI-BLAST hit by its UniParc ID or NCBI protein accession (cut-domain file names through the "
                "CUT-domain ID table) and then to the leaf of that hit: ")
    if full:      # 2026-12-02: the new list holds only tree leaves -> plain counts in the key
        p_branch += (f"all {st.get('leaf_representative', 0):,} domains of the list are on the tree, on "
                     f"{n_clustered:,} leaves (one domain per leaf). The key gives the number of domains of each "
                     "coloured cluster. ")
    else:
        p_branch += (f"{st.get('leaf_representative', 0):,} domains are on {n_clustered:,} leaves (one domain per "
                     f"leaf). Of the other {ot['removed'] + ot['not_a_hit']:,}, {ot['removed']:,} belong to hits that "
                     "the funnel filters removed ("
                     + ", ".join(f"{n:,} {STAGE_WORDS[k]}" for k, n in sorted(ot["removed_by_stage"].items(),
                                                                              key=lambda kv: -kv[1]))
                     + f") and {ot['not_a_hit']:,} to proteins that are not PSI-BLAST hits ("
                     + ", ".join(f"{n:,} {k}" for k, n in sorted(ot["not_a_hit_by_reason"].items(),
                                                                key=lambda kv: -kv[1]))
                     + "). The key gives, for each coloured cluster, its domains on the tree out of those in the "
                     f"cluster file (e.g. {n_dom[coloured[0]]:,} of {n_file[coloured[0]]:,} for cluster "
                     f"{coloured[0]}). ")
    p_branch += ("Rule: a "
                "branch is coloured only if every leaf below it carries a domain of one and the same cluster; leaves "
                "without a domain have no colour and stop the colour, as do leaves of another cluster (clusters are "
                "compared by number). A cluster therefore appears as several separate coloured clades or single leaves "
                "where leaves without a domain lie between its members; the coloured clades of a cluster closer than "
                f"{GROUP_MM:g} mm to each other share one label with the cluster number. The {len(coloured)} "
                f"clusters with the most domains on the tree are coloured ({rule['leaves_coloured']:,} leaves); the "
                f"other {len(others)} clusters ({sum(n_dom[c] for c in others):,} domains) are not coloured but stop "
                "the colour of other clusters in the same way. Colours (nine hue families, two shades each) were "
                "assigned by tree position. Clusters whose leaves interleave on the circle always differ in hue, by a "
                f"colour difference ΔE ≥ {REQ[INTERLEAVED][0]:g} (OKLab ×100; ≥ {REQ[INTERLEAVED][1]:g} under "
                "simulated protanopia and deuteranopia). Neighbouring clusters that do not overlap, whose coloured clades all "
                f"lie within {CLOSE_DEG:g}° of each other, may get two shades of one hue (ΔE ≥ {REQ[NEAR][0]:g}); all "
                f"other pairs differ in hue and by ΔE ≥ {REQ[FAR][0]:g} (≥ {REQ[FAR][1]:g} under the simulations).")
    big = rule["clades"][0]
    p_branch += (f" The largest coloured clade has {big['leaves']:,} leaves (cluster {big['cluster']}).")
    p_niche = ("Niche: the ecological niche of the sequence's genome (Thermophile, Halophile, Mesophile or \"Unknown\"; "
               "from BioSample metadata and taxonomy rules; see Methods); \"Unknown\" also covers the sequences without an NCBI "
               "record (UniParc only), for which no niche could be assigned.")
    p_king = ("Kingdom: NCBI Taxonomy kingdom of the sequence's organism; \"no data\", no taxonomy available.")
    short = {name: text for name, text, *_ in s14.TRACKS}
    p_n = ("Leaves per track (present / absent / not assessable): "
           + "; ".join(f"{short[n]} {c[s14.PRESENT]:,} / {c[s14.ABSENT]:,} / {c[s14.NOT_ASSESSABLE]:,}"
                       for n, c in mot["counts"].items())
           + ". Leaves per niche: " + "; ".join(f"{c['label']} {c['n']:,}" for c in niche["classes"])
           + ". Leaves per kingdom: " + "; ".join(f"{c['label']} {c['n']:,}" for c in king["classes"])
           + f" (total {n_leaves:,}). ")
    if full:      # 2026-12-02: plain counts (every domain of the list is on the tree)
        p_n += ("Domains per coloured structural cluster: "
                + "; ".join(f"{c} {n_dom[c]:,}" for c in sorted(coloured))
                + (f"; the {len(oth_f)} other clusters together {sum(n_file[c] for c in oth_f):,}" if oth_f else "")
                + f" (all {sum(n_file.values()):,} domains of the list are on the tree).")
    else:
        p_n += ("Coloured structural clusters (domains in the cluster file / on the tree): "
                + "; ".join(f"{c} {n_file[c]:,} / {n_dom[c]:,}" for c in sorted(coloured))
                + (f"; the {len(oth_f)} other clusters together {sum(n_file[c] for c in oth_f):,} / "
                   f"{sum(n_dom.get(c, 0) for c in oth_f):,} ({sum(1 for c in oth_f if n_dom.get(c, 0))} of them on "
                   "the tree)." if oth_f else "."))
    mtime = dt.datetime.fromtimestamp(sc_path.stat().st_mtime).strftime("%Y-%m-%d")
    p_src = (f"Source data: tree {mid_nwk.name} (midpoint-rooted copy of {nwk.name}; results/tree/{tree}/); per-leaf "
             f"annotations {table_name} (results/tables/; columns kingdom, niche, has_FlaH_locus, "
             "has_tandem_archaellin, has_chemotaxis_gene with window_status, structural_clusters); structural "
             f"clusters {sc_path.relative_to(ROOT).as_posix()} (file dated {mtime}; SHA-256 {sha256_file(sc_path)}), "
             "mapped domain by domain in results/tables/structural_cluster_members_on_trees.csv; genome regions "
             f"without an annotated gene from {mot['neighbourhood_file']}. Drawn with pyCirclize "
             f"{pycirclize.__version__} and matplotlib {matplotlib.__version__}.")
    u = cl.get("unique")
    if u:          # 2026-12-10: another clustering, clusters with >= N domains, one colour per cluster
        title = title.replace("the structural clusters of the extra domains",
                              f"the {u['label']} structural clusters of the extra domains with ≥ {u['min_size']} domains")
        p_branch = (f"Branch colour: structural clusters of the hand-cut extra domains, clustering {u['label']} "
                    f"({u['method']}; file {u['file_name']}: {u['n_clusters']:,} clusters, {u['n_members']:,} domains; "
                    f"{u['not_in']:,} of the {u['n_lab']:,} domains of the lab's cluster list are not in this "
                    "clustering). Shown: the "
                    f"{u['n_shown']} clusters with at least {u['min_size']} domains ({u['shown_domains']:,} domains), "
                    f"each in its own colour; the other {u['n_small']} clusters ({u['small_domains']:,} domains) and the "
                    f"{u['not_in']:,} domains not in the clustering are not coloured. Each domain's protein was mapped "
                    "to its PSI-BLAST hit by its UniParc ID or NCBI protein accession (cut-domain file names through "
                    f"the CUT-domain ID table) and then to the leaf of that hit; all {u['n_members']:,} domains of the "
                    "clustering are on the tree (one domain per leaf). Rule: a branch is coloured only if every leaf "
                    "below it carries a domain of one and the same shown cluster; leaves without a domain, leaves of a "
                    "smaller cluster and leaves whose domain is not in the clustering have no colour and stop the colour, "
                    "as do leaves of another cluster (clusters are compared by number). A cluster therefore appears as "
                    "several separate coloured clades or single leaves; the coloured clades of a cluster closer than "
                    f"{GROUP_MM:g} mm to each other share one label with the cluster number ({rule['leaves_coloured']:,} "
                    f"leaves coloured). Colours ({len(la.STRUCT_CLUSTER_COLOURS_UNIQUE)} candidates) were assigned by "
                    "tree position. Clusters whose leaves interleave on the circle differ in hue (OKLCH hue ≥ "
                    f"{la.STRUCT_UNIQUE_HUE_FAMILY_DEG:g}° apart) and by a colour difference ΔE ≥ "
                    f"{REQ[INTERLEAVED][0]:g} (OKLab ×100; ≥ {REQ[INTERLEAVED][1]:g} under simulated protanopia and "
                    f"deuteranopia); neighbouring clusters whose coloured clades all lie within {CLOSE_DEG:g}° of each "
                    f"other differ by ΔE ≥ {REQ[NEAR][0]:g} (≥ {REQ[NEAR][1]:g}); all other pairs were separated as "
                    f"far as {u['n_shown']} distinct colours allow (target ΔE ≥ {REQ[FAR][0]:g}, ≥ {REQ[FAR][1]:g} "
                    f"under the simulations; {u['far_below']} of {u['far_pairs']} such pairs fall below it, smallest "
                    f"ΔE {u['far_worst_normal']:.1f}, and {u['far_worst_cvd']:.1f} under the simulations), so the "
                    "number at each "
                    "clade, not the colour alone, identifies the cluster. The same colours are used for these clusters "
                    "in the other figures (colour table " + u["colour_table"] + ").")
        big = rule["clades"][0]
        p_branch += f" The largest coloured clade has {big['leaves']:,} leaves (cluster {big['cluster']})."
        p_n = p_n.split("Domains per coloured structural cluster:")[0].split("Coloured structural clusters")[0]
        p_n += ("Domains per shown cluster: " + "; ".join(f"{c} {n_dom[c]:,}" for c in sorted(coloured))
                + f"; the {u['n_small']} smaller clusters together {u['small_domains']:,}; not in the clustering "
                f"{u['not_in']:,}.")
        lab_seg = f"structural clusters {sc_path.relative_to(ROOT).as_posix()} (file dated {mtime}; SHA-256 "
        if p_src.count(lab_seg) != 1:
            raise SystemExit("legend: source sentence changed; update the UNIQUE-mode wording")
        p_src = p_src.replace(lab_seg, f"structural clusters {u['file']} (clustering {u['label']}; SHA-256 "
                                       f"{u['sha256']}), its members mapped to leaves through the lab's cluster list "
                                       f"{sc_path.relative_to(ROOT).as_posix()} (file dated {mtime}; SHA-256 ")
    text = "\n\n".join([f"Figure SX. {title}", p_show, p_branch, common["p_mot"], p_niche, p_king, common["p_set"],
                        common["p_tree"], p_n, p_src, structure_sentence(structs, table_name)]) + "\n"
    return text


# --------------------------------------------------------------------------- #
def main():
    global BRANCH_KEY_TITLE
    cfg = load_config()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--clustering", choices=list(clustering_labels(cfg)), default=DEFAULT_CLUSTERING,
                    help=f"structural clustering (lib.cluster_list.load_clustering); default {DEFAULT_CLUSTERING} since "
                         f"the 2026-12-10 cleanup; '{LAB_KEY}' = the lab list's figure and the colour manifest "
                         f"14d_annotated_tree_circular.json read by steps 14b, 14c, 14e, 14f, 26 and 27")
    ap.add_argument("--min-cluster-size", type=int, default=None,
                    help=f"UNIQUE mode: colour every cluster with >= N members, each in its own colour (default "
                         f"{DEFAULT_MIN_CLUSTER_SIZE} for a clustering other than lab; lab: only if given)")
    args = ap.parse_args()
    unique = args.clustering != LAB_KEY or args.min_cluster_size is not None
    min_size = (args.min_cluster_size if args.min_cluster_size is not None else DEFAULT_MIN_CLUSTER_SIZE) if unique \
        else None
    if unique and min_size < 1:
        raise SystemExit("--min-cluster-size must be >= 1")
    suffix = f"_{args.clustering}_ge{min_size}" if unique else ""
    step_name, basename = f"{STEP}{suffix}", f"{BASENAME}{suffix}"
    tree = cfg["motility_annotation"]["tree"]
    width_mm = float(cfg["figures"]["supp_width_mm"])
    tdir = RESULTS / "tree" / tree
    base = tree_base(tree)
    nwk, mid_nwk = tdir / f"{base}.nwk", tdir / f"{base}.midpoint.nwk"
    sc_path = ROOT / cfg["inputs"]["structure_clusters"]
    if RING_KINGDOM_R[1] != s14.R_OUTER or RING_NICHE_R[0] <= max(r[1] for *_, r in s14.TRACKS):
        raise SystemExit("ring radii: the outer ring must end at step 14's R_OUTER, the rings outside the tracks")

    # 1. trees, leaf table, annotation layers
    t_mid = Phylo.read(mid_nwk, "newick")
    leaves = [c.name for c in t_mid.get_terminals()]
    lm_ids = pd.read_csv(tdir / "leaf_map.tsv", sep="\t", dtype=str, usecols=["leaf_id"])["leaf_id"].tolist()
    if set(leaves) != set(lm_ids) or len(lm_ids) != len(leaves) or len(set(leaves)) != len(leaves):
        raise SystemExit("leaves differ between the midpoint Newick and leaf_map.tsv")
    exp = cfg["funnel"]["trees"][tree].get("expected_n_leaves")
    if exp is not None and len(leaves) != int(exp):
        raise SystemExit(f"{len(leaves)} leaves, config expected_n_leaves {exp}")
    df = la.read_leaf_table(tree, cfg, leaves)
    views = la.leaf_views(df, cfg)
    m11 = json.loads((MANIFESTS / "11_archaellin_motility_table.json").read_text(encoding="utf-8"))
    mot = s14.motility_tracks(df, leaves, cfg, m11, tree)
    king = s14.view_table(views["kingdom"], leaves, df["leaf_id"].tolist())
    niche = s14.view_table(views["niche"], leaves, df["leaf_id"].tolist())
    for name, tab in (("kingdom", king), ("niche", niche)):
        if tab["counts"] != views[name]["counts"] or sum(tab["counts"].values()) != len(leaves):
            raise SystemExit(f"{name}: ring counts differ from the leaf table")
    track_colours = s14.track_colour_checks(niche)       # tracks vs the ADJACENT ring (niche): step 14's floors
    niche_checks = niche_ring_checks(king, niche)
    structs = la.structure_leaves(df)
    # structural clusters: leaf table vs step 09's member table (and the file)
    clist = load_cluster_list(sc_path, cfg)              # 2026-12-02: one row per protein (upi, Cluster_ID)
    sc_facts, clusters = clist.facts, clist.clusters
    mt = read_csv_table(RESULTS / "tables" / "structural_cluster_members_on_trees.csv")
    if sorted(mt["member"]) != sorted(m for c in clusters for m in c["members"]):
        raise SystemExit("member table does not match the cluster file: re-run step 09")
    sm = la.struct_markers(df, mt, tree)                 # raises if leaf table and member table disagree
    lc = leaf_clusters(df)
    m09 = json.loads((MANIFESTS / f"09_tree_annotations_{tree}.json").read_text(encoding="utf-8"))
    if len(lc) != m09["stats"]["structural_clusters"].get("leaves_with_cluster", len(lc)) \
            or len(lc) != len(sm["kind"]):
        raise SystemExit("leaves with a structural cluster differ from step 09's manifest / member table")
    n_dom = Counter(c for c in lc.values() if c != SEVERAL)
    if dict(n_dom) != {c: n for c, n in sm["members_placed"].items()}:
        raise SystemExit(f"clustered leaves per cluster {dict(n_dom)} != domains placed {dict(sm['members_placed'])}")
    lab_lc, lab_n_dom, lab_facts, alt, n_not_in, shown = lc, n_dom, sc_facts, None, 0, None
    if unique:     # 2026-12-10: leaf -> cluster of the chosen clustering through step 09's member table (as step 14c)
        alt = load_clustering(args.clustering, cfg)
        leaf_of_member = {m.lower(): lf for m, lf in zip(mt["member"], mt[f"leaf_{tree}"])}
        lc_u = {}
        for m in alt.members:
            lf = leaf_of_member.get(m.lower())
            if not lf or lf in lc_u or lf not in lab_lc:
                raise SystemExit(f"{args.clustering}: member {m}: no tree leaf in step 09's member table, two members "
                                 "on one leaf, or not a domain leaf of the lab list")
            lc_u[lf] = alt.cluster(m)
        for lf in lab_lc:
            if lf not in lc_u:
                lc_u[lf] = NOT_IN
                n_not_in += 1
        if n_not_in != alt.facts.get("n_lab_members_not_in_clustering", 0):
            raise SystemExit(f"{args.clustering}: {n_not_in} domain leaves not in the clustering, the loader says "
                             f"{alt.facts.get('n_lab_members_not_in_clustering')}")
        lc = lc_u
        n_dom = Counter(c for c in lc.values() if c not in (SEVERAL, NOT_IN))
        if dict(n_dom) != alt.counts:
            raise SystemExit(f"{args.clustering}: domains per cluster on the leaves != the loader's members per cluster")
        shown = sorted((c for c, k in alt.counts.items() if k >= min_size), key=lambda c: (-n_dom[c], c))
        if not shown:
            raise SystemExit(f"no cluster of {args.clustering} has >= {min_size} members")
        sc_facts = alt.facts
        BRANCH_KEY_TITLE = f"Branch colour: {alt.label} cluster with ≥ {min_size} domains (number at the clade)"
        log.info("UNIQUE mode: %s (%s), %d clusters, %d members; %d clusters with >= %d members (%d domains); %d "
                 "smaller (%d domains); %d domain leaves of the lab list not in the clustering", args.clustering,
                 alt.label, len(alt.counts), len(alt.members), len(shown), min_size,
                 sum(alt.counts[c] for c in shown), len(alt.counts) - len(shown),
                 sum(k for c, k in alt.counts.items() if c not in set(shown)), n_not_in)

    # 2. figure (step 14's pieces, same order as step 14); branch rule, places and colours on the drawn tree
    font = Font(log)
    rc = setup_matplotlib(font, STEP)
    circos, tv, order, sector = s14.init_tree(mid_nwk)
    out_all = strict_categories(tv.tree, lc, order)
    places = cluster_places(tv.tree, out_all, order)
    if set(places) != set(n_dom):
        raise SystemExit("clusters with places != clusters on leaves")
    ranked = sorted(n_dom, key=lambda c: (-n_dom[c], c))
    top = shown if unique else ranked[:N_COLOURED_MAX]
    rel_of = {(a, b): pair_relation(places[a], places[b]) for a in top for b in top if a != b}
    if unique:     # every shown cluster, each its own colour (module docstring)
        pool, same_family = colour_pool_unique()
        asg = assign_colours_unique(shown, rel_of, pool, same_family)
        coloured = list(shown)
    else:
        pool = colour_pool()
        asg = assign_colours(ranked, rel_of, pool)
        coloured = ranked[:asg["n"]]
    colour_of = {c: pool[k]["hex"] for c, k in asg["assignment"].items()}
    if unique and (len(set(colour_of.values())) != len(coloured) or set(colour_of) != set(shown)):
        raise SystemExit("UNIQUE mode: not every shown cluster has its own colour")
    pairs = pair_table(coloured, colour_of, rel_of, unique=unique)
    rule = branch_rule(tv.tree, lc, out_all, set(coloured))
    if rule["leaves_coloured"] != sum(n_dom[c] for c in coloured):
        raise SystemExit("strict rule: leaves coloured != domains of the coloured clusters")
    if Counter(rule["branch"][id(n)] for n in rule["maximal"]) != Counter({c: len(places[c]) for c in coloured}):
        raise SystemExit("maximal coloured nodes per cluster != places")
    n_file = clist.counts                                           # the list's rows per cluster (2026-12-02: no Count)
    n_mt = Counter(int(c) for c in mt["structural_cluster"])        # rows of step 09's member table per cluster
    if n_file != dict(n_mt):
        raise SystemExit("in-cluster counts: the cluster list's rows per cluster != step 09's member table")
    if unique:
        n_file = alt.counts
    if set(n_dom) - set(n_file) or any(n_dom[c] > n_file[c] for c in n_dom):
        raise SystemExit("domains on the tree exceed the cluster list's rows per cluster")
    off_tree = off_tree_breakdown(mt, tree)
    if off_tree["on_tree"] != sum(lab_n_dom.values()):
        raise SystemExit("member table: domains on the tree != leaves with a cluster")
    if unique:
        small = [c for c in n_file if c not in set(coloured)]
        branch_entries = branch_key_entries(
            coloured, colour_of, n_dom, n_file, not_in=n_not_in, what="clustering",
            others_label=f"{len(small)} smaller clusters (< {min_size} domains)")
    else:
        branch_entries = branch_key_entries(coloured, colour_of, n_dom, n_file)
    nodes_per_colour = colour_lines(tv, rule, colour_of)
    ring_runs = s14.add_motility_tracks(sector, order, mot)
    ring_runs["niche"] = s14.add_ring(sector, order, niche["rows"], RING_NICHE_R)
    ring_runs["kingdom"] = s14.add_ring(sector, order, king["rows"], RING_KINGDOM_R)
    unit_guess = ((width_mm - 2 * s14.MARGIN_MM) * MM / 2) / s14.R_OUTER
    g = page_layout(font, mot, king, niche, branch_entries, structs, width_mm,
                    (s14.TREE_R[1] - s14.TREE_R[0]) / tv.max_tree_depth * unit_guess,
                    (KEY_HEAD_ALL_ON_TREE,) if all_on_tree(n_dom, n_file) else None)
    p = s14.place_circle(circos, g)
    ax, unit = p["ax"], g["unit_pt"]
    s14.draw_track_key(ax, g["kl_in"], *g["pos_in"])
    draw_key(ax, g["kl_n"], *g["pos_n"])
    draw_key(ax, g["kl_k"], *g["pos_k"])
    draw_branch_key(ax, g["kl_b"], *g["pos_b"])
    draw_key(ax, g["skl"], *g["pos_struct"])
    bar_x = draw_scalebar(ax, *g["pos_bar"], g["sl"])
    fills, labels, spts = s14.add_structures(p, tv, structs, font, g)
    c_labels = cluster_labels(p, tv, places, coloured, labels, spts, font, g)
    labelled = Counter()
    for lb in c_labels:
        labelled[lb["cluster"]] += lb["places"]
    if dict(labelled) != {c: len(places[c]) for c in coloured}:
        raise SystemExit(f"labelled places {dict(labelled)} != places of the coloured clusters")
    label_rings = [(n, t, k, r) for n, t, k, r in CAT_RINGS] + list(s14.TRACKS)
    ring_labels = s14.draw_track_labels(ax, sector, p["to_page"], unit, font, len(order), rings=label_rings)
    slivers = s14.track_slivers(mot, order, sector, p["to_page"])
    res = {"fig": p["fig"], "pax": p["pax"], "tv": tv, "order": order, "runs": ring_runs, "g": g, "bar_x": bar_x,
           "centre_pt": (p["cx"], p["cy"]), "sector": sector}
    if len(order) != len(leaves) or set(order) != set(leaves) or len(set(order)) != len(order):
        raise SystemExit("ring order does not contain every leaf exactly once")

    # 3. checks of the drawing
    chk = s14.check_drawing(res, t_mid, mot, None, len(leaves), p["fig"].dpi,
                            rings_spec=[("niche", RING_NICHE_R, niche), ("kingdom", RING_KINGDOM_R, king)])
    for name, kl in (("niche", g["kl_n"]), ("kingdom", g["kl_k"])):
        key_counts = {e["colour"].upper(): e["n"] for c in kl["spec"] for e in c["entries"]}
        if key_counts != chk["rings"][name]["leaves_per_colour"] or sum(key_counts.values()) != len(leaves):
            raise SystemExit(f"{name} key counts differ from the ring")
    key_tracks = {name: dict(zip(s14.STATES, ns)) for (name, *_), (_, ns) in zip(s14.TRACKS, g["kl_in"]["rows"])}
    if key_tracks != {n: t["leaves_per_state"] for n, t in chk["tracks"].items()}:
        raise SystemExit("motility key differs from the drawn tracks")
    key_b = {e["label"]: (e["in_cluster"], e["on_tree"]) for c in g["kl_b"]["spec"] for e in c["entries"]}
    if any(key_b[f"Cluster {c}"] != (n_file[c], n_dom[c]) for c in coloured) \
            or sum(v[0] or 0 for v in key_b.values()) != sc_facts["n_members"] \
            or sum(v[1] or 0 for v in key_b.values()) != sum(n_dom.values()):
        raise SystemExit("branch key counts differ from the rule")
    lines = drawn_branch_lines(p["pax"])
    coloured_drawn = Counter()
    for (col, lw), n in lines.items():
        if col != s14.BRANCH_COLOUR.upper():
            if abs(lw - BRANCH_COLOURED_PT) > 1e-6:
                raise SystemExit(f"coloured branch line {col} drawn {lw} pt")
            coloured_drawn[col] += n
    if dict(coloured_drawn) != {c: 2 * n for c, n in nodes_per_colour.items()}:
        raise SystemExit(f"coloured branch lines {dict(coloured_drawn)} != 2 x coloured nodes {nodes_per_colour}")
    n_lines = sum(lines.values())
    if n_lines != 2 * (sum(1 for _ in tv.tree.find_clades()) - 1):
        raise SystemExit(f"{n_lines} branch lines for {sum(1 for _ in tv.tree.find_clades()) - 1} branches")
    fp = s14.layout_fingerprint({"order": order, "pax": p["pax"], "g": g, "centre_pt": res["centre_pt"]})
    m14 = json.loads((MANIFESTS / f"{S14_STEP}.json").read_text(encoding="utf-8"))
    fp14 = m14["stats"].get("layout_fingerprint")
    if fp != fp14:
        diff = {k: (fp.get(k), (fp14 or {}).get(k)) for k in set(fp) | set(fp14 or {})
                if fp.get(k) != (fp14 or {}).get(k)}
        raise SystemExit(f"not the same picture as step 14 (re-run step 14 first?): {diff}")
    rootings = compare_rootings(tv.tree, rule["branch"], nwk, lc, leaves, set(coloured))
    branch_cols = {f"cluster {c}": colour_of[c] for c in coloured}
    colours = colour_report(king, niche, branch_cols)
    log.info("rings %s; tracks %s; scale %s", chk["rings"], {k: v["leaves_per_state"] for k, v in chk["tracks"].items()},
             {k: chk["scale"][k] for k in ("scalebar_value", "pt_per_subst_measured")})
    log.info("strict rule: %d clusters coloured of %d (objective %.3f), %d leaves coloured; places %s; labels %d; "
             "rootings %s", len(coloured), len(n_dom), asg["objective"], rule["leaves_coloured"],
             {c: len(places[c]) for c in coloured}, len(c_labels), rootings)

    # 4. files
    out_dir = RESULTS / "figures"
    out = {ext: out_dir / f"{basename}.{ext}" for ext in ("svg", "png")}
    out_legend = out_dir / f"{basename}_legend.txt"
    px = save_outputs(p["fig"], out, g["W"], g["H"], basename, STEP)
    ver = verify_outputs(out, g["W"], g["H"], px,
                         s14.track_key_texts(g["kl_in"]) + key_texts(g["kl_n"]) + key_texts(g["kl_k"])
                         + branch_key_texts(g["kl_b"]) + key_texts(g["skl"]) + [g["sl"]["label"]]
                         + [lb["text"] for lb in labels] + [lb["text"] for lb in ring_labels]
                         + [lb["text"] for lb in c_labels])
    png_tracks = s14.png_track_check(out["png"], slivers, g["W"], g["H"], px)
    expect = dict(fills)
    for e in [e for c in g["skl"]["spec"] for e in c["entries"]]:
        expect[e["colour"].upper()] = expect.get(e["colour"].upper(), 0) + 1
    ver["svg_markers_per_colour"] = svg_use_colours(out["svg"])
    if ver["svg_markers_per_colour"] != expect or len(spts) != len(structs):
        raise SystemExit(f"structure circles in the SVG {ver['svg_markers_per_colour']} != expected {expect}")
    log.info("verified: %s", {k: ver[k] for k in ("svg_width_pt", "svg_height_pt", "png_width_px", "png_height_px")})
    colour_table, uq = None, None
    if unique:     # 2026-12-10: the drawn colours read back from the SVG, then the colour table (single colour source)
        svg_text = out["svg"].read_text(encoding="utf-8").lower()
        missing = [c for c in coloured if f"stroke: {colour_of[c].lower()}" not in svg_text]
        if missing:
            raise SystemExit(f"SVG: no branch stroke in the colour of clusters {missing}")
        ver["svg_branch_colours_found"] = {str(c): colour_of[c] for c in coloured}
        colour_table = Path(str(COLOUR_TABLE).format(key=args.clustering, n=min_size))
        uq = write_colour_table(colour_table, args.clustering, alt, min_size, coloured, colour_of, n_file, n_dom,
                                places, asg, pool, pairs, ranked)
        log.info("colour table %s: %d clusters, %d unique colours; pairs below their requirement %d (worst normal dE "
                 "%.1f, worst CVD dE %.1f)", rel(colour_table), len(coloured), len(set(colour_of.values())),
                 len(uq["below"]), uq["worst_normal"]["dE_normal"], uq["worst_cvd"]["dE_cvd"])

    # 5. legend
    fc = pd.read_csv(RESULTS / "funnel" / "funnel_counts.tsv", sep="\t")
    m07 = json.loads((MANIFESTS / "07_funnel_filter.json").read_text(encoding="utf-8"))
    m08 = json.loads((MANIFESTS / f"08_msa_tree_{tree}.json").read_text(encoding="utf-8"))
    m03b = json.loads((MANIFESTS / "03b_local_psiblast.json").read_text(encoding="utf-8"))
    common = s14.legend_common(cfg, tree, mot, s14.reference_set(), fc, m07, m08, m03b, m11)
    table = la.leaf_table_path(tree, cfg)
    cl_info = {"coloured": coloured, "n_dom": n_dom, "places": places, "n_file": n_file, "off_tree": off_tree}
    if unique:
        far = [r for r in pairs if r["class"] == FAR]
        far_below = [r for r in far if not r["meets_requirement"]]
        cl_info["unique"] = {
            "label": alt.label, "method": alt.method.split(" (lab")[0], "file_name": alt.path.name,
            "file": rel(alt.path), "sha256": alt.facts["sha256"], "n_clusters": len(n_file),
            "n_members": sum(n_file.values()), "n_lab": len(lab_lc), "not_in": n_not_in, "min_size": min_size,
            "n_shown": len(coloured), "shown_domains": sum(n_file[c] for c in coloured),
            "n_small": len(n_file) - len(coloured), "small_domains": sum(k for c, k in n_file.items()
                                                                       if c not in set(coloured)),
            "far_pairs": len(far), "far_below": len(far_below),
            "far_worst_normal": min(r["dE_normal"] for r in far) if far else float("nan"),
            "far_worst_cvd": min(r["dE_cvd"] for r in far) if far else float("nan"),
            "colour_table": rel(colour_table)}
    legend = build_legend(cfg, tree, common, mot, king, niche, rule, mt, sc_path, sc_facts, g["sl"]["label"],
                          mid_nwk, nwk, table.name, structs, cl_info)
    out_legend.write_text(legend, encoding="utf-8")

    # 6. manifest
    others = [c for c in n_dom if c not in set(coloured)]
    per_cluster = {str(c): {"domains_in_file": n_file[c], "domains_on_leaves": n_dom[c], "places": len(places[c]),
                            "clades_ge2_leaves": sum(pl["leaves"] >= 2 for pl in places[c]),
                            "single_leaves": sum(pl["leaves"] == 1 for pl in places[c]),
                            "angular_range_deg": [round(min(pl["deg0"] for pl in places[c]), 2),
                                                  round(max(pl["deg1"] for pl in places[c]), 2)],
                            "colour": colour_of.get(c), "rank": ranked.index(c) + 1}
                   for c in ranked}
    stats = {"n_leaves": len(leaves), "layout_fingerprint": fp, "same_picture_as_step14": True,
             "rings": chk["rings"], "tracks": chk["tracks"], "track_states": mot["counts"],
             "runs": {k: len(v) for k, v in ring_runs.items()}, "scale_check": chk["scale"],
             "ring_labels": ring_labels, "png_track_check": png_tracks, "track_colours_vs_adjacent_ring": track_colours,
             "niche_ring_checks": niche_checks, "colour_dE": colours,
             "structural_clusters": {
                 "file": {**sc_facts, "sha256": sha256_file(sc_path)} if not unique else dict(sc_facts),
                 "member_status": dict(Counter(mt[f"status_{tree}"])),
                 "leaves_with_cluster": len(lc), "leaves_with_several_clusters": sum(v == SEVERAL for v in lc.values()),
                 "clusters_on_leaves": len(n_dom), "coloured_clusters": coloured,
                 "colour_assignment": {"objective": asg["objective"],
                                       "objective_interleaved": asg["objective_interleaved"],
                                       "searches": asg["searches"],
                                       "colours": {str(c): colour_of[c] for c in coloured},
                                       "pairs_dE_below_20": [r for r in pairs if r["dE_normal"] < 20],
                                       "closest_pairs": sorted(pairs, key=lambda r: r["dE_normal"])[:10],
                                       "pairs_by_class": dict(Counter(r["class"] for r in pairs)),
                                       "interleaved_or_near_pairs": [r for r in pairs if r["class"] != FAR]},
                 "pair_relations_top": {f"{a}-{b}": {k: (round(v, 2) if isinstance(v, float) else v)
                                                     for k, v in r.items()}
                                        for (a, b), r in rel_of.items() if a < b},
                 "per_cluster": per_cluster,
                 "not_coloured": {"clusters": len(others), "domains": sum(n_dom[c] for c in others),
                                  "places": sum(len(places[c]) for c in others),
                                  "clusters_in_file": len([c for c in n_file if c not in set(coloured)]),
                                  "domains_in_file": sum(n for c, n in n_file.items() if c not in set(coloured))},
                 "domains_in_file_per_cluster": {str(c): n for c, n in sorted(n_file.items())},
                 "domains_not_on_tree": off_tree,
                 "leaves_coloured": rule["leaves_coloured"],
                 "coloured_nodes": rule["n_coloured_nodes"], "branch_lines_per_colour": dict(coloured_drawn),
                 "largest_coloured_clades": rule["clades"][:TOP_LARGE_CLADES],
                 "structure_labels": {"n": len(labels), "with_leader": sum(lb["leader"] for lb in labels),
                                      "crossings": sum(lb.get("crossings", 0) for lb in labels)},
                 "labels": {"n": len(c_labels), "with_leader": sum(lb["leader"] for lb in c_labels),
                            "crossings": sum(lb.get("crossings", 0) for lb in c_labels),
                            "per_cluster": dict(Counter(lb["cluster"] for lb in c_labels))},
                 "rule_check": rule["check"], "rootings_compared": rootings},
             "verification": ver,
             "structures": {lf: {k: r[k] for k in ("status", "colour", "short")} for lf, r in sorted(structs.items())}}
    nearest_track = min(v for d in track_colours["vs_phylum_ring"].values() for v in d.values())
    params = {"tree": tree, "newick_drawn": rel(mid_nwk), "newick_unrooted": rel(nwk), "width_mm": width_mm,
              "geometry_from": f"scripts/{S14_STEP}.py (init_tree, R_OUTER, TREE_R, START/END_DEG)",
              "rings_outer_to_inner": {"kingdom": RING_KINGDOM_R, "niche": RING_NICHE_R,
                                       **{f"motility_{n}": r for n, *_, r in s14.TRACKS}},
              "ring_order_reason": f"tracks next to the tree as in step 14; niche next to the tracks (min normal-vision "
                                   f"dE niche vs track colours {nearest_track}; kingdom vs absent red 12.6); niche "
                                   "colours >= 15 normal / >= 8 CVD from kingdom and track colours (niche_ring_checks)",
              "branch_rule": "STRICT (USER 2026-11-29 'leaves without domain do stop the color'): "
                             "lib.leaf_annotations.junction_branch_categories on the drawn (midpoint) tree; categories "
                             "= cluster numbers, 'no cluster' and 'several clusters' uncoloured and blocking",
              "colour_assignment": {"palette": "lib.leaf_annotations.STRUCT_CLUSTER_COLOURS",
                                    "n_coloured_max": N_COLOURED_MAX, "ranking": "domains on tree leaves, then number",
                                    "rule": "team lead 2026-11-29 after USER on clusters 2 and 4 'seem like the same "
                                            "cluster. this is too close of a color and distance on the tree' (replaces "
                                            "the close/far rule: close = Hausdorff <= 15 deg, dE >= 8 / CVD >= 4)",
                                    "classes": {
                                        INTERLEAVED: f"arcs covering the two clusters' places overlap (on the circle) "
                                                     f"or smallest place-to-place gap < {INTERLEAVE_GAP_DEG:g} deg",
                                        NEAR: f"not interleaved, Hausdorff angular distance of the places <= "
                                              f"{CLOSE_DEG:g} deg",
                                        FAR: f"Hausdorff > {CLOSE_DEG:g} deg"},
                                    "requirements": {c: {"dE_normal": REQ[c][0], "dE_cvd": REQ[c][1],
                                                         "same_hue_family_allowed": SAME_FAMILY_OK[c]} for c in REQ},
                                    "objective": "stage 1: worst interleaved-pair score maximised (all pairs >= their "
                                                 "requirement); stage 2: worst score over all pairs maximised with the "
                                                 "interleaved pairs held at their optimum",
                                    "search": f"branch and bound, budget {BNB_BUDGET} nodes"},
              "branch_colours": {"palette": la.STRUCT_CLUSTER_COLOURS, "neutral": s14.BRANCH_COLOUR,
                                 "neutral_pt": s14.BRANCH_PT, "coloured_pt": BRANCH_COLOURED_PT,
                                 "coloured_zorder": BRANCH_COLOURED_Z},
              "labels": {"size_pt": CLUSTER_LABEL_PT, "group_mm": GROUP_MM},
              "structure_markers": __import__("lib.figure_kit", fromlist=["x"]).STRUCT_MARKER_PARAMS,
              "structure_clusters_file": rel(sc_path), "leaf_table": rel(table), "font_family_used": font.family, **rc,
              "software": {"pycirclize": pycirclize.__version__, "matplotlib": matplotlib.__version__,
                           "numpy": np.__version__, "pandas": pd.__version__}}
    inputs = [mid_nwk, nwk, tdir / "leaf_map.tsv", table, RESULTS / "tables" / "structural_cluster_members_on_trees.csv",
              sc_path, ROOT / cfg["motility_annotation"]["table"], RESULTS / "annotation" / "neighbourhood_genes.tsv",
              INTERIM / "reference_neighbourhood_proteins.tsv", INTERIM / "reference_neighbourhood_proteins.fasta",
              RESULTS / "funnel" / "funnel_counts.tsv", MANIFESTS / "07_funnel_filter.json",
              MANIFESTS / f"08_msa_tree_{tree}.json", MANIFESTS / "03b_local_psiblast.json",
              MANIFESTS / "11_archaellin_motility_table.json", MANIFESTS / f"09_tree_annotations_{tree}.json",
              MANIFESTS / f"{S14_STEP}.json", CONFIG_PATH]
    notes = ["USER 2026-11-29: circular tree with kingdom, niche, the three motility tracks (green/red/white) and "
             "structural clusters as BRANCH colours, no structural-cluster ring.",
             "USER 2026-11-29 'leaves without domain do stop the color': strict junction rule (was: unclustered leaves "
             "transparent, 2,463 leaves coloured).",
             "USER 2026-11-29 'multiple cluster colors that look very similar' (tab20 pairs) and 'clusters that are close "
             "to eachother on the tree will have the closer the color': STRUCT_CLUSTER_COLOURS assigned by tree "
             "position; cluster-number labels; key with domains (the 'places' column was dropped at the user's request "
             "on 2026-11-29).", "USER 2026-11-29 'unknown and no data should be the same niche category': step 09 writes "
             "niche Unknown for the leaves without an NCBI record; no niche 'no data' row.",
             "2026-11-29: new niche colours (lib.tree_helpers.NICHE_COLOURS); motility tracks follow step 11's window "
             "rule for all three criteria (step 14).",
             "USER 2026-12-02: new structural-cluster list (input/archellins_280plus_table_filtered.xlsx, 96 clusters, "
             "430 members, all tree leaves; numbers not comparable with the 117-cluster file); colours re-assigned by "
             "the same rule; key with plain domain counts and a note that every member is on the tree.",
             "Same picture as step 14's SuppFig_archaellin_tree_circular (layout fingerprint checked).",
             "SVG + PNG only (no PDF)."]
    outputs = [*out.values(), out_legend]
    if unique:     # 2026-12-10: another clustering / minimum size, one colour per cluster (module docstring)
        far = [r for r in pairs if r["class"] == FAR]
        stats["unique_mode"] = {
            "clustering": args.clustering, "label": alt.label, "file": rel(alt.path), "sha256": alt.facts["sha256"],
            "n_clusters": len(n_file), "n_members": sum(n_file.values()), "min_cluster_size": min_size,
            "n_clusters_shown": len(coloured), "domains_shown": sum(n_file[c] for c in coloured),
            "n_clusters_below_min_size": len(n_file) - len(coloured),
            "domains_below_min_size": sum(k for c, k in n_file.items() if c not in set(coloured)),
            "lab_list": {"file": rel(sc_path), "sha256": lab_facts["sha256"], "n_members": lab_facts["n_members"],
                         "n_clusters": lab_facts["n_clusters"]},
            "lab_domains_not_in_clustering": n_not_in, "unique_colours": len(set(colour_of.values())),
            "palette": {"name": "lib.leaf_annotations.STRUCT_CLUSTER_COLOURS_UNIQUE",
                        "colours": list(la.STRUCT_CLUSTER_COLOURS_UNIQUE),
                        "hue_family_deg": la.STRUCT_UNIQUE_HUE_FAMILY_DEG,
                        "search_script": "scripts/cluster_palette_search_20261210.py"},
            "colour_table": {"path": rel(colour_table), "rows": uq["rows"], "sha256": uq["sha256"]},
            "requirements_all_met": not uq["below"],
            "pairs_below_requirement": {"n": len(uq["below"]), "by_class": dict(Counter(r["class"] for r in uq["below"])),
                                        "pairs": sorted(uq["below"], key=lambda r: r["score"])},
            "worst_by_class": asg["worst_by_class"], "held": asg["held"],
            "worst_pair_normal": uq["worst_normal"], "worst_pair_cvd": uq["worst_cvd"],
            "far_pairs_same_hue_family": [f"{r['a']}-{r['b']}" for r in far if r["same_family"]],
            "n_pairs": len(pairs), "pairs_all": pairs}
        params["colour_assignment"] = {
            **params["colour_assignment"], "palette": "lib.leaf_annotations.STRUCT_CLUSTER_COLOURS_UNIQUE",
            "n_coloured_max": None, "mode": "UNIQUE (2026-12-10): every cluster with >= min_cluster_size members, "
                                            "each its own colour; N fixed",
            "requirements": {c: {"dE_normal": REQ[c][0], "dE_cvd": REQ[c][1],
                                 "same_hue_family_allowed": SAME_FAMILY_OK_UNIQUE[c]} for c in REQ},
            "hue_family": f"OKLCH hues closer than {la.STRUCT_UNIQUE_HUE_FAMILY_DEG:g} deg",
            "objective": "stage 1: worst interleaved-pair score maximised; stage 2: worst near-pair score maximised "
                         "(interleaved held at min(optimum, 1)); stage 3: worst score over all pairs maximised (both "
                         "held); a pair below its requirement is kept and reported, no cluster dropped"}
        params.update({"clustering": args.clustering, "min_cluster_size": min_size,
                       "clustering_file": rel(alt.path)})
        params["branch_colours"] = {**params["branch_colours"], "palette": list(la.STRUCT_CLUSTER_COLOURS_UNIQUE)}
        inputs.append(alt.path)
        outputs.append(colour_table)
        notes.append("USER 2026-12-10: 'I need the trees that show the clusters to use the MMS->foldseek clustering "
                     "with a cutoff of >=4 domains per cluster in an svg format ... I want a pie chart of these clusters "
                     "using the same colors as the tree annotations': UNIQUE mode, every shown cluster its own colour; "
                     f"colour table {rel(colour_table)} (single colour source of 14b, 14g and the nt-vs-aa plot).")
    write_step_manifest(step_name, params=params, inputs=inputs, outputs=outputs, stats=stats, notes=notes)
    log.info("wrote %s", ", ".join(rel(x) for x in outputs))


if __name__ == "__main__":
    main()
