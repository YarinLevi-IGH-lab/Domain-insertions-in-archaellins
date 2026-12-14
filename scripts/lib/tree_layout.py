"""Unrooted tree layout (steps 14b, 14c): equal-angle (+ optional exact-sector equal-daylight), crossing check, rotation.

Algorithm (moved here from step 14 on 2026-11-23; numbers below are for helix_all)
  1. Equal-angle layout (Felsenstein, Inferring Phylogenies, 2004; PHYLIP drawtree; iTOL's unrooted mode), started at
     the Newick's root node, which for a FastTree tree is the basal trifurcation (it implies no root): each subtree
     gets an angular wedge proportional to its number of leaves, and each node is placed at its branch length along
     the middle of its wedge. Such a drawing has no crossing branches.
  2. Equal-daylight passes (Felsenstein; PHYLIP drawtree), internal nodes in preorder: the subtrees around a node (each
     child's subtree and the rest of the tree) are rotated rigidly about it so that the empty angles ("daylight")
     between them are equal; the rest of the tree stays fixed. The angular sector of each subtree is computed exactly:
     the angles of its nodes, seen from the node, are unwrapped along its branches (each branch subtends less than
     180 degrees), so the sectors after rotation are disjoint and the drawing stays free of crossings (counted by
     crossings()). A node is left as it is when a sector wraps around it, when the sectors overlap or leave no
     daylight, or when another node coincides with it (zero-length branches). A first version that took the sectors
     from the node angles only produced 1-2 crossing branches from the second pass on.
     DEFAULT: NO PASSES (DAYLIGHT_PASSES = 0, pure equal-angle, user 2026-11-23). Passes at every node opened the
     small forks near the tips to 60-100 degrees (Y-shapes): angle between the two branches of forks with a leaf or
     <= 5 leaves below, helix_all, 3 passes: median 0.60, 95th percentile 7.3 degrees, 0.7% > 30 degrees; pure
     equal-angle: 0.11 / 0.41 degrees, 0.1% (archaellin 3 passes 13.1 deg / 1.2%, equal-angle 0.98 deg / 0.1%).
     Passes restricted to deep nodes (min_leaves: every subtree around the node has >= max(50, 1% of the leaves)
     leaves) leave the tips as in equal-angle and changed the crowding little (tips within 0.3 mm of another tip,
     helix_all: equal-angle 55.5%, deep-node passes 55.0%, all-node 3 passes 46.1%), so the simpler layout is used.
  3. choose_rotation(): the drawing is rotated (ROTATION_STEP_DEG steps) to the largest scale that fits the page, i.e.
     its narrowest width when the height does not limit; ties: lower height, then smaller angle.
Node arrays are in preorder (flatten()); the subtree of node i is the index range [i, end[i]).
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np

DAYLIGHT_PASSES = 0                   # default: pure equal-angle (user 2026-11-23: no odd-angled tip forks)
DEEP_MIN_LEAVES, DEEP_MIN_FRACTION = 50, 0.01   # 'auto' daylight restriction: max(50, 1% of the leaves) per subtree
ROTATION_STEP_DEG = 0.5
EPS = 1e-9                            # substitutions/site: coincident nodes
TWO_PI = 2 * math.pi


def flatten(tree) -> dict:
    """Bio.Phylo tree in preorder arrays: parent index, branch length, leaf name (None for internal nodes), subtree end
    (exclusive), children, leaves per subtree, depth (edges), and the Bio.Phylo clades themselves."""
    nodes, parent, bl = [], [], []
    stack = [(tree.root, -1)]
    while stack:
        c, p = stack.pop()
        nodes.append(c)
        parent.append(p)
        bl.append(float(c.branch_length or 0.0) if p >= 0 else 0.0)
        for ch in reversed(c.clades):
            stack.append((ch, len(nodes) - 1))
    n = len(nodes)
    parent = np.array(parent)
    children = [[] for _ in range(n)]
    for i in range(1, n):
        children[parent[i]].append(i)
    end = np.arange(1, n + 1)
    for i in range(n - 1, 0, -1):
        end[parent[i]] = max(end[parent[i]], end[i])
    nleaf = np.zeros(n, int)
    depth = np.zeros(n, int)
    for i in range(n - 1, -1, -1):
        nleaf[i] = 1 if not children[i] else sum(nleaf[c] for c in children[i])
    for i in range(1, n):
        depth[i] = depth[parent[i]] + 1
    bl = np.array(bl)
    if (bl < 0).any():
        raise SystemExit(f"{int((bl < 0).sum())} negative branch lengths in the Newick")
    names = [c.name if c.is_terminal() else None for c in nodes]
    return {"n": n, "parent": parent, "bl": bl, "children": children, "end": end, "nleaf": nleaf, "depth": depth,
            "name": names, "clades": nodes, "n_root_children": len(tree.root.clades),
            "leaf_idx": np.array([i for i, nm in enumerate(names) if nm is not None])}


def equal_angle(T: dict) -> np.ndarray:
    """Equal-angle layout from the root node; returns node positions (substitutions/site)."""
    n = T["n"]
    P = np.zeros((n, 2))
    w_start, w_size = np.zeros(n), np.zeros(n)
    w_size[0] = TWO_PI
    for v in range(n):
        a = w_start[v]
        for c in T["children"][v]:
            w = w_size[v] * T["nleaf"][c] / T["nleaf"][v]
            th = a + w / 2
            P[c] = P[v] + T["bl"][c] * np.array([math.cos(th), math.sin(th)])
            w_start[c], w_size[c] = a, w
            a += w
    return P


def daylight_pass(T: dict, P: np.ndarray, min_leaves: int = 0) -> dict:
    """One equal-daylight pass over the internal nodes in preorder (P is changed in place). Angles seen from node v are
    unwrapped along the branches; path sums from the root by pointer jumping: for a child subtree c the unwrapped
    angles are S[c:end[c]] - S[c], for the rest of the tree S - S[parent(v)]."""
    n, end, parent, children = T["n"], T["end"], T["parent"], T["children"]
    anc0 = parent.copy()
    anc0[0] = 0
    n_jump = int(math.ceil(math.log2(max(2, int(T["depth"].max()))))) + 1
    st = {"adjusted": 0, "skipped_small_subtree": 0, "skipped_coincident_node": 0, "skipped_sector_wraps": 0,
          "skipped_no_daylight": 0, "skipped_sectors_overlap": 0, "max_abs_rotation_deg": 0.0,
          "sum_abs_rotation_deg": 0.0}
    n_leaves = int(T["nleaf"][0])
    for v in range(n):
        ch = children[v]
        if not ch:
            continue
        # deep nodes only: every subtree around v (children and, except at the root, the rest of the tree)
        sizes = [int(T["nleaf"][c]) for c in ch] + ([n_leaves - int(T["nleaf"][v])] if v != 0 else [])
        if min(sizes) < min_leaves:
            st["skipped_small_subtree"] += 1
            continue
        d = P - P[v]
        r = np.hypot(d[:, 0], d[:, 1])
        r[v] = np.inf
        if r.min() <= EPS:
            st["skipped_coincident_node"] += 1
            continue
        ang = np.arctan2(d[:, 1], d[:, 0])
        delta = np.zeros(n)
        delta[1:] = np.mod(ang[1:] - ang[parent[1:]] + math.pi, TWO_PI) - math.pi
        S, A = delta.copy(), anc0.copy()
        for _ in range(n_jump):
            S, A = S + S[A], A[A]
        subs = []                     # (first node of a rotatable child subtree, or None for the rest; start; extent)
        if v != 0:
            p = parent[v]
            rel_ang = np.concatenate([S[:v], S[end[v]:]]) - S[p]
            subs.append((None, ang[p] + rel_ang.min(), rel_ang.max() - rel_ang.min()))
        for c in ch:
            rel_ang = S[c:end[c]] - S[c]
            subs.append((c, ang[c] + rel_ang.min(), rel_ang.max() - rel_ang.min()))
        if any(e >= TWO_PI - 1e-9 for _, _, e in subs):
            st["skipped_sector_wraps"] += 1
            continue
        total = sum(e for _, _, e in subs)
        if total >= TWO_PI - 1e-9:
            st["skipped_no_daylight"] += 1
            continue
        _, s0, e0 = subs[0]                       # the first sector stays fixed
        rel_start = [(s - (s0 + e0)) % TWO_PI for _, s, _ in subs]
        order = sorted(range(1, len(subs)), key=lambda i: rel_start[i])
        cur, ok = 0.0, True
        for i in order:
            if rel_start[i] < cur - 1e-9:
                ok = False
                break
            cur = rel_start[i] + subs[i][2]
        if not ok or cur > TWO_PI - e0 + 1e-9:
            st["skipped_sectors_overlap"] += 1
            continue
        day = (TWO_PI - total) / len(subs)
        new_start = s0 + e0 + day
        for i in order:
            c, s, e = subs[i]
            dl = (new_start - s + math.pi) % TWO_PI - math.pi
            if abs(dl) > 1e-12:
                cs, sn = math.cos(dl), math.sin(dl)
                q = P[c:end[c]] - P[v]
                P[c:end[c]] = P[v] + np.column_stack([q[:, 0] * cs - q[:, 1] * sn, q[:, 0] * sn + q[:, 1] * cs])
                st["sum_abs_rotation_deg"] += abs(math.degrees(dl))
                st["max_abs_rotation_deg"] = max(st["max_abs_rotation_deg"], abs(math.degrees(dl)))
            new_start += e + day
        st["adjusted"] += 1
    st["max_abs_rotation_deg"] = round(st["max_abs_rotation_deg"], 3)
    st["sum_abs_rotation_deg"] = round(st["sum_abs_rotation_deg"], 1)
    return st


def crossings(T: dict, P: np.ndarray) -> int:
    """Number of pairs of branches that cross (branches sharing a node excluded); uniform grid of candidate pairs."""
    par = T["parent"]
    e = np.column_stack([par[1:], np.arange(1, T["n"])])
    A, B = P[e[:, 0]], P[e[:, 1]]
    lo, hi = np.minimum(A, B), np.maximum(A, B)
    org, cell = P.min(0), float(np.ptp(P, axis=0).max()) / 400
    i0, i1 = ((lo - org) // cell).astype(int), ((hi - org) // cell).astype(int)
    grid = defaultdict(list)
    for k in range(len(e)):
        for i in range(i0[k, 0], i1[k, 0] + 1):
            for j in range(i0[k, 1], i1[k, 1] + 1):
                grid[(i, j)].append(k)

    def orient(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    seen, cnt = set(), 0
    for ks in grid.values():
        for a in range(len(ks)):
            for b in range(a + 1, len(ks)):
                k1, k2 = ks[a], ks[b]
                if (k1, k2) in seen:
                    continue
                seen.add((k1, k2))
                if len({*e[k1], *e[k2]}) < 4 or (lo[k1] > hi[k2]).any() or (lo[k2] > hi[k1]).any():
                    continue
                p1, p2, p3, p4 = A[k1], B[k1], A[k2], B[k2]
                if orient(p3, p4, p1) * orient(p3, p4, p2) < 0 and orient(p1, p2, p3) * orient(p1, p2, p4) < 0:
                    cnt += 1
    return cnt


def crowded_fraction(pts: np.ndarray, r: float) -> float:
    """Share of points that have another point closer than r."""
    cells = np.floor(pts / r).astype(int)
    grid = defaultdict(list)
    for i, (a, b) in enumerate(cells):
        grid[(a, b)].append(i)
    hit = np.zeros(len(pts), bool)
    for i, (a, b) in enumerate(cells):
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                js = [j for j in grid.get((a + da, b + db), ()) if j != i]
                if js and (np.hypot(*(pts[js] - pts[i]).T) < r).any():
                    hit[i] = True
                    break
            if hit[i]:
                break
    return float(hit.mean())


def rotate(P: np.ndarray, deg: float) -> np.ndarray:
    a = math.radians(deg)
    R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    return P @ R.T


def choose_rotation(P: np.ndarray, w_avail: float, h_avail: float) -> dict:
    """Rotation with the largest drawing scale (pt per substitution/site) that fits w_avail x h_avail pt."""
    best = None
    for deg in np.arange(0.0, 180.0, ROTATION_STEP_DEG):
        Q = rotate(P, float(deg))
        w, h = float(np.ptp(Q[:, 0])), float(np.ptp(Q[:, 1]))
        s = min(w_avail / w, h_avail / h)
        key = (-round(s, 9), round(h * s, 6), float(deg))
        if best is None or key < best[0]:
            best = (key, {"deg": float(deg), "pt_per_subst": s, "w_subst": w, "h_subst": h,
                          "height_limited": h_avail / h < w_avail / w})
    return best[1]


def daylight_min_leaves(n_leaves: int, rule="auto") -> int:
    """'auto' = max(DEEP_MIN_LEAVES, DEEP_MIN_FRACTION of the leaves); an int is used as given (0 = every node)."""
    if rule == "auto":
        return max(DEEP_MIN_LEAVES, math.ceil(DEEP_MIN_FRACTION * n_leaves))
    return int(rule)


def unrooted_layout(tree, passes: int = DAYLIGHT_PASSES, min_leaves="auto", log=None) -> dict:
    """flatten + equal-angle + `passes` equal-daylight passes restricted to nodes whose subtrees all have >= min_leaves
    leaves; stops if branches cross. Returns T, P (final positions), the snapshots after each stage (for crowding
    statistics) and per-pass statistics."""
    T = flatten(tree)
    P = equal_angle(T)
    snapshots = [P.copy()]
    cross_ea = crossings(T, P)
    per_pass = []
    thr = daylight_min_leaves(int(T["nleaf"][0]), min_leaves)
    for k in range(passes):
        st = daylight_pass(T, P, min_leaves=thr)
        per_pass.append(st)
        snapshots.append(P.copy())
        if log:
            log.info("equal-daylight pass %d: %s", k + 1, st)
    cross = crossings(T, P)
    if log:
        log.info("crossing branches: equal-angle %d, after %d passes %d", cross_ea, passes, cross)
    if cross or cross_ea:
        raise SystemExit(f"layout has crossing branches (equal-angle {cross_ea}, final {cross})")
    return {"T": T, "P": P, "snapshots": snapshots, "per_pass": per_pass, "crossings_equal_angle": cross_ea,
            "crossings_final": cross, "passes": passes, "min_leaves": thr}
