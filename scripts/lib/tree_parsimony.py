"""Tree algorithms for step 26 (cut-domain tree distribution; 2026-11-30), reusable by step 27.

* parse_newick() / UnrootedTree: the FastTree tree as an undirected tree; the support of an internal node label is
  kept on its EDGE (split), so it stays correct under any rooting. Internal nodes without a label (FastTree re-attaches
  sequences that are identical in the trimmed alignment as zero-length groups without support) get support NaN.
* Rootings: rooted_at_node() (orientation only), rooted_on_edge() (root placed on an edge at distance x from its
  first end node), midpoint_root() (two farthest-leaf passes), minvar_root() (minimum variance of root-to-tip
  distances, Mai, Sayyari & Mirarab 2017, PLoS ONE 12:e0182238; closed form per edge), longest_internal_edges().
* Collapse: RootedTree(..., collapse_below=t) contracts every internal edge whose support is < t (edges without a
  support value are never contracted; the two root edges share the support of the split the root sits on). Children
  stay in input order, so leaf order (preorder) is the same with and without collapse.
* node_id(): stable name of a clade = "n<number of leaves>_<first 12 hex of sha1 over the sorted leaf names joined by
  newlines>". Depends only on the leaf set, so it can be recomputed from any rooting that has that clade.
* Patristic distances: patristic_matrix() (all leaf pairs, via the depth of the last common ancestor).
* Sankoff parsimony of a binary presence/absence character with SOFT polytomies (a multifurcation costs the minimum
  over all of its binary resolutions): for a node in state s with children k, C[s] = sum_k C_k[s] + min(0, w(s->1-s)
  + sum_k min(0, C_k[1-s] - C_k[s])) - the children that are cheaper in the other state are grouped under one new
  node with one change. For a bifurcation this gives the same tree cost as standard Sankoff. Costs are lexicographic:
  first the weighted cost (gain cost g, loss cost l), then the number of gains, encoded in one integer
  K = cost * B + gains (minimum gains among the most parsimonious reconstructions, MPRs) or K = cost * B - gains
  (maximum gains among the MPRs), B = 2**14 > any number of events. Leaves: present [INF, 0], absent [0, INF],
  unknown [0, 0] (missing data cost nothing). The state above the root is absence: a root in state 1 costs one gain.
  Vectorised over many characters (columns) and computed level by level (all nodes of equal height at once).
* brute_force_parsimony(): exhaustive reference (every binary resolution of every polytomy x every state assignment)
  for the self-tests on small trees.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from collections import deque

import numpy as np

B_LEX = 1 << 14                      # lexicographic base: cost * B + gains (gains < B always: < 2 * number of edges)
INF_K = 1 << 40                      # "impossible" leaf state (sums of up to 10^6 of them stay inside int64)


# --------------------------------------------------------------------------- #
# Newick and the unrooted tree
# --------------------------------------------------------------------------- #
def parse_newick(text: str) -> tuple[list[int], list[str], list[float]]:
    """Plain Newick (no quotes, no comments) -> parent, label, branch length per node; node 0 = the written root.
    Leaves carry their name as label, internal nodes their support label ('' if none)."""
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1]
    parent, label, blen = [-1], [""], [math.nan]

    def new(p: int) -> int:
        parent.append(p)
        label.append("")
        blen.append(math.nan)
        return len(parent) - 1

    cur, i, n = 0, 0, len(s)
    while i < n:
        c = s[i]
        if c == "(":             # opens the child list of cur: its first child
            cur = new(cur)
            i += 1
        elif c == ",":
            cur = new(parent[cur])
            i += 1
        elif c == ")":
            cur = parent[cur]
            i += 1
        elif c == ":":
            j = i + 1
            while j < n and s[j] not in ",():;":
                j += 1
            blen[cur] = float(s[i + 1:j])
            i = j
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < n and s[j] not in ",():;":
                j += 1
            label[cur] = s[i:j].strip()
            i = j
    return parent, label, blen


class UnrootedTree:
    """Undirected tree. Leaves = nodes of degree 1 that carry a name (in toy trees the written root may have degree 2;
    it is kept as an ordinary internal node). Edge e joins eu[e] (the child in the written tree) and ev[e] (its
    parent); elen = branch length (NaN -> 0), esup = support of the split (NaN if none or a terminal edge)."""

    def __init__(self, parent: list[int], label: list[str], blen: list[float]):
        n = len(parent)
        self.n = n
        children = [[] for _ in range(n)]
        for v in range(1, n):
            children[parent[v]].append(v)
        self.is_leaf = np.array([len(children[v]) == 0 for v in range(n)])
        self.name = [label[v] if self.is_leaf[v] else "" for v in range(n)]
        eu, ev, el, es = [], [], [], []
        for v in range(1, n):
            eu.append(v)
            ev.append(parent[v])
            el.append(0.0 if math.isnan(blen[v]) else max(0.0, blen[v]))
            sup = math.nan
            if not self.is_leaf[v] and label[v] != "":
                sup = float(label[v])
            es.append(sup)
        self.eu, self.ev = np.array(eu), np.array(ev)
        self.elen, self.esup = np.array(el, float), np.array(es, float)
        self.adj = [[] for _ in range(n)]            # (neighbour, edge id), in written order
        for e in range(len(eu)):
            self.adj[ev[e]].append((eu[e], e))
        for e in range(len(eu)):
            self.adj[eu[e]].insert(0, (ev[e], e))   # the parent first, then the children in written order
        self.written_root = 0
        self.leaves = [v for v in range(n) if self.is_leaf[v]]
        self.leaf_index = {self.name[v]: v for v in self.leaves}
        if len(self.leaf_index) != len(self.leaves):
            raise ValueError("duplicate leaf names")

    @classmethod
    def from_newick(cls, text: str) -> "UnrootedTree":
        return cls(*parse_newick(text))

    def internal_edge(self, e: int) -> bool:
        return not (self.is_leaf[self.eu[e]] or self.is_leaf[self.ev[e]])

    def distances_from(self, src: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Path length from src to every node, previous node and edge on the path (BFS; a tree has one path)."""
        dist = np.full(self.n, np.nan)
        prev = np.full(self.n, -1)
        pedge = np.full(self.n, -1)
        dist[src] = 0.0
        dq = deque([src])
        while dq:
            w = dq.popleft()
            for nb, e in self.adj[w]:
                if math.isnan(dist[nb]):
                    dist[nb] = dist[w] + self.elen[e]
                    prev[nb], pedge[nb] = w, e
                    dq.append(nb)
        return dist, prev, pedge


# --------------------------------------------------------------------------- #
# Rootings: (edge, x) = root on edge e at distance x from eu[e]
# --------------------------------------------------------------------------- #
def midpoint_root(ut: UnrootedTree) -> dict:
    """Midpoint of the longest leaf-to-leaf path (farthest leaf from the first leaf, then the farthest from that one;
    ties -> lowest node index)."""
    leaves = np.array(ut.leaves)
    d0, _, _ = ut.distances_from(int(leaves[0]))
    a = int(leaves[np.argmax(d0[leaves])])
    da, prev, pedge = ut.distances_from(a)
    b = int(leaves[np.argmax(da[leaves])])
    diam = float(da[b])
    half = diam / 2
    w = b
    while True:                             # walk from b towards a until the first node at <= half
        p = int(prev[w])
        if da[p] <= half:
            e = int(pedge[w])
            x_from_p = half - da[p]           # distance from p towards w
            x = x_from_p if ut.eu[e] == p else ut.elen[e] - x_from_p
            return {"edge": e, "x": float(min(max(x, 0.0), ut.elen[e])), "diameter": diam,
                    "farthest_pair": (ut.name[a], ut.name[b])}
        w = p


def split_sizes(ut: UnrootedTree) -> np.ndarray:
    """Number of leaves on the smaller side of every edge."""
    rt = rooted_at_node(ut, ut.written_root)
    n = np.zeros(ut.n)
    for v in reversed(rt["preorder"]):
        n[v] = 1.0 if ut.is_leaf[v] else sum(n[c] for c in rt["children"][v])
    N = n[ut.written_root]
    out = np.zeros(len(ut.eu))
    for e in range(len(ut.eu)):
        c = ut.eu[e] if rt["parent"][ut.eu[e]] == ut.ev[e] else ut.ev[e]
        out[e] = min(n[c], N - n[c])
    return out


def longest_internal_edges(ut: UnrootedTree, k: int, min_side: int = 2) -> list[dict]:
    """The k longest internal edges with at least min_side leaves on each side (ties -> lowest edge id); the root
    goes to the middle of each."""
    side = split_sizes(ut)
    idx = [e for e in range(len(ut.eu)) if ut.internal_edge(e) and side[e] >= min_side]
    idx.sort(key=lambda e: (-ut.elen[e], e))
    return [{"edge": e, "x": float(ut.elen[e] / 2), "length": float(ut.elen[e]),
             "support": float(ut.esup[e]), "smaller_side_leaves": int(side[e])} for e in idx[:k]]


def minvar_root(ut: UnrootedTree) -> dict:
    """Minimum-variance rooting: for every edge the point minimising the variance of root-to-tip distances (closed
    form of a quadratic, clipped to the edge); the edge with the smallest minimum wins (ties -> lowest edge id)."""
    rt = rooted_at_node(ut, ut.written_root)
    order, par, L, pedge = rt["preorder"], rt["parent"], rt["blen"], rt["pedge"]
    ch = rt["children"]
    n_, S, Q = np.zeros(ut.n), np.zeros(ut.n), np.zeros(ut.n)
    for v in reversed(order):
        if ut.is_leaf[v]:
            n_[v] = 1.0
        else:
            for c in ch[v]:
                n_[v] += n_[c]
                S[v] += S[c] + n_[c] * L[c]
                Q[v] += Q[c] + 2 * L[c] * S[c] + n_[c] * L[c] ** 2
    N = n_[order[0]]
    oN, oS, oQ = np.zeros(ut.n), np.zeros(ut.n), np.zeros(ut.n)
    best = None
    for p in order:
        if ut.is_leaf[p]:
            continue
        tS = sum(S[c] + n_[c] * L[c] for c in ch[p])
        tQ = sum(Q[c] + 2 * L[c] * S[c] + n_[c] * L[c] ** 2 for c in ch[p])
        tN = sum(n_[c] for c in ch[p])
        for c in ch[p]:
            TS = oS[p] + tS - (S[c] + n_[c] * L[c])
            TQ = oQ[p] + tQ - (Q[c] + 2 * L[c] * S[c] + n_[c] * L[c] ** 2)
            Tn = oN[p] + tN - n_[c]
            Lc = L[c]
            oN[c], oS[c], oQ[c] = Tn, TS + Tn * Lc, TQ + 2 * Lc * TS + Tn * Lc ** 2
            Sv, Qv = TS + Tn * Lc, TQ + 2 * Lc * TS + Tn * Lc ** 2       # leaves outside c: distance to c's end
            nc = n_[c]

            def var(y, nc=nc, Sc=S[c], Qc=Q[c], Sv=Sv, Qv=Qv, Tn=Tn):
                m1 = (Sc + nc * y + Sv - Tn * y) / N
                m2 = (Qc + 2 * y * Sc + nc * y * y + Qv - 2 * y * Sv + Tn * y * y) / N
                return m2 - m1 * m1
            a = 1.0 - ((nc - Tn) / N) ** 2
            b = 2 * (S[c] - Sv) / N - 2 * (S[c] + Sv) * (nc - Tn) / N ** 2
            y = -b / (2 * a) if a > 1e-15 else 0.0
            y = min(max(y, 0.0), Lc)
            vy = var(y)
            e = int(pedge[c])
            if best is None or vy < best[0] - 1e-15 or (abs(vy - best[0]) <= 1e-15 and e < best[1]):
                x = y if ut.eu[e] == c else Lc - y
                best = (vy, e, x)
    return {"edge": best[1], "x": float(best[2]), "root_to_tip_variance": float(best[0])}


def rooted_at_node(ut: UnrootedTree, r: int) -> dict:
    """Orientation of the unrooted tree from node r: parent, branch length and edge to the parent, children (written
    order), preorder."""
    parent = np.full(ut.n, -1)
    blen = np.zeros(ut.n)
    pedge = np.full(ut.n, -1)
    children = [[] for _ in range(ut.n)]
    order = []
    stack = [r]
    seen = np.zeros(ut.n, bool)
    seen[r] = True
    while stack:
        w = stack.pop()
        order.append(w)
        kids = []
        for nb, e in ut.adj[w]:
            if not seen[nb]:
                seen[nb] = True
                parent[nb], blen[nb], pedge[nb] = w, ut.elen[e], e
                kids.append(nb)
        children[w] = kids
        stack.extend(reversed(kids))
    return {"parent": parent, "blen": blen, "pedge": pedge, "children": children, "preorder": order, "root": r}


class RootedTree:
    """Rooted (and optionally collapsed) tree on kept nodes 0..m-1 in preorder (0 = root). Arrays: parent, children,
    is_leaf, leaf range [lo, hi) in leaf order, branch length and support of the edge above, original node id
    (-1 = the added root). Leaf order (preorder) is independent of collapsing."""

    def __init__(self, ut: UnrootedTree, edge: int | None = None, x: float = 0.0, node: int | None = None,
                 collapse_below: float | None = None):
        n = ut.n
        R = n                                       # the added root node (unused if rooted at a node)
        par = np.full(n + 1, -1)
        blen = np.zeros(n + 1)
        sup = np.full(n + 1, np.nan)
        kids: list[list[int]] = [[] for _ in range(n + 1)]
        seen = np.zeros(n + 1, bool)
        if edge is not None:
            u, v = int(ut.eu[edge]), int(ut.ev[edge])
            L = ut.elen[edge]
            x = min(max(x, 0.0), L)
            root = R
            kids[R] = [u, v]
            par[u], blen[u], sup[u] = R, x, ut.esup[edge]
            par[v], blen[v], sup[v] = R, L - x, ut.esup[edge]
            seen[[R, u, v]] = True
            stack = [v, u]
            skip_edge = edge
        else:
            root = node
            seen[root] = True
            stack = [root]
            skip_edge = -1
        while stack:
            w = stack.pop()
            ks = []
            for nb, e in ut.adj[w]:
                if e == skip_edge or seen[nb]:
                    continue
                seen[nb] = True
                par[nb], blen[nb], sup[nb] = w, ut.elen[e], ut.esup[e]
                ks.append(nb)
            kids[w] = ks
            stack.extend(reversed(ks))
        is_leaf_full = np.zeros(n + 1, bool)
        is_leaf_full[:n] = ut.is_leaf
        contracted = np.zeros(n + 1, bool)
        if collapse_below is not None:
            for w in range(n):
                if w != root and not is_leaf_full[w] and not math.isnan(sup[w]) and sup[w] < collapse_below:
                    contracted[w] = True
        # preorder over kept nodes, contracted children inlined in place
        self.orig, parent_k, self.blen, self.sup = [], [], [], []
        children_k: list[list[int]] = []
        newid = {}

        def kept_children(w):
            out = []
            for c in kids[w]:
                if contracted[c]:
                    out.extend(kept_children(c))
                else:
                    out.append(c)
            return out

        st = [(root, -1)]
        while st:
            w, p = st.pop()
            k = len(self.orig)
            newid[w] = k
            self.orig.append(w if w < n else -1)
            parent_k.append(p)
            self.blen.append(blen[w] if p >= 0 else 0.0)
            self.sup.append(sup[w] if p >= 0 else np.nan)
            children_k.append([])
            if p >= 0:
                children_k[p].append(k)
            if not is_leaf_full[w]:
                kc = kept_children(w)
                st.extend((c, k) for c in reversed(kc))
        self.m = len(self.orig)
        self.parent = np.array(parent_k)
        self.children = children_k
        self.blen, self.sup = np.array(self.blen), np.array(self.sup)
        self.orig = np.array(self.orig)
        self.is_leaf = np.array([len(c) == 0 for c in children_k])
        self.names = [ut.name[o] if (o >= 0 and self.is_leaf[k]) else "" for k, o in enumerate(self.orig)]
        # leaf order and ranges
        self.leaf_nodes = np.array([k for k in range(self.m) if self.is_leaf[k]])
        self.leaf_names = [self.names[k] for k in self.leaf_nodes]
        self.leaf_pos = {nm: i for i, nm in enumerate(self.leaf_names)}
        lo = np.zeros(self.m, int)
        hi = np.zeros(self.m, int)
        pos = {k: i for i, k in enumerate(self.leaf_nodes)}
        for k in range(self.m - 1, -1, -1):
            if self.is_leaf[k]:
                lo[k], hi[k] = pos[k], pos[k] + 1
            else:
                lo[k] = min(lo[c] for c in self.children[k])
                hi[k] = max(hi[c] for c in self.children[k])
        self.lo, self.hi = lo, hi
        self.n_contracted = int(contracted.sum())
        # levels for the vectorised dynamic programme
        h = np.zeros(self.m, int)
        for k in range(self.m - 1, -1, -1):
            if not self.is_leaf[k]:
                h[k] = 1 + max(h[c] for c in self.children[k])
        self.height = h
        self.levels = []
        for lev in range(1, int(h.max()) + 1):
            P = np.where(h == lev)[0]
            CH = np.concatenate([self.children[p] for p in P]).astype(int)
            off = np.cumsum([0] + [len(self.children[p]) for p in P[:-1]]).astype(int)
            self.levels.append((P, CH, off))
        self.depth = np.zeros(self.m)
        for k in range(1, self.m):
            self.depth[k] = self.depth[self.parent[k]] + self.blen[k]

    def leaves_below(self, k: int) -> list[str]:
        return self.leaf_names[self.lo[k]:self.hi[k]]

    def node_id(self, k: int) -> str:
        return node_id(self.leaves_below(k))

    def root_split(self) -> list[frozenset]:
        return [frozenset(self.leaves_below(c)) for c in self.children[0]]


def node_id(leaf_names) -> str:
    names = sorted(leaf_names)
    return f"n{len(names)}_{hashlib.sha1(chr(10).join(names).encode()).hexdigest()[:12]}"


# --------------------------------------------------------------------------- #
# Patristic distances
# --------------------------------------------------------------------------- #
def patristic_matrix(rt: RootedTree) -> np.ndarray:
    """All leaf-to-leaf path lengths, rows/columns in rt.leaf_names order (float64). d(i, j) = depth i + depth j -
    2 depth(last common ancestor); the LCA depth is written block-wise (children's leaves are contiguous)."""
    nl = len(rt.leaf_nodes)
    M = np.empty((nl, nl))
    for k in range(rt.m):
        if rt.is_leaf[k]:
            i = rt.lo[k]
            M[i, i] = rt.depth[k]
            continue
        ch = rt.children[k]
        for a in range(len(ch)):
            for b in range(a + 1, len(ch)):
                ra = slice(rt.lo[ch[a]], rt.hi[ch[a]])
                rb = slice(rt.lo[ch[b]], rt.hi[ch[b]])
                M[ra, rb] = rt.depth[k]
                M[rb, ra] = rt.depth[k]
    dl = rt.depth[rt.leaf_nodes]
    M *= -2.0
    M += dl[:, None]
    M += dl[None, :]
    np.fill_diagonal(M, 0.0)
    np.maximum(M, 0.0, out=M)
    return M


# --------------------------------------------------------------------------- #
# Sankoff parsimony, soft polytomies, lexicographic (cost, gains)
# --------------------------------------------------------------------------- #
def weights(gain_cost: int, loss_cost: int, variant: str) -> tuple[int, int]:
    """K-unit weights of a gain and a loss. variant 'min' = fewest gains among MPRs, 'max' = most gains."""
    if variant == "min":
        return gain_cost * B_LEX + 1, loss_cost * B_LEX
    if variant == "max":
        return gain_cost * B_LEX - 1, loss_cost * B_LEX
    raise ValueError(variant)


def leaf_K(states: np.ndarray) -> np.ndarray:
    """states (n_leaves x X) in {1 present, 0 absent, -1 unknown} -> K (n_leaves x X x 2) int64."""
    K = np.zeros(states.shape + (2,), np.int64)
    K[..., 1] = np.where(states == 0, INF_K, 0)
    K[..., 0] = np.where(states == 1, INF_K, 0)
    return K


def sankoff(rt: RootedTree, Kleaf: np.ndarray, wg: np.ndarray, wl: np.ndarray) -> np.ndarray:
    """Kleaf: (n_leaves x X x 2) in leaf order; wg, wl: (X,) K-unit weights. Returns K for every node (m x X x 2)."""
    X = Kleaf.shape[1]
    K = np.zeros((rt.m, X, 2), np.int64)
    K[rt.leaf_nodes] = Kleaf
    wg = np.asarray(wg, np.int64)
    wl = np.asarray(wl, np.int64)
    for P, CH, off in rt.levels:
        Kc = K[CH]
        A = np.add.reduceat(Kc, off, axis=0)
        d = np.minimum(0, Kc[..., ::-1] - Kc)
        D = np.add.reduceat(d, off, axis=0)
        K[P, :, 0] = A[..., 0] + np.minimum(0, wg[None, :] + D[..., 0])
        K[P, :, 1] = A[..., 1] + np.minimum(0, wl[None, :] + D[..., 1])
    return K


def root_totals(K: np.ndarray, wg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return K[0, :, 0], K[0, :, 1] + np.asarray(wg, np.int64)


def decode(T0: np.ndarray, T1: np.ndarray, gain_cost, loss_cost, variant: str) -> dict:
    best = np.minimum(T0, T1)
    if variant == "min":
        cost = best // B_LEX
        gains = best - cost * B_LEX
    else:
        cost = -((-best) // B_LEX)
        gains = cost * B_LEX - best
    losses = (cost - np.asarray(gain_cost) * gains) // np.asarray(loss_cost)
    return {"cost": cost, "gains": gains, "losses": losses,
            "root_state": np.where(T0 < T1, "0", np.where(T1 < T0, "1", "0|1"))}


def run_parsimony(rt: RootedTree, states: np.ndarray, gain_cost, loss_cost) -> dict:
    """states (n_leaves x X); gain_cost / loss_cost scalars or (X,) arrays. Returns per column cost, gains_min,
    losses_at_min, gains_max, losses_at_max, root state (min variant)."""
    X = states.shape[1]
    g = np.broadcast_to(np.asarray(gain_cost, np.int64), (X,))
    l_ = np.broadcast_to(np.asarray(loss_cost, np.int64), (X,))
    Kleaf = leaf_K(states)
    out = {}
    for var in ("min", "max"):
        wg = g * B_LEX + (1 if var == "min" else -1)
        wl = l_ * B_LEX
        K = sankoff(rt, Kleaf, wg, wl)
        T0, T1 = root_totals(K, wg)
        dec = decode(T0, T1, g, l_, var)
        out[var] = dec
        if var == "min":
            out["K_min"] = K
    if not np.array_equal(out["min"]["cost"], out["max"]["cost"]):
        raise AssertionError("min- and max-gain variants disagree on the parsimony cost")
    return {"cost": out["min"]["cost"], "gains_min": out["min"]["gains"], "losses_at_min": out["min"]["losses"],
            "gains_max": out["max"]["gains"], "losses_at_max": out["max"]["losses"],
            "root_state": out["min"]["root_state"], "K_min": out["K_min"]}


def traceback(rt: RootedTree, K: np.ndarray, col: int, gain_cost: int, loss_cost: int) -> dict:
    """One most-parsimonious reconstruction (fewest gains) of column `col` of K (min variant): node states and the
    change events. Ties: root -> 0; a polytomy group is formed only if strictly better; a child joins a group only if
    strictly cheaper in the other state. Event: {type gain|loss, parent (kept node; -1 = above the root), group (list
    of kept nodes whose edges carry the change; one node = an ordinary branch; several = a group of children of a
    polytomy joined by one new branch; all children of the parent = the parent's own branch is equivalent)}."""
    wg, wl = gain_cost * B_LEX + 1, loss_cost * B_LEX
    k0, k1 = K[:, col, 0], K[:, col, 1]
    state = np.zeros(rt.m, np.int8)
    event_of = np.full(rt.m, -1)
    events = []
    T0, T1 = int(k0[0]), int(k1[0]) + wg
    if T1 < T0:
        state[0] = 1
        events.append({"type": "gain", "parent": -1, "group": [0]})
        event_of[0] = 0
    for p in range(rt.m):
        if rt.is_leaf[p]:
            continue
        s = int(state[p])
        ch = np.array(rt.children[p])
        Ks, Ko = (k0, k1) if s == 0 else (k1, k0)
        delta = Ko[ch] - Ks[ch]
        w = wg if s == 0 else wl
        Dsum = int(np.minimum(0, delta).sum())
        if w + Dsum < 0:
            grp = ch[delta < 0]
            state[ch] = s
            state[grp] = 1 - s
            ev = {"type": "gain" if s == 0 else "loss", "parent": p, "group": [int(c) for c in grp]}
            events.append(ev)
            if s == 0:
                event_of[grp] = len(events) - 1
            for c in ch:
                if state[c] == 1 and event_of[c] < 0:
                    event_of[c] = event_of[p]
        else:
            state[ch] = s
            if s == 1:
                event_of[ch] = event_of[p]
    return {"state": state, "events": events, "event_of": event_of}


# --------------------------------------------------------------------------- #
# Brute force (self-tests)
# --------------------------------------------------------------------------- #
def _binary_trees(items: list):
    if len(items) == 1:
        yield items[0]
        return
    first, rest = items[0], items[1:]
    for r in range(0, len(rest)):
        for comb in itertools.combinations(range(len(rest)), r):
            left = [first] + [rest[i] for i in comb]
            right = [rest[i] for i in range(len(rest)) if i not in comb]
            if not right:
                continue
            for lt in _binary_trees(left):
                for rtr in _binary_trees(right):
                    yield (lt, rtr)


def _resolutions(rt: RootedTree, k: int, soft: bool):
    if rt.is_leaf[k]:
        yield rt.names[k]
        return
    subs = [list(_resolutions(rt, c, soft)) for c in rt.children[k]]
    for combo in itertools.product(*subs):
        if soft and len(combo) > 2:
            yield from _binary_trees(list(combo))
        else:
            yield tuple(combo)


def brute_force_pairs(rt: RootedTree, leaf_state: dict, soft: bool = True) -> set:
    """Exhaustive: every binary resolution of every polytomy (soft) x every state of every internal node and every
    unknown leaf; the state above the root is 0. Returns the set of achievable (gains, losses) pairs."""
    pairs = set()
    for tree in _resolutions(rt, 0, soft):
        internal, leaves = [], []

        def walk(t, path):
            if isinstance(t, str):
                leaves.append((t, path))
            else:
                internal.append(path)
                for i, c in enumerate(t):
                    walk(c, path + (i,))
        walk(tree, ())
        unknown = [nm for nm, _ in leaves if leaf_state[nm] == -1]
        nodes = internal + [p for _, p in leaves]
        for bits in itertools.product((0, 1), repeat=len(internal) + len(unknown)):
            st = dict(zip(internal, bits[:len(internal)]))
            ub = dict(zip(unknown, bits[len(internal):]))
            for nm, p in leaves:
                st[p] = ub[nm] if leaf_state[nm] == -1 else leaf_state[nm]
            gains = losses = 0
            for p in nodes:
                ps = 0 if p == () else st[p[:-1]]     # the state above the root is 0
                if st[p] == 1 and ps == 0:
                    gains += 1
                elif st[p] == 0 and ps == 1:
                    losses += 1
            pairs.add((gains, losses))
    return pairs


def brute_force_best(pairs: set, gain_cost: int, loss_cost: int) -> dict:
    """Min cost over the achievable (gains, losses) pairs and min / max gains among the optimal ones."""
    costs = {(g, l): gain_cost * g + loss_cost * l for g, l in pairs}
    c = min(costs.values())
    opt = [g for (g, l), v in costs.items() if v == c]
    return {"cost": c, "gains_min": min(opt), "gains_max": max(opt)}
