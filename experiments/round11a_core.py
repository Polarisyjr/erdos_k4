# Round 11a core: exact surviving local graphs G_X0 of F_alpha at EVERY base point, built directly in K^4
# (no use of the 9b/10a label formulas), and exact independence numbers via CP-SAT.
#
# F_alpha = { L(a,b,alpha(a,b,e),d,e) },  L(a,b,c,d,e) = {(x, a x + b, c x + d, b x + e)}.
# Base point X0 = (x0, y0, 0, w0) (all q lifts z0 give isomorphic graphs: z-translation is an automorphism).
# Vertex v = (star line l through X0 [slope a], point P = l(x0+u), u != 0, line L through P [slope m != a]).
# Far set of v = L \ {P} (q-1 points of K^4).  v ~ v' iff l != l' and far sets meet.
# Vertices sharing a far point X3 form a clique (they all contain X3); every edge arises this way, so
# alpha(G_X0) = max set of vertices with pairwise disjoint far sets = set packing with one clique
# constraint per far point of multiplicity >= 2.  Edge type: "clique" (two-time) iff X3 has time x0.
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402


def alpha_table(q, kind, seed=1, F=None):
    F = F or GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    rng = np.random.default_rng(1000 + 17 * q + seed)
    if kind == "rand":
        return rng.integers(0, q, size=(q, q, q))
    a, b, e = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
    if kind == "a2":
        return M[a, a]
    if kind == "a3":
        return M[M[a, a], a]
    if kind == "Q":
        return A[M[b, b], neg[M[a, e]]]
    if kind == "alpha0":
        T = A[neg[M[a, b]], M[M[M[b, b], b], inv[e]]]
        return np.where((b != 0) & (e != 0), T, 0)
    if kind == "mab":            # alpha_1 = -ab (route_round11 claim: empty at all base points with x0 = 0)
        return neg[M[a, b]]
    if kind.startswith("pencil"):   # a^2 + tau (b^2 - a e), tau = int after 'pencil'
        tau = int(kind[6:])
        return A[M[a, a], M[tau, A[M[b, b], neg[M[a, e]]]]]
    if kind == "const":
        return np.zeros((q, q, q), dtype=np.int64)
    raise ValueError(kind)


class Geometry:
    """Precomputed index arrays for all base points of one q."""

    def __init__(self, q):
        self.q = q
        F = GF(q)
        self.F = F
        A, M, neg = F.A, F.M, F.neg
        self.nV = q * (q - 1) ** 2
        Ks = np.arange(q)
        # vertex parameters (a, u, m), m != a, u != 0
        V = np.array([(a, u, m) for a in range(q) for u in range(1, q) for m in range(q) if m != a])
        self.V = V
        a, u, m = V[:, 0], V[:, 1], V[:, 2]
        # base points (x0, y0, w0)
        BP = np.array([(x0, y0, w0) for x0 in range(q) for y0 in range(q) for w0 in range(q)])
        self.BP = BP
        x0, y0, w0 = (BP[:, i][:, None] for i in range(3))   # shape (nB,1)
        aa, uu, mm = a[None, :], u[None, :], m[None, :]
        b = A[y0, neg[M[aa, x0]]]
        e = A[w0, neg[M[b, x0]]]
        x = A[x0, uu]
        yP = A[M[aa, x], b]
        wP = A[M[b, x], e]
        b2 = A[yP, neg[M[mm, x]]]
        e2 = A[wP, neg[M[b2, x]]]
        # star line index and second line index (Wenger triples), per base point and vertex
        self.star_idx = (aa * q + b) * q + e          # (nB, nV)
        self.sec_idx = (mm * q + b2) * q + e2         # (nB, nV)
        self.x, self.b2, self.e2, self.mm, self.u = x, b2, e2, np.broadcast_to(mm, x.shape), np.broadcast_to(uu, x.shape)
        dl = np.arange(1, q)
        # far times t = x + delta
        self.t = A[x[:, :, None], dl[None, None, :]]                          # (nB, nV, q-1)
        self.dl = dl
        self.yF = A[M[self.mm[:, :, None], self.t], b2[:, :, None]]
        self.wF = A[M[b2[:, :, None], self.t], e2[:, :, None]]
        self.x0 = BP[:, 0]

    def graphs(self, T, which=None):
        """For alpha table T (q,q,q) return per base point: list of collision groups (arrays of vertex ids)
        with their far-point time-type.  which: optional array of base point indices."""
        q, F = self.q, self.F
        A, M = F.A, F.M
        Tf = T.reshape(-1)
        idx = np.arange(len(self.BP)) if which is None else np.asarray(which)
        c = Tf[self.star_idx[idx]]
        c2 = Tf[self.sec_idx[idx]]
        zP = M[c, self.u[idx]]
        zF = A[zP[:, :, None], M[c2[:, :, None], self.dl[None, None, :]]]
        key = ((self.t[idx] * q + self.yF[idx]) * q + zF) * q + self.wF[idx]
        return key, c, c2

    def collision_data(self, T, which=None):
        """Return, for each requested base point, (groups, types): groups = list of int arrays (vertices that
        share one far point, size >= 2), types = True if that far point has time x0 (two-time/clique edge)."""
        key, _, _ = self.graphs(T, which)
        idx = np.arange(len(self.BP)) if which is None else np.asarray(which)
        nB, nV, nd = key.shape
        q = self.q
        out = []
        vid = np.repeat(np.arange(nV), nd)
        for k in range(nB):
            kk = key[k].reshape(-1)
            order = np.argsort(kk, kind="stable")
            ks = kk[order]
            brk = np.nonzero(np.diff(ks))[0] + 1
            starts = np.concatenate([[0], brk])
            ends = np.concatenate([brk, [len(ks)]])
            sizes = ends - starts
            groups, types = [], []
            for st, en in zip(starts[sizes >= 2], ends[sizes >= 2]):
                g = vid[order[st:en]]
                groups.append(g)
                types.append(int(ks[st]) // (q ** 3) == int(self.x0[idx[k]]))
            out.append((groups, types))
        return out


def edges_from_groups(groups):
    E = set()
    for g in groups:
        g = sorted(int(v) for v in g)
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                E.add((g[i], g[j]))
    return E


def count_edges(groups, types):
    ec = em = 0
    for g, ty in zip(groups, types):
        k = len(g) * (len(g) - 1) // 2
        if ty:
            ec += k
        else:
            em += k
    return ec, em


def mis_exact(nV, groups, time_limit=600.0, workers=8, hint=None):
    """Exact maximum set packing (= alpha(G)) by CP-SAT, per connected component.
    Returns (value, optimal_flag, chosen_vertices)."""
    from ortools.sat.python import cp_model
    # union-find over groups
    parent = np.arange(nV)

    def find(x):
        r = x
        while parent[r] != r:
            r = parent[r]
        while parent[x] != r:
            parent[x], x = r, parent[x]
        return r
    involved = np.zeros(nV, dtype=bool)
    for g in groups:
        involved[g] = True
        r0 = find(int(g[0]))
        for v in g[1:]:
            r = find(int(v))
            if r != r0:
                parent[r] = r0
    roots = np.array([find(v) for v in range(nV)])
    total = int((~involved).sum())
    chosen = list(np.nonzero(~involved)[0])
    comp_groups = {}
    for g in groups:
        comp_groups.setdefault(int(roots[g[0]]), []).append(g)
    all_opt = True
    for r, gs in comp_groups.items():
        verts = np.nonzero((roots == r) & involved)[0]
        if len(verts) <= 2:
            # one group of size 2 -> 1
            total += 1
            chosen.append(int(verts[0]))
            continue
        loc = {int(v): i for i, v in enumerate(verts)}
        mdl = cp_model.CpModel()
        xs = [mdl.NewBoolVar(f"x{i}") for i in range(len(verts))]
        for g in gs:
            mdl.AddAtMostOne([xs[loc[int(v)]] for v in g])
        mdl.Maximize(sum(xs))
        if hint is not None:
            for v in verts:
                mdl.AddHint(xs[loc[int(v)]], int(hint[v]))
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = time_limit
        sol.parameters.num_workers = workers
        st = sol.Solve(mdl)
        if st == cp_model.OPTIMAL:
            val = int(round(sol.ObjectiveValue()))
        else:
            all_opt = False
            val = int(round(sol.BestObjectiveBound()))  # report upper bound if not optimal
        total += val
        for v in verts:
            if sol.Value(xs[loc[int(v)]]):
                chosen.append(int(v))
    return total, all_opt, chosen


def check_independent(groups, chosen):
    S = set(int(v) for v in chosen)
    return all(sum(int(v) in S for v in g) <= 1 for g in groups)
