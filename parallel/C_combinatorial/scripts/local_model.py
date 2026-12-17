# Route C: single-base-point local model of round 10a, written afresh.
# Vertices v=(u,r,s), u,r in K^*, s in K.  Clique C_{u,r} = {(u,r,s): s in K} (two-time edges).
# Matching between C_{u,r}, C_{u',r'} (u!=u', r!=r', ru!=r'u'): (u,r,s) ~ (u',r',s+delta),
#   delta = r'/u' - r/u + (r-r')^2/(ru-r'u'),  gamma = (u/r' - u'/r)/(u'-u).
# Labels: b0 : K -> K (star), lambda_v = (b0(s) - B(v))/r arbitrary.
# Retention: clique edge iff lambda_v = lambda_v';  matching edge iff lambda_v - lambda_v' = gamma (b0(s') - b0(s)).
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", "..", "experiments"))
sys.path.insert(0, EXP)
from round8_common import GF  # noqa: E402


class Local:
    def __init__(self, q):
        self.q = q
        F = GF(q)
        self.F = F
        A, M, neg, inv = F.A, F.M, F.neg, F.inv
        self.A, self.M, self.neg, self.inv = A, M, neg, inv
        Ks = list(range(1, q))
        self.cliques = [(u, r) for u in Ks for r in Ks]
        self.cid = {c: i for i, c in enumerate(self.cliques)}
        self.nV = len(self.cliques) * q

        def vid(u, r, s):
            return self.cid[(u, r)] * q + s
        self.vid = vid
        sub = lambda a, b: A[a, neg[b]]
        div = lambda a, b: M[a, inv[b]]
        # matchings: list of (ci, cj, delta, gamma) for unordered clique pairs
        match = []
        for i, (u, r) in enumerate(self.cliques):
            for j in range(i + 1, len(self.cliques)):
                u2, r2 = self.cliques[j]
                if u == u2 or r == r2:
                    continue
                den = sub(M[r, u], M[r2, u2])
                if den == 0:
                    continue
                d = A[sub(div(r2, u2), div(r, u)), div(M[sub(r, r2), sub(r, r2)], den)]
                g = div(sub(div(u, r2), div(u2, r)), sub(u2, u))
                assert d != 0
                match.append((i, j, int(d), int(g)))
        self.match = match

    def matching_edges(self):
        """yield (v, v', gamma, s, s') for all matching edges"""
        q, A = self.q, self.A
        for (i, j, d, g) in self.match:
            for s in range(q):
                s2 = A[s, d]
                yield (i * q + s, j * q + int(s2), g, s, int(s2))

    def phi(self, b0, g, s, s2):
        """required lambda_v - lambda_v' for retention of a matching edge"""
        A, M, neg = self.A, self.M, self.neg
        return int(M[g, A[b0[s2], neg[b0[s]]]])

    def retained_edges(self, b0, lam):
        """retained edge set (as frozensets) for labels b0 (len q) and lambda (len nV)"""
        q, A, neg = self.q, self.A, self.neg
        E = set()
        for ci in range(len(self.cliques)):
            base = ci * q
            for s in range(q):
                for s2 in range(s + 1, q):
                    if lam[base + s] == lam[base + s2]:
                        E.add((base + s, base + s2))
        for (v, v2, g, s, s2) in self.matching_edges():
            if A[lam[v], neg[lam[v2]]] == self.phi(b0, g, s, s2):
                E.add((min(v, v2), max(v, v2)))
        return E


def labels_from_alpha(L, T):
    """b0, lambda at the origin from an alpha table T[a,b,e] (Wenger params)."""
    q, A, M, neg, inv = L.q, L.A, L.M, L.neg, L.inv
    b0 = np.array([T[s, 0, 0] for s in range(q)])
    lam = np.zeros(L.nV, dtype=np.int64)
    for (u, r) in L.cliques:
        for s in range(q):
            m = A[s, neg[M[r, inv[u]]]]          # m = s - r/u
            B = T[m, r, neg[M[r, u]]]            # second line W(m, r, -ru)
            lam[L.vid(u, r, s)] = M[A[b0[s], neg[B]], inv[r]]
    return b0, lam


def solve_LL(L, b0, S=None, time_limit=60.0, workers=32, hint_lam=None, fix_lam=None, log=False, seed=0):
    """max over labels lambda of independent set restricted to star slopes in S (default all).
    Lifted-graph formulation: y[v,l] in {0,1}.  Returns (best, bound, lam_solution, chosen)."""
    from ortools.sat.python import cp_model
    q, A, neg = L.q, L.A, L.neg
    S = set(range(q)) if S is None else set(S)
    md = cp_model.CpModel()
    act = [v for v in range(L.nV) if (v % q) in S]
    y = {}
    for v in act:
        for l in range(q):
            y[v, l] = md.NewBoolVar("")
        md.AddAtMostOne([y[v, l] for l in range(q)])
    for ci in range(len(L.cliques)):
        vs = [ci * q + s for s in range(q) if s in S]
        for l in range(q):
            md.AddAtMostOne([y[v, l] for v in vs])
    for (v, v2, g, s, s2) in L.matching_edges():
        if s not in S or s2 not in S:
            continue
        ph = L.phi(b0, g, s, s2)
        for l in range(q):
            l2 = int(A[l, neg[ph]])          # lambda_v' = lambda_v - phi
            md.AddBoolOr([y[v, l].Not(), y[v2, l2].Not()])
    if fix_lam is not None:
        for v in act:
            for l in range(q):
                if l != fix_lam[v]:
                    md.Add(y[v, l] == 0)
    if hint_lam is not None:
        for v in act:
            for l in range(q):
                md.AddHint(y[v, l], 1 if hint_lam[v] == l else 0)
    md.Maximize(sum(y.values()))
    so = cp_model.CpSolver()
    so.parameters.max_time_in_seconds = time_limit
    so.parameters.num_workers = workers
    so.parameters.random_seed = seed
    so.parameters.log_search_progress = log
    st = so.Solve(md)
    lam = -np.ones(L.nV, dtype=np.int64)
    chosen = []
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for v in act:
            for l in range(q):
                if so.Value(y[v, l]):
                    lam[v] = l
                    chosen.append(v)
    return int(round(so.ObjectiveValue())), int(round(so.BestObjectiveBound())), lam, chosen, so.StatusName(st)


def check_independent(L, b0, lam, chosen):
    """independent set check: no retained edge among chosen (with their lambda)"""
    C = set(chosen)
    lam2 = lam.copy()
    E = L.retained_edges(b0, lam2)
    return all(not (a in C and b in C) for (a, b) in E)
