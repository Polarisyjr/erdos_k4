# Round 11a: the COUPLED pair graph  GG_alpha.
# Vertices: ordered pairs (A, B) of intersecting lines of F_alpha (q^4 * q(q-1) of them).
# Edges: (A, B) ~ (A', B') iff A, A' meet at X0, B, B' meet at a point X3, and A B B' A' is a quadrilateral
# (equivalently: the vertices (A, A cap B, B), (A', A' cap B', B') of G_X0 are adjacent).
# Facts used in the note (section 6): an independent set Pi of GG gives, at every X0, an independent set
# of G_X0 of size #{(A,B) in Pi : X0 in A \ B}; hence alpha(GG) <= q^4 CL / (q-1).  A 2+2-free colouring
# gives the independent set {(A,B): colours differ} of size 2 I_RB; a quadrilateral-free subfamily L gives
# {(A,B) in L^2 intersecting} of size sum_P d(d-1).
# Here: build GG for q = 5 and bound alpha(GG) with CP-SAT (lower bound = found set, re-checked;
# upper bound = solver bound), compare with q^4 CL/(q-1).
# Usage: python round11a_pairgraph.py q kind[,kind] timelimit workers
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round11a_core import alpha_table  # noqa: E402


def build(q, T, F):
    A_, M_ = F.A, F.M
    a, b, e, d = np.meshgrid(*(np.arange(q),) * 4, indexing="ij")
    a, b, e, d = (z.reshape(-1) for z in (a, b, e, d))
    c = T[a, b, e]
    X = np.arange(q)
    y = A_[M_[a[:, None], X[None, :]], b[:, None]]
    z = A_[M_[c[:, None], X[None, :]], d[:, None]]
    w = A_[M_[b[:, None], X[None, :]], e[:, None]]
    pid = ((X[None, :] * q + y) * q + z) * q + w
    nP = q ** 4
    order = np.argsort(pid.reshape(-1), kind="stable")
    Lof = (order // q).reshape(nP, q)
    pairs = {}
    for P in range(nP):
        for A in Lof[P]:
            for B in Lof[P]:
                if A != B:
                    pairs[(int(A), int(B))] = len(pairs)
    # 2-step paths X - P - Y keyed by (X, Y): store (A = XP, B = PY)
    paths = defaultdict(list)
    for P in range(nP):
        ls = Lof[P]
        for A in ls:
            for B in ls:
                if A == B:
                    continue
                for Xp in pid[A]:
                    if Xp == P:
                        continue
                    for Yp in pid[B]:
                        if Yp == P:
                            continue
                        paths[(int(Xp), int(Yp))].append((int(A), int(B)))
    E = set()
    for (Xp, Yp), lst in paths.items():
        if len(lst) < 2:
            continue
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                (A, B), (A2, B2) = lst[i], lst[j]
                u, v = pairs[(A, B)], pairs[(A2, B2)]       # edge at X0 = X (stars A, A2)
                E.add((min(u, v), max(u, v)))
    return pairs, E


if __name__ == "__main__":
    from ortools.sat.python import cp_model
    q = int(sys.argv[1])
    kinds = sys.argv[2].split(",")
    tl = float(sys.argv[3])
    wk = int(sys.argv[4])
    F = GF(q)
    for kind in kinds:
        t0 = time.time()
        T = np.load(kind) if kind.endswith(".npy") else alpha_table(q, kind, F=F)
        pairs, E = build(q, T, F)
        n = len(pairs)
        m = cp_model.CpModel()
        xs = [m.NewBoolVar("") for _ in range(n)]
        for u, v in E:
            m.AddBoolOr([xs[u].Not(), xs[v].Not()])
        # valid cuts: pairs (A,B) with A fixed at a point form no edge among themselves; nothing else added
        m.Maximize(sum(xs))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tl
        s.parameters.num_workers = wk
        st = s.Solve(m)
        sol = [i for i in range(n) if s.Value(xs[i])]
        S = set(sol)
        ok = all(not (u in S and v in S) for u, v in E)
        print(f"  q={q} {os.path.basename(kind):10s}: |V(GG)|={n} = q^5(q-1), |E(GG)|={len(E)}; "
              f"alpha(GG) in [{len(sol)}, {int(s.BestObjectiveBound())}] ({s.StatusName(st)}, indep check {ok}); "
              f"in units q^4(q-1): [{len(sol) / (q ** 4 * (q - 1)):.3f}, {s.BestObjectiveBound() / (q ** 4 * (q - 1)):.3f}] "
              f"[{time.time() - t0:.0f}s]", flush=True)
