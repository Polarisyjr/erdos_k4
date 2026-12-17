# K1: the local model (local_model.py) vs the direct K^4 construction of round 11a_core at the origin.
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local, labels_from_alpha, EXP  # noqa
sys.path.insert(0, EXP)
from round11a_core import Geometry, alpha_table  # noqa

for q in [5, 7, 9]:
    L = Local(q)
    G = Geometry(q)
    for kind in ["rand", "a2", "Q", "alpha0", "mab"]:
        for seed in ([1, 2] if kind == "rand" else [1]):
            T = alpha_table(q, kind, seed=seed)
            (groups, types), = G.collision_data(T, which=[0])
            E1 = set()
            for g in groups:
                g = [int(x) for x in g]
                for i in range(len(g)):
                    for j in range(i + 1, len(g)):
                        a1, u1, m1 = G.V[g[i]]
                        a2, u2, m2 = G.V[g[j]]
                        F = L.F
                        r1 = F.M[F.A[a1, F.neg[m1]], u1]
                        r2 = F.M[F.A[a2, F.neg[m2]], u2]
                        x, y = L.vid(u1, r1, a1), L.vid(u2, r2, a2)
                        E1.add((min(x, y), max(x, y)))
            b0, lam = labels_from_alpha(L, T)
            E2 = L.retained_edges(b0, lam)
            print(f"q={q} {kind}{seed}: K4 edges {len(E1)}, local-model edges {len(E2)}, symdiff {len(E1 ^ E2)}")
