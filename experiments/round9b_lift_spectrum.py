# Round 9b: spectrum of the label-lifted local graph Lambda' (section 4.5 / 8 of the round 9b note).
# Vertices (v, B): v a vertex of the Wenger closure graph at the origin, B in K a candidate label.
# Edges: (v,B) ~ (v,B') for B != B' (fibre cliques), and (v1,B1) ~ (v2,B2) for every Wenger-closure
# edge (v1,v2) with b0(s1) x4 - b0(s2) x2 + B1 (x3-x4) + B2 (x2-x3) = 0  (b0 fixed).
# Independent sets of Lambda' are exactly the labelled independent sets of the local problem
# (at most one label per vertex), so alpha(Lambda') = max_B alpha(G[b0,B]) <= LL(q).
# We print the degree range, lambda_min and the Hoffman bound N(-lmin)/(d-lmin) (regular case).
# Usage: python3 round9b_lift_spectrum.py q [b0kind]
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round9b_local_graph import build  # noqa: E402

q = int(sys.argv[1])
b0kind = sys.argv[2] if len(sys.argv) > 2 else "zero"
t0 = time.time()
F, V, E = build(q)
A, M, neg, inv = F.A, F.M, F.neg, F.inv
nV = len(V)
b0 = np.zeros(q, dtype=np.int64) if b0kind == "zero" else np.array([M[s, s] for s in range(q)])
N = nV * q
Adj = np.zeros((N, N), dtype=np.float64)
for v in range(nV):
    blk = slice(v * q, (v + 1) * q)
    Adj[blk, blk] = 1.0
    Adj[np.arange(v * q, (v + 1) * q), np.arange(v * q, (v + 1) * q)] = 0.0
for v1, v2, s1, s2, x4, x2, x3 in E:
    c1 = A[x3, neg[x4]]
    c2 = A[x2, neg[x3]]
    rhs = A[M[b0[s2], x2], neg[M[b0[s1], x4]]]
    for B1 in range(q):
        # B2 = (rhs - B1 c1) / c2
        B2 = M[A[rhs, neg[M[B1, c1]]], inv[c2]]
        Adj[v1 * q + B1, v2 * q + B2] = 1.0
        Adj[v2 * q + B2, v1 * q + B1] = 1.0
deg = Adj.sum(1)
ev = np.linalg.eigvalsh(Adj)
lmin, d = ev[0], deg.mean()
print(f"q={q} b0={b0kind}: N={N}, degree in [{deg.min():.0f},{deg.max():.0f}] (q^2-3q+4={q * q - 3 * q + 4}), "
      f"lambda_max={ev[-1]:.3f}, lambda_min={lmin:.3f}, second={ev[-2]:.3f}, "
      f"Hoffman N(-lmin)/(d-lmin)={N * (-lmin) / (d - lmin):.1f} = {N * (-lmin) / (d - lmin) / (q - 1) ** 2:.2f} (q-1)^2, "
      f"|V|={nV} = {nV / (q - 1) ** 2:.0f} (q-1)^2  [{time.time() - t0:.0f}s]")
