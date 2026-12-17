# Round 11b: check of the fibre description of G_O for class III (alpha = f(a)):
# four-time edges of G_O <-> pairs u != u' in K - {0,w} with equal height
#   z(u) = u f(s) + (w-u) f(m),  s = (y3 + w3/u)/w,  m = s - w3/(u (w-u)),
# over far Wenger points (w, y3, w3), w != 0, w3 != 0; at w = 1 this is z(u) = P(u) - P(u-1) with
# P(x) = x f(y3 + w3/x).  Compared with the number of four-time edges of the graph built from the
# definition (u != u').
import sys
import numpy as np
from round11b_common import GF, alpha_table, local_graph_fast
for q in [5, 7, 9, 11]:
    F = GF(q)
    A, M, S, D = F.A, F.M, F.S, F.D
    rng = np.random.default_rng(q)
    for trial in range(3):
        f = rng.integers(0, q, q)
        k, E = local_graph_fast(F, alpha_table(F, f=f))
        four = int((k[E[:, 0], 1] != k[E[:, 1], 1]).sum())
        cnt = 0
        for w in range(1, q):
            for y3 in range(q):
                for w3 in range(1, q):
                    zs = []
                    for u in range(1, q):
                        if u == w:
                            continue
                        s = D[A[y3, D[w3, u]], w]
                        m = S[s, D[w3, M[u, S[w, u]]]]
                        zs.append(int(A[M[u, f[s]], M[S[w, u], f[m]]]))
                    _, c = np.unique(zs, return_counts=True)
                    cnt += int((c * (c - 1) // 2).sum())
        print(f"q={q} random f #{trial}: four-time edges (definition) {four}, fibre collision pairs {cnt}, equal {four == cnt}")
