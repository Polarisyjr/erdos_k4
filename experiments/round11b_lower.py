# Round 11b: lower-bound check for iota^{2+2}(F_alpha) on the homogeneous representatives.
# Colouring "red = all lines of slope a0, blue = all other lines": I_RB = q^4 (q-1) exactly (every point
# lies on one line of each slope).  It is 2+2-free iff no quadrilateral has an opposite pair of lines both
# of slope a0 (adjacent lines never share a slope: same-slope lines of F_alpha are disjoint).  By
# homogeneity (and since Heisenberg translations preserve slopes) it suffices to inspect the
# quadrilaterals through the origin, i.e. the edges of G_O: slopes in cyclic order s, m, m', s'.
# Usage: python round11b_lower.py q1,q2,...
import sys
import numpy as np
from round11b_common import GF, alpha_table, local_graph_fast
for q in [int(t) for t in sys.argv[1].split(",")]:
    F = GF(q)
    sq = [F.pw(a, 2) for a in range(q)]
    cu = [F.pw(a, 3) for a in range(q)]
    for name, T in [("0", alpha_table(F)), ("e", alpha_table(F, mu=1)), ("Q", alpha_table(F, kQ=1)),
                    ("a^2", alpha_table(F, f=sq)), ("e+a^2", alpha_table(F, f=sq, mu=1)),
                    ("Q+a^2", alpha_table(F, f=sq, kQ=1)), ("a^3", alpha_table(F, f=cu)),
                    ("e+a^3", alpha_table(F, f=cu, mu=1)), ("Q+a^3", alpha_table(F, f=cu, kQ=1))]:
        k, E = local_graph_fast(F, T)
        s1, m1 = k[E[:, 0], 0], k[E[:, 0], 2]
        s2, m2 = k[E[:, 1], 0], k[E[:, 1], 2]
        bad = np.zeros(q, int)
        for a0 in range(q):
            bad[a0] = int((((s1 == a0) & (m2 == a0)) | ((m1 == a0) & (s2 == a0))).sum())
        free = [a0 for a0 in range(q) if bad[a0] == 0]
        print(f"q={q} {name:6s}: quadrilaterals through O with an opposite pair of equal slope a0, per a0: "
              f"{bad.tolist()} -> 'red = slope a0' 2+2-free for a0 in {free}", flush=True)
