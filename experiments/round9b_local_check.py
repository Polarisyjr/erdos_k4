# Round 9b: independent check of the local (single base point) search results of round9b_local.cpp.
# A dump file contains the star labels b0[s] and, for every vertex v = (s, x4, m), the flag v in U and
# the label B[v].  We turn the labels into a global alpha on Wenger lines (star line W(s,0,0) gets
# b0[s], the line L(v) = W(m, (s-m)x4, -(s-m)x4^2) gets B[v], every other line gets 0), build F_alpha
# in K^4 and check directly, for each lift X0 = (0,0,z0,0) of the origin:
#   * the lifted lines {lift of L(v) through the lift of P = l(s)(x4) on the lifted star line through
#     X0 : v in U} have pairwise disjoint "far sets" L minus P, i.e. U is independent in G_X0;
#   * for the q = 5 dumps with U = V: W_F(X0, X3) <= 1 for every X3, i.e. F_alpha has NO
#     quadrilateral through X0 at all.
# Usage: python3 round9b_local_check.py dumpfile [dumpfile ...]
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_common import slopefield, point_lines  # noqa: E402


def check(fn):
    q = int(os.path.basename(fn).split("_")[1])
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    lines = open(fn).read().split("\n")
    b0 = [int(x) for x in lines[0].split()]
    rows = np.array([[int(x) for x in r.split()] for r in lines[1:] if r.strip()])
    T = np.zeros((q, q, q), dtype=np.int64)
    for s in range(q):
        T[s, 0, 0] = b0[s]
    vlines = []
    for s, x, m, inU, B in rows:
        b = M[A[s, neg[m]], x]
        e = neg[M[b, x]]
        T[m, b, e] = B
        vlines.append((s, x, m, inU, (m, b, e)))
    LP, meta = slopefield(q, T)
    PL = point_lines(q, LP)
    NP = q ** 4
    # index of the F_alpha line with Wenger parameters (a,b,e) and z-intercept d: ((a q + b) q + d) q + e
    worst_coll, nU = 0, int(rows[:, 3].sum())
    maxW = 0
    for z0 in range(q):
        X0 = z0 * q                                   # point (0,0,z0,0)
        far = []
        for s, x, m, inU, (a, b, e) in vlines:
            if not inU:
                continue
            # lifted star line through X0 with slope s: L(s,0,b0[s],z0,0); its point at time x
            P = LP[((s * q + 0) * q + z0) * q + 0, x]
            # lift of W(a,b,e) through P: the F_alpha line with these (a,b,e) passing through P
            cand = [l for l in PL[P] if meta[l, 0] == a and meta[l, 1] == b and meta[l, 4] == e]
            assert len(cand) == 1
            far.extend(int(X) for X in LP[cand[0]] if X != P)
        worst_coll = max(worst_coll, len(far) - len(set(far)))
        if nU == len(rows):
            W = np.zeros(NP, dtype=np.int64)
            for l in PL[X0]:
                for P in LP[l]:
                    if P == X0:
                        continue
                    for m2 in PL[P]:
                        if m2 == l:
                            continue
                        for X3 in LP[m2]:
                            if X3 != P:
                                W[X3] += 1
            maxW = max(maxW, int(W.max()))
    extra = f"; U = V, max_X3 W_F(X0,X3) over the q lifts X0 = {maxW} (<= 1: no quadrilateral through X0)" if nU == len(rows) else ""
    print(f"   {os.path.basename(fn)}: q={q} |U|={nU} |V|={len(rows)}  far-set collisions (max over lifts X0) = {worst_coll}{extra}")


if __name__ == "__main__":
    print("=== round9b_local_check.py ===")
    for fn in sys.argv[1:]:
        check(fn)
