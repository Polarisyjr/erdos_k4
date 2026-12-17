# Round 9b: the Wenger-level closure graph at a base point (section 4 of the round 9b note).
# Base point X0-bar = origin of the 3D Wenger geometry (Heisenberg translations make every base
# point look like this; alpha is then replaced by its translate).  Vertices v = (s, x4, m):
#   star line l(s) = W(s,0,0), the point X4 = l(s)(x4) (x4 != 0), and the line L(v) of slope m != s
#   through X4, L(v) = W(m, (s-m) x4, -(s-m) x4^2).  v -> L(v) is injective.
# Edges = Wenger quadrilaterals X0 - X4 - X3 - X2 - X0 through the origin:
#   (v1, v2) with s1 != s2, L(v1), L(v2) meeting at X3 (times x3 != x4, x2), all four lines and
#   points distinct.  In F_alpha such an edge is a quadrilateral through the lift X0 iff
#   H = b0(s1) x4 - b0(s2) x2 + B(v1)(x3 - x4) + B(v2)(x2 - x3) = 0,
#   with b0(s) = alpha(l(s)), B(v) = alpha(L(v)).
# Writes:  nV nE q / then per vertex "s x4 m" / then per edge "v1 v2 s1 s2 x4 x2 x3" plus the
# field tables (add, mul) so that the C++ local search can evaluate H.
# Usage: python3 round9b_local_graph.py q outfile
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402


def build(q):
    F = GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    V = [(s, x, m) for s in range(q) for x in range(1, q) for m in range(q) if m != s]
    V = np.array(V)
    s, x, m = V.T
    sm = A[s, neg[m]]
    a = m
    b = M[sm, x]
    e = neg[M[b, x]]
    nV = len(V)
    I, J = np.triu_indices(nV, 1)
    da = A[a[I], neg[a[J]]]
    db = A[b[I], neg[b[J]]]
    de = A[e[I], neg[e[J]]]
    meet = (da != 0) & (M[de, da] == M[db, db])
    meet &= (s[I] != s[J])
    I, J = I[meet], J[meet]
    da, db = da[meet], db[meet]
    x3 = M[neg[db], inv[da]]           # (b2 - b1)/(a1 - a2)
    ok = (x3 != x[I]) & (x3 != x[J])
    I, J, x3 = I[ok], J[ok], x3[ok]
    # distinct points: X4 != X2 holds since s1 != s2 and both off the origin; X3 != X0 since X3 on
    # L(v1) which does not pass through the origin; lines distinct since s1 != s2 and L(v) not star.
    E = np.stack([I, J, s[I], s[J], x[I], x[J], x3], axis=1)
    return F, V, E


if __name__ == "__main__":
    q = int(sys.argv[1])
    F, V, E = build(q)
    with open(sys.argv[2], "w") as f:
        f.write(f"{len(V)} {len(E)} {q}\n")
        np.savetxt(f, F.A, fmt="%d")
        np.savetxt(f, F.M, fmt="%d")
        np.savetxt(f, V, fmt="%d")
        np.savetxt(f, E, fmt="%d")
    twotime = int((E[:, 4] == E[:, 5]).sum())
    print(f"q={q}: |V|={len(V)} = q(q-1)^2, |E|={len(E)}, two-time edges={twotime}, "
          f"four-time edges={len(E) - twotime}; Wenger quads through a point expected "
          f"4*Q_W/q^3 = {4 * (q ** 4 * (q - 1) ** 2 * (q * q - 4 * q + 5) // 8) // q ** 3}")
