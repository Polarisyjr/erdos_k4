# Round 11a, task 2 checks.
# (I1) Counting identity.  Independent count of quadrilaterals of F_alpha in K^4 from 2-step paths:
#      W(X,Y) = #{2-step paths X - P - Y}, sum over ordered (X,Y) of C(W,2) = 4 N_C4, split by
#      x_X = x_Y (two-time quadrilaterals) or not (four-time).  Compared with
#      sum over Wenger base points of e_clique(G_X0), e_match(G_X0) from round11a_core (times q lifts).
# (I2) Flat-star space: dimension of {alpha : alpha affine along every star of every Wenger point of
#      the chosen times}, i.e. affine along every line of K^3 = (a,b,e)-space with direction
#      v(x) = (1,-x,x^2), x in a time set X.  Expect span{1,a,b,e,b^2-ae} (dim 5) once |X| >= 5.
# Usage: python round11a_identity.py
import os
import sys
import itertools

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round11a_core import Geometry, alpha_table, count_edges  # noqa: E402


def quad_count_direct(q, T, F):
    A, M, neg = F.A, F.M, F.neg
    # all lines of F_alpha: (a,b,e,d) -> points at each x
    a, b, e, d = np.meshgrid(*(np.arange(q),) * 4, indexing="ij")
    a, b, e, d = (z.reshape(-1) for z in (a, b, e, d))
    c = T[a, b, e]
    X = np.arange(q)
    y = A[M[a[:, None], X[None, :]], b[:, None]]
    z = A[M[c[:, None], X[None, :]], d[:, None]]
    w = A[M[b[:, None], X[None, :]], e[:, None]]
    pid = ((X[None, :] * q + y) * q + z) * q + w             # (nL, q)
    nP = q ** 4
    # lines through each point
    order = np.argsort(pid.reshape(-1), kind="stable")
    Lof = (order // q).reshape(nP, q)                         # each point has degree q
    assert np.all(np.bincount(pid.reshape(-1), minlength=nP) == q)
    W = {}
    cnt2 = cnt4 = 0
    from collections import Counter
    C = Counter()
    for P in range(nP):
        ls = Lof[P]
        others = []
        for l in ls:
            pts = pid[l]
            others.append(pts[pts != P])
        for i in range(q):
            for j in range(q):
                if i == j:
                    continue
                for X1 in others[i]:
                    for Y1 in others[j]:
                        if X1 < Y1:
                            C[(int(X1), int(Y1))] += 1
    s2 = s4 = 0
    for (X1, Y1), w_ in C.items():
        k = w_ * (w_ - 1) // 2
        if X1 // q ** 3 == Y1 // q ** 3:
            s2 += k
        else:
            s4 += k
    # unordered pairs: each quadrilateral has 2 diagonals -> sum over unordered pairs C(W,2) = 2 N
    return s2, s4


def flat_dim(q, times):
    F = GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    rows = []
    # alpha affine along the line {p0 + t v}: for q prime: second differences; for general q:
    # values f(p0 + t v) = f(p0) + t (f(p0+v) - f(p0))  for all t != 0,1
    idx = lambda a, b, e: (a * q + b) * q + e
    for x in times:
        v = (1, neg[x], M[x, x])
        seen = set()
        for p in itertools.product(range(q), repeat=3):
            # canonical base point: a = 0 on the line
            p0 = (0, A[p[1], M[p[0], x]], A[p[2], neg[M[p[0], M[x, x]]]])
            if p0 in seen:
                continue
            seen.add(p0)
            pts = [(A[p0[0], M[t, v[0]]], A[p0[1], M[t, v[1]]], A[p0[2], M[t, v[2]]]) for t in range(q)]
            for t in range(2, q):
                r = np.zeros(q ** 3, dtype=np.int64)
                # f(pt) - f(p0) - t (f(p1) - f(p0)) = 0  ->  coefficients
                r[idx(*pts[t])] = A[r[idx(*pts[t])], 1]
                r[idx(*pts[0])] = A[r[idx(*pts[0])], A[neg[1], t]]     # -1 + t
                r[idx(*pts[1])] = A[r[idx(*pts[1])], neg[t]]
                rows.append(r)
    Mx = np.array(rows)
    rank = rank_gf(Mx, F)
    return q ** 3 - rank


def rank_gf(Mx, F):
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    Mx = Mx.copy()
    nr, nc = Mx.shape
    r = 0
    for col in range(nc):
        piv = np.nonzero(Mx[r:, col])[0]
        if len(piv) == 0:
            continue
        p = r + piv[0]
        Mx[[r, p]] = Mx[[p, r]]
        Mx[r] = M[Mx[r], inv[Mx[r, col]]]
        nz = np.nonzero(Mx[:, col])[0]
        nz = nz[nz != r]
        if len(nz):
            f = Mx[nz, col]
            Mx[nz] = A[Mx[nz], neg[M[f[:, None], Mx[r][None, :]]]]
        r += 1
        if r == nr:
            break
    return r


def in_span_check(q):
    """Verify 1,a,b,e,b^2-ae are flat along all v(x)."""
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    ok = True
    for kind in ["Q"]:
        T = alpha_table(q, kind, F=F)
        for x in range(q):
            for y in range(q):
                for w in range(q):
                    vals = []
                    for a in range(q):
                        b = A[y, neg[M[a, x]]]
                        e = A[w, neg[M[b, x]]]
                        vals.append(T[a, b, e])
                    d1 = A[vals[1], neg[vals[0]]]
                    ok &= all(vals[t] == A[vals[0], M[t, d1]] for t in range(q))
    return ok


if __name__ == "__main__":
    print("=== round11a_identity.py ===")
    print("(I1) sum_X0 e_clique(G_X0) = 4 Q_2,  sum_X0 e_match(G_X0) = 4 Q_4   (X0 over K^4 = q x Wenger base points)")
    for q in [5, 7]:
        G = Geometry(q)
        for kind in ["rand", "a2", "Q", "alpha0"]:
            T = alpha_table(q, kind, F=G.F)
            cd = G.collision_data(T)
            ec = sum(count_edges(g, t)[0] for g, t in cd)
            em = sum(count_edges(g, t)[1] for g, t in cd)
            s2, s4 = quad_count_direct(q, T, G.F)
            # s2, s4 = sum over unordered endpoint pairs of C(W,2) = 2 Q_2, 2 Q_4
            Q2, Q4 = s2 // 2, s4 // 2
            print(f"  q={q} {kind:7s}: direct K^4 count Q_2={Q2}, Q_4={Q4}, N_C4={Q2 + Q4} "
                  f"({(Q2 + Q4) / (q ** 4 * (q - 1) ** 2 * (q * q - 4 * q + 5) / 8):.3f} x E_random); "
                  f"q*sum e_clique={q * ec} vs 4Q_2={4 * Q2}: {q * ec == 4 * Q2}; q*sum e_match={q * em} vs 4Q_4={4 * Q4}: "
                  f"{q * em == 4 * Q4}", flush=True)
    print("(I2) dimension of the flat-star space (alpha affine along every line of direction v(x), x in X)")
    for q in [5, 7, 9, 11]:
        print(f"  q={q}: b^2-ae flat everywhere: {in_span_check(q)}; dims for |X|=1..6 (or q): "
              f"{[flat_dim(q, list(range(k))) for k in range(1, min(q, 6) + 1)]}", flush=True)
