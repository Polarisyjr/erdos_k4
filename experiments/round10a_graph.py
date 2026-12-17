# Round 10a, part 1: pin down the local closure graph of round 9b (Theorem D) and its label rule,
# and verify the explicit labelling that makes the surviving graph EMPTY (so LL(q) = |V|).
#
# (K1) Independent brute force of the Wenger closure graph at the origin O of the 3D Wenger geometry
#      W(a,b,e) = {(x, a x + b, b x + e)}: vertices v = (star line l(s) = W(s,0,0), point P = l(s)(x4),
#      x4 != 0, line L through P with slope m != s); v ~ v' iff s != s' and the far sets L \ P meet.
#      Compared edge-for-edge with round9b_local_graph.build.
# (K2) Coordinates (u, r, s): u = x4, r = b(L) = (s - m) u.  Clique = fixed (u, r) = all lines through
#      the time-0 point (0, r, -r u).  Four-time edges between cliques (u,r), (u',r') (u != u'):
#      a perfect matching s -> s + delta,  delta = r'/u' - r/u + (r - r')^2/(r u - r' u'),
#      present iff delta != 0; meeting time w = (r u - r' u')/(r - r').
# (K3) Label rule.  With kappa_v = b0(s) - B(v) and lambda_v = kappa_v / r the 9b survival condition
#      H = 0 is equivalent to
#        clique edge:     lambda_v = lambda_v'
#        four-time edge:  lambda_v - lambda_v' = gamma (b0(s') - b0(s)),
#                         gamma = (u/r' - u'/r)/(u' - u);
#      and gamma * delta = 1/u - 1/u'  (so affine b0 is a coboundary).
# (K4) The labelling b0 = 0, B(v) = -r s (lambda_v = s ... up to sign) kills every edge; same for
#      b0(s) = beta s + beta0 with B(v) = beta m + beta0 - r s.  Checked for q = 5,...,19 (and 9).
# (K5) Exact 4D check: alpha(a,b,e) = -a b + b^3/e (b, e != 0), alpha = beta a + beta0 on the star,
#      random elsewhere; F_alpha has NO quadrilateral through any lift (0,0,z0,0) of the origin.
#      Also: for random labels the number of quadrilaterals through X0 counted in K^4 equals the
#      number of surviving edges predicted by H (cross-check of the 9b formula).
# Usage: python3 round10a_graph.py            (checks K1-K6)
#        python3 round10a_graph.py dumps RUNDIR (Theorem 1 labelling as round9b_local dump files)
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_local_graph import build  # noqa: E402


def brute_closure(q):
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    verts, far = [], []
    for s in range(q):
        for x4 in range(1, q):
            P = (x4, M[s, x4], 0)
            for m in range(q):
                if m == s:
                    continue
                b = A[P[1], neg[M[m, x4]]]
                e = A[P[2], neg[M[b, x4]]]
                pts = set()
                for t in range(q):
                    if t == x4:
                        continue
                    pts.add((t, A[M[m, t], b], A[M[b, t], e]))
                verts.append((s, x4, m))
                far.append(pts)
    owner = {}
    for i, pts in enumerate(far):
        for p in pts:
            owner.setdefault(p, []).append(i)
    edges = set()
    for p, lst in owner.items():
        for i in lst:
            for j in lst:
                if i < j and verts[i][0] != verts[j][0]:
                    edges.add((i, j))
    return verts, edges


def k1(q, out):
    verts, edges = brute_closure(q)
    F, V, E = build(q)
    vidx = {tuple(int(t) for t in v): i for i, v in enumerate(V)}
    E9 = set(tuple(sorted((int(row[0]), int(row[1])))) for row in E)
    # map brute-force vertex order to 9b order
    perm = [vidx[v] for v in [(int(a), int(b), int(c)) for a, b, c in verts]]
    Eb = set(tuple(sorted((perm[i], perm[j]))) for i, j in edges)
    out(f"  q={q}: |V|={len(verts)} (q(q-1)^2={q*(q-1)**2}), brute edges={len(Eb)}, 9b edges={len(E9)}, "
        f"symmetric difference={len(Eb ^ E9)}; expected q(q-1)^2(q^2-4q+5)/2={q*(q-1)**2*(q*q-4*q+5)//2}")
    return len(Eb ^ E9) == 0


def coords(F, V):
    A, M, neg = F.A, F.M, F.neg
    s, x, m = V.T
    r = M[A[s, neg[m]], x]
    return x, r, s


def k2(q, out):
    F, V, E = build(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    u, r, s = coords(F, V)
    clique = u * q + r
    ok = True
    v1, v2 = E[:, 0], E[:, 1]
    two = E[:, 4] == E[:, 5]
    # two-time edges are exactly the pairs inside a clique (u, r)
    same = clique[v1] == clique[v2]
    ok &= bool(np.all(same == two))
    sizes = np.bincount(clique, minlength=q * q)
    ok &= bool(set(sizes[sizes > 0]) == {q}) and int((sizes > 0).sum()) == (q - 1) ** 2
    ok &= int(two.sum()) == (q - 1) ** 2 * q * (q - 1) // 2
    # clique = lines through time-0 point (0, r, -r u)
    F_ = F
    # four-time structure
    four = ~two
    pairs = {}
    for i in np.nonzero(four)[0]:
        a, b = int(v1[i]), int(v2[i])
        if clique[a] > clique[b]:
            a, b = b, a
        pairs.setdefault((int(clique[a]), int(clique[b])), []).append((a, b, int(E[i, 6])))
    nmatched = len(pairs)
    perfect = all(len(p) == q and len({x for x, _, _ in p}) == q and len({y for _, y, _ in p}) == q
                  for p in pairs.values())
    # delta formula for all ordered clique pairs with u != u'
    delta_ok, w_ok, cnt_pred = True, True, 0
    for C1 in range((q) * q):
        u1, r1 = divmod(C1, q)
        if u1 == 0 or r1 == 0:
            continue
        for C2 in range(C1 + 1, q * q):
            u2, r2 = divmod(C2, q)
            if u2 == 0 or r2 == 0 or u2 == u1:
                key = (C1, C2)
                if key in pairs:
                    delta_ok = False
                continue
            den = A[M[r1, u1], neg[M[r2, u2]]]
            if r1 == r2 or den == 0:
                if (C1, C2) in pairs:
                    delta_ok = False
                continue
            dr = A[r1, neg[r2]]
            delta = A[A[M[r2, inv[u2]], neg[M[r1, inv[u1]]]], M[M[dr, dr], inv[den]]]
            w = M[den, inv[dr]]
            if delta == 0:
                if (C1, C2) in pairs:
                    delta_ok = False
                continue
            cnt_pred += 1
            if (C1, C2) not in pairs:
                delta_ok = False
                continue
            for a, b, x3 in pairs[(C1, C2)]:
                if A[s[a], delta] != s[b]:
                    delta_ok = False
                if x3 != w:
                    w_ok = False
    exp = (q - 1) ** 2 * (q - 2) * (q - 3) // 2
    out(f"  q={q}: cliques={(sizes > 0).sum()} all of size q: {bool(set(sizes[sizes > 0]) == {q})}; "
        f"two-time edges = inside-clique pairs: {bool(np.all(same == two))}; matched clique pairs={nmatched} "
        f"(predicted by delta!=0: {cnt_pred}, (q-1)^2(q-2)(q-3)/2={exp}); every matched pair a perfect "
        f"matching: {perfect}; s'=s+delta: {delta_ok}; meeting time w=(ru-r'u')/(r-r'): {w_ok}")
    # same-time cliques never adjacent (checked by delta_ok on u1==u2 branch)
    return ok and perfect and delta_ok and w_ok and nmatched == exp == cnt_pred


def H_of(F, E, b0, B):
    A, M, neg = F.A, F.M, F.neg
    v1, v2, s1, s2, x4, x2, x3 = E.T
    h = A[M[b0[s1], x4], neg[M[b0[s2], x2]]]
    h = A[h, M[B[v1], A[x3, neg[x4]]]]
    h = A[h, M[B[v2], A[x2, neg[x3]]]]
    return h


def k3(q, out, trials=5):
    F, V, E = build(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    u, r, s = coords(F, V)
    rng = np.random.default_rng(7 + q)
    v1, v2 = E[:, 0], E[:, 1]
    two = E[:, 4] == E[:, 5]
    u1, u2, r1, r2 = u[v1], u[v2], r[v1], r[v2]
    # gamma = (u1/r2 - u2/r1)/(u2 - u1) on four-time edges
    gam = np.zeros(len(E), dtype=np.int64)
    f = ~two
    num = A[M[u1[f], inv[r2[f]]], neg[M[u2[f], inv[r1[f]]]]]
    gam[f] = M[num, inv[A[u2[f], neg[u1[f]]]]]
    delta = A[s[v2], neg[s[v1]]]
    cob = A[inv[u1], neg[inv[u2]]]
    cob_ok = bool(np.all(M[gam[f], delta[f]] == cob[f]))
    agree = True
    for _ in range(trials):
        b0 = rng.integers(0, q, size=q)
        B = rng.integers(0, q, size=len(V))
        kept_H = H_of(F, E, b0, B) == 0
        kap = A[b0[s], neg[B]]
        lam = M[kap, inv[r]]
        lhs = A[lam[v1], neg[lam[v2]]]
        rhs = np.where(two, 0, M[gam, A[b0[s[v2]], neg[b0[s[v1]]]]])
        kept_L = lhs == rhs
        agree &= bool(np.all(kept_H == kept_L))
    out(f"  q={q}: lambda-form of the survival rule agrees with 9b's H on {trials} random labellings: {agree}; "
        f"gamma*delta = 1/u - 1/u' on all four-time edges: {cob_ok}")
    return agree and cob_ok


def k4(q, out):
    F, V, E = build(q)
    A, M, neg = F.A, F.M, F.neg
    u, r, s = coords(F, V)
    m = V[:, 2]
    res = []
    rng = np.random.default_rng(11 + q)
    for beta, beta0 in [(0, 0)] + [tuple(int(t) for t in rng.integers(0, q, 2)) for _ in range(3)]:
        b0 = np.array([A[M[beta, t], beta0] for t in range(q)])
        B = A[A[M[beta, m], beta0], neg[M[r, s]]]
        res.append(int((H_of(F, E, b0, B) == 0).sum()))
    out(f"  q={q}: |V|={len(V)}, |E|={len(E)}; surviving edges for b0=0,B=-rs and 3 random affine b0: {res}")
    return all(x == 0 for x in res)


def alpha0_table(q, beta=0, beta0=0, seed=0):
    """alpha(a,b,e) = -ab + b^3/e + beta a + beta0 for b,e != 0; beta a + beta0 on the star b=e=0;
    random (seed != 0) or 0 elsewhere."""
    F = GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    rng = np.random.default_rng(seed)
    T = rng.integers(0, q, size=(q, q, q)) if seed else np.zeros((q, q, q), dtype=np.int64)
    for a in range(q):
        T[a, 0, 0] = A[M[beta, a], beta0]
        for b in range(1, q):
            for e in range(1, q):
                T[a, b, e] = A[A[neg[M[a, b]], M[M[M[b, b], b], inv[e]]], A[M[beta, a], beta0]]
    return T


def W_through(F, T, X0):
    """Exact count in K^4: for the slope field F_alpha (alpha table T[a,b,e]) and a point X0, return
    the multiplicity array W(X3) = #{(l, P, L): l ∋ X0, P in l minus X0, L ∋ P, L != l, X3 in L minus P}."""
    q = F.q
    A, M, neg = F.A, F.M, F.neg
    x0, y0, z0, w0 = X0
    W = np.zeros(q ** 4, dtype=np.int64)
    for a in range(q):
        b = A[y0, neg[M[a, x0]]]
        e = A[w0, neg[M[b, x0]]]
        c = T[a, b, e]
        d = A[z0, neg[M[c, x0]]]
        for x in range(q):
            if x == x0:
                continue
            P = (x, A[M[a, x], b], A[M[c, x], d], A[M[b, x], e])
            for m_ in range(q):
                if m_ == a:
                    continue
                b2 = A[P[1], neg[M[m_, x]]]
                e2 = A[P[3], neg[M[b2, x]]]
                c2 = T[m_, b2, e2]
                d2 = A[P[2], neg[M[c2, x]]]
                t = np.array([t for t in range(q) if t != x])
                X3 = ((t * q + A[M[m_, t], b2]) * q + A[M[c2, t], d2]) * q + A[M[b2, t], e2]
                np.add.at(W, X3, 1)
    return W


def k5(q, out):
    F = GF(q)
    rng = np.random.default_rng(5 + q)
    worst = 0
    for trial in range(2):
        beta, beta0 = (0, 0) if trial == 0 else tuple(int(t) for t in rng.integers(0, q, 2))
        T = alpha0_table(q, beta, beta0, seed=100 + trial)
        for z0 in range(q):
            W = W_through(F, T, (0, 0, z0, 0))
            worst = max(worst, int(W.max()))
    # cross-check H with random labels
    Fb, V, E = build(q)
    A, M, neg = F.A, F.M, F.neg
    T = rng.integers(0, q, size=(q, q, q))
    b0 = np.array([T[s, 0, 0] for s in range(q)])
    s, x, m = V.T
    bb = M[A[s, neg[m]], x]
    ee = neg[M[bb, x]]
    B = T[m, bb, ee]
    kept = int((H_of(F, E, b0, B) == 0).sum())
    W = W_through(F, T, (0, 0, 0, 0))
    quads = int((W * (W - 1) // 2).sum())
    out(f"  q={q}: alpha_0 (two star labellings, random elsewhere): max_X3 W(X0,X3) over all q lifts X0 = {worst} "
        f"(<=1: no quadrilateral through X0); random alpha: surviving edges by H = {kept}, "
        f"sum_X3 C(W,2) in K^4 = {quads}")
    return worst <= 1 and kept == quads


def k6(q, out):
    """Prop. 4.2 algebra: for sigma = s u = s' u' the edge condition delta = sigma (1/u' - 1/u)
    is equivalent to rho'(rho+sigma) th^2 - (sigma(rho+rho') + 2 rho rho') th + rho(rho'+sigma) = 0,
    th = u/u', rho = r - sigma, and (th != 1) to u r/(r - sigma) = u' r'/(r' - sigma)."""
    F = GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    sub = lambda a, b: A[a, neg[b]]
    ok, n = True, 0
    for u in range(1, q):
        for r in range(1, q):
            for u2 in range(1, q):
                for r2 in range(1, q):
                    if u2 == u or r2 == r or M[r, u] == M[r2, u2]:
                        continue
                    den = sub(M[r, u], M[r2, u2])
                    dr = sub(r, r2)
                    delta = A[sub(M[r2, inv[u2]], M[r, inv[u]]), M[M[dr, dr], inv[den]]]
                    for sg in range(q):
                        n += 1
                        c1 = delta == M[sg, sub(inv[u2], inv[u])]
                        rho, rho2 = sub(r, sg), sub(r2, sg)
                        th = M[u, inv[u2]]
                        qv = A[A[M[M[rho2, A[rho, sg]], M[th, th]],
                                 neg[M[A[M[sg, A[rho, rho2]], M[2 % q if q != 9 else 2, M[rho, rho2]]], th]]],
                               M[rho, A[rho2, sg]]]
                        c2 = qv == 0
                        c3 = (rho != 0 and rho2 != 0 and
                              M[M[u, r], inv[rho]] == M[M[u2, r2], inv[rho2]])
                        ok &= (c1 == c2) and (c1 == c3)
    out(f"  q={q}: {n} (clique pair, sigma) cases: delta-condition <=> quadratic <=> invariant I: {ok}")
    return ok


def write_pencil_dumps(rundir, qs=(5, 7, 9, 11)):
    """Theorem 1 labelling in the dump format of round9b_local.cpp (for round9b_local_check.py)."""
    for q in qs:
        F, V, E = build(q)
        A, M, neg = F.A, F.M, F.neg
        s, x, m = V.T
        r = M[A[s, neg[m]], x]
        B = neg[M[r, s]]
        with open(os.path.join(rundir, f"localdump_{q}_pencil_1.txt"), "w") as f:
            f.write(" ".join(["0"] * q) + "\n")
            for i in range(len(V)):
                f.write(f"{s[i]} {x[i]} {m[i]} 1 {B[i]}\n")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "dumps":
        write_pencil_dumps(sys.argv[2])
        sys.exit(0)
    t0 = time.time()
    lines = []

    def out(s):
        print(s, flush=True)
        lines.append(s)
    out("=== round10a_graph.py ===")
    allok = True
    out("K1 brute-force closure graph at the origin vs round9b_local_graph.build")
    for q in [5, 7, 9]:
        allok &= k1(q, out)
    out("K2 clique/matching structure in coordinates (u, r, s)")
    for q in [5, 7, 9, 11, 13]:
        allok &= k2(q, out)
    out("K3 lambda form of the label rule")
    for q in [5, 7, 9, 11]:
        allok &= k3(q, out)
    out("K4 explicit labelling with no surviving edge")
    for q in [5, 7, 9, 11, 13, 17, 19, 23]:
        allok &= k4(q, out)
    out("K5 exact K^4 check")
    for q in [5, 7, 9, 11]:
        allok &= k5(q, out)
    out("K6 Prop. 4.2 (alpha_Q) algebra")
    for q in [5, 7, 11, 13]:
        allok &= k6(q, out)
    out(f"ALL OK: {allok}   [{time.time() - t0:.0f}s]")
