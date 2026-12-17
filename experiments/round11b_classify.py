# Round 11b, part 1: classification of homogeneous slope fields by exact linear algebra over GF(q).
# alpha : K^3 -> K is homogeneous iff alpha o tau - alpha in span{1,a,b} for every Heisenberg
# base-point translation tau.  Since span{1,a,b} is tau-invariant, the set of good tau is a group,
# so it suffices to impose the condition on a generating set:
#     b -> b + beta (beta in an F_p basis), e -> e + eps (eps in an F_p basis),
#     g_t : (a,b,e) -> (a, b + t a, e + 2 t b + t^2 a)   (t in an F_p basis).
# Unknowns: the q^3 values of alpha plus 3 coefficients (c0,c1,c2) per generator.  The solution
# space projects injectively to alpha, so dim{homogeneous alpha} = #columns - rank.
# Prediction (round 11b Thm 1): dim = q + 3 for q odd and for q = 2^r >= 8, dim = q + 4 for q = 4,
# spanned by delta_{a=a0} (a0 in K), b, e, b^2 - a e  (+ a b + e^2 when q = 4).
# Also: (i) each predicted basis function passes the full test over all q^3 translations;
# (ii) the predicted fibered symmetries map F_alpha onto F_alpha' (checked on all lines).
# Usage: python round11b_classify.py 4,5,7,8,9,11
import sys
import time
import numpy as np
from round11b_common import GF, tau_params, in_span_1ab, alpha_table


def rank_gf(F, R):
    """rank of matrix R (entries in GF(q) as ints) by Gaussian elimination with lookup tables."""
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    R = R.copy()
    nr, nc = R.shape
    rank = 0
    row = 0
    for col in range(nc):
        if row >= nr:
            break
        nz = np.flatnonzero(R[row:, col])
        if len(nz) == 0:
            continue
        piv = row + nz[0]
        if piv != row:
            R[[row, piv]] = R[[piv, row]]
        R[row] = M[inv[R[row, col]], R[row]]
        below = row + 1 + np.flatnonzero(R[row + 1:, col])
        if len(below):
            fac = R[below, col]
            R[below] = A[R[below], neg[M[fac[:, None], R[row][None, :]]]]
        row += 1
        rank += 1
    return rank


def generators(F):
    q = F.q
    gens = []
    for beta in F.fp_basis():
        gens.append(("b+", beta))
    for eps in F.fp_basis():
        gens.append(("e+", eps))
    for t in F.fp_basis():
        gens.append(("g", t))
    maps = []
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    e = np.arange(q)[None, None, :] * np.ones((q, q, 1), dtype=np.int64)
    A, M = F.A, F.M
    for kind, v in gens:
        if kind == "b+":
            maps.append((a, A[b, v], e))
        elif kind == "e+":
            maps.append((a, b, A[e, v]))
        else:
            maps.append((a, A[b, M[v, a]], A[A[e, M[M[F.two, v], b]], M[M[v, v], a]]))
    return gens, maps


def dim_homogeneous(F):
    q = F.q
    gens, maps = generators(F)
    ng = len(gens)
    nc = q ** 3 + 3 * ng
    rows = []
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    idx = (np.arange(q)[:, None, None] * q * q + np.arange(q)[None, :, None] * q + np.arange(q)[None, None, :])
    one, mone = 1, int(F.neg[1])
    for gi, (ga, gb, ge) in enumerate(maps):
        img = (ga * q * q + gb * q + ge).ravel()
        src = idx.ravel()
        R = np.zeros((q ** 3, nc), dtype=np.int64)
        rr = np.arange(q ** 3)
        R[rr, img] = F.A[R[rr, img], one]
        R[rr, src] = F.A[R[rr, src], mone]
        base = q ** 3 + 3 * gi
        R[rr, base] = mone
        R[rr, base + 1] = F.neg[a.ravel()]
        R[rr, base + 2] = F.neg[b.ravel()]
        rows.append(R)
    R = np.concatenate(rows)
    rk = rank_gf(F, R)
    return nc - rk


def full_check(F, T):
    q = F.q
    for x0 in range(q):
        for y0 in range(q):
            for w0 in range(q):
                ta, tb, te = tau_params(F, x0, y0, w0)
                if not in_span_1ab(F, F.S[T[ta, tb, te], T]):
                    return False
    return True


def basis(F):
    q, A, M = F.q, F.A, F.M
    out = []
    for a0 in range(q):
        f = np.zeros(q, dtype=np.int64)
        f[a0] = 1
        out.append((f"delta_a={a0}", alpha_table(F, f=f)))
    out.append(("b", alpha_table(F, nu=1)))
    out.append(("e", alpha_table(F, mu=1)))
    out.append(("b^2-ae", alpha_table(F, kQ=1)))
    if q == 4:
        a = np.arange(q)[:, None, None]
        b = np.arange(q)[None, :, None]
        e = np.arange(q)[None, None, :]
        out.append(("ab+e^2", (A[M[a, b], M[e, e]] * np.ones((1, 1, 1), dtype=np.int64)).astype(np.int64)))
    return out


def symmetry_check(F, T, Tprime_fn, phi, trials=None):
    """check phi(F_T) == F_T' on all lines: phi maps points (x,y,z,w) -> (x',y',z',w')."""
    q, A, M = F.q, F.A, F.M
    lines = set()
    for a in range(q):
        for b in range(q):
            for e in range(q):
                c = T[a, b, e]
                for d in range(q):
                    pts = tuple(sorted(phi((x, A[M[a, x], b], A[M[c, x], d], A[M[b, x], e])) for x in range(q)))
                    lines.add(pts)
    Tp = Tprime_fn
    lines2 = set()
    for a in range(q):
        for b in range(q):
            for e in range(q):
                c = Tp[a, b, e]
                for d in range(q):
                    lines2.add(tuple(sorted((x, A[M[a, x], b], A[M[c, x], d], A[M[b, x], e]) for x in range(q))))
    return lines == lines2


if __name__ == "__main__":
    qs = [int(t) for t in sys.argv[1].split(",")]
    print("=== round11b_classify.py: dimension of the space of homogeneous alpha ===")
    for q in qs:
        F = GF(q)
        t0 = time.time()
        d = dim_homogeneous(F)
        B = basis(F)
        okall = all(full_check(F, T) for _, T in B)
        # linear independence of the predicted basis: rank of the q^3 x |B| matrix
        Mb = np.stack([T.ravel() for _, T in B], 1)
        rk = rank_gf(F, Mb.T.copy())
        pred = q + 4 if q == 4 else q + 3
        print(f"q={q}: dim(homogeneous) = {d}  (predicted {pred});  predicted basis: {len(B)} functions, "
              f"rank {rk}, all pass the full q^3-translation test: {okall}  [{time.time() - t0:.1f}s]",
              flush=True)
        if q in (8,):
            a = np.arange(q)[:, None, None]
            b = np.arange(q)[None, :, None]
            e = np.arange(q)[None, None, :]
            T = (F.A[F.M[a, b], F.M[e, e]]).astype(np.int64)
            print(f"   q={q}: ab+e^2 homogeneous? {full_check(F, T)} (expected False)")
    # fibered symmetries (odd q): torus, shear, z-scaling, Frobenius; checked on all lines for q=5,7
    print("--- fibered symmetries act on alpha as predicted (all lines compared) ---")
    for q in [5, 7, 9]:
        F = GF(q)
        A, M, neg, inv = F.A, F.M, F.neg, F.inv
        rng = np.random.default_rng(q)
        f = rng.integers(0, q, q)
        kQ, mu = 2 % q, 3 % q
        T = alpha_table(F, f=f, kQ=kQ, mu=mu)
        lam, mm, nu, kap = 2, 3, 1, 4 % q
        # phi(x,y,z,w) = (lam x, nu x + mm y, kap z, lam mm w)   [Wenger: (a,b,e)->((mm a+nu)/lam, mm b, lam mm e)]
        phi = lambda P: (int(M[lam, P[0]]), int(A[M[nu, P[0]], M[mm, P[1]]]), int(M[kap, P[2]]), int(M[M[lam, mm], P[3]]))
        # predicted alpha'(a',b',e') = kap/lam * alpha(a,b,e) with a = (lam a' - nu)/mm, b = b'/mm, e = e'/(lam mm)
        Tp = np.zeros_like(T)
        for a2 in range(q):
            for b2 in range(q):
                for e2 in range(q):
                    a1 = M[A[M[lam, a2], neg[nu]], inv[mm]]
                    b1 = M[b2, inv[mm]]
                    e1 = M[e2, inv[M[lam, mm]]]
                    Tp[a2, b2, e2] = M[M[kap, inv[lam]], T[a1, b1, e1]]
        ok1 = symmetry_check(F, T, Tp, phi)
        # predicted closed form: kap/lam [ f((lam a - nu)/mm) + kQ mm^-2 ((b)^2 - a e) + kQ nu/(lam mm^2) e + mu e/(lam mm) ]
        a = np.arange(q)[:, None, None]
        fp = np.array([M[M[kap, inv[lam]], f[M[A[M[lam, x], neg[nu]], inv[mm]]]] for x in range(q)])
        c = M[kap, inv[lam]]
        kQp = M[c, M[kQ, inv[M[mm, mm]]]]
        mup = M[c, A[M[kQ, M[nu, inv[M[lam, M[mm, mm]]]]], M[mu, inv[M[lam, mm]]]]]
        Tform = alpha_table(F, f=fp, kQ=kQp, mu=mup)
        print(f"q={q}: torus+shear+z-scale maps F_alpha onto F_alpha' : {ok1};  closed form "
              f"(f,kQ,mu) -> (c f((lam a-nu)/m), c kQ/m^2, c(kQ nu/(lam m^2) + mu/(lam m))) matches: {bool((Tform == Tp).all())}")
