# Round 9b: checks of the structural statements in proofs/conlon_round9b_slope_fields.md.
#   K1  two-slice block formula: between x=t and x=u, F_alpha splits into q blocks g = w_t + u y_t,
#       each a lift of K_{q,q} with voltage phi(y,y') = (u-t) alpha(a,b,e), a=(y'-y)/(u-t),
#       b=(u y - t y')/(u-t), e = g - (t+u) b - t u a.
#   K2  Theorem A (generalised B1) bound  sum_t min_u q sum_g sum_{y1<y2} |D|  for alpha families,
#       and the |D| statistics (polynomial dichotomy |D| = 1 or |D| >= q/deg).
#   K3  separability <=> F_p-affine: dimension of the solution space of the block-separability
#       equations (q = 5, 7, 9) versus the dimension 3r+1 of F_p-affine maps K^3 -> K.
#   K4  Theorem B (pigeonhole with voltage images) bound, q = 5, 7.
#   K5  star example: alpha = 1 on the q Wenger lines through one point, 0 elsewhere: every
#       four-time quadrilateral through a lift X0 of that point is killed, the two-time ones survive,
#       G_X0 = (q-1)^2 disjoint K_q.
#   K6  Theorem C on search colourings (sum_X0 |U_X0| = 2(q-1) I_RB, U_X0 independent in G_X0).
# Usage: python3 round9b_bounds.py [RUNDIR]
import itertools
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_common import get_alpha, slopefield, point_lines  # noqa: E402


def block_D_stats(q, T, F):
    """For every ordered time pair (t,u) and block g, the column-difference set sizes |D(y1,y2)|.
    Returns S[t,u] = sum_g sum_{y1<y2} |D|, and a histogram of |D| values."""
    A, M, inv, neg = F.A, F.M, F.inv, F.neg
    S = np.zeros((q, q), dtype=np.int64)
    hist = np.zeros(q + 1, dtype=np.int64)
    ys = np.arange(q)
    Y, Yp = np.meshgrid(ys, ys, indexing="ij")  # rows y (time t), columns y' (time u)
    Y1, Y2 = np.array([(i, j) for i in range(q) for j in range(i + 1, q)]).T
    for t in range(q):
        for u in range(q):
            if u == t:
                continue
            du = A[u, neg[t]]
            idu = inv[du]
            a = M[A[Yp, neg[Y]], idu]
            b = M[A[M[u, Y], neg[M[t, Yp]]], idu]
            for g in range(q):
                e = A[A[g, neg[M[A[t, u], b]]], neg[M[M[t, u], a]]]
                phi = M[du, T[a, b, e]]               # q x q matrix phi[y, y']
                dcol = np.sort(A[phi[:, Y2], neg[phi[:, Y1]]], axis=0)   # q x npairs
                k = 1 + (np.diff(dcol, axis=0) != 0).sum(axis=0)
                S[t, u] += int(k.sum())
                hist += np.bincount(k, minlength=q + 1)
    return S, hist


def check_blocks(q, T, F):
    """K1: verify the block formula against the actual incidences of F_alpha."""
    LP, meta = slopefield(q, T)
    A, M, inv, neg = F.A, F.M, F.inv, F.neg
    bad = 0
    for t, u in [(0, 1), (2, 4), (q - 1, 1)]:
        Pt = LP[:, t]
        Pu = LP[:, u]
        for l in range(0, q ** 4, 7):
            X, Yp = Pt[l], Pu[l]
            xt, yt, zt, wt = X // q ** 3, (X // q ** 2) % q, (X // q) % q, X % q
            xu, yu, zu, wu = Yp // q ** 3, (Yp // q ** 2) % q, (Yp // q) % q, Yp % q
            g1 = A[wt, M[u, yt]]
            g2 = A[wu, M[t, yu]]
            du = A[u, neg[t]]
            a = M[A[yu, neg[yt]], inv[du]]
            b = M[A[M[u, yt], neg[M[t, yu]]], inv[du]]
            e = A[A[g1, neg[M[A[t, u], b]]], neg[M[M[t, u], a]]]
            phi = M[du, T[a, b, e]]
            ok = (g1 == g2) and (A[zt, phi] == zu) and (a, b, e) == (meta[l, 0], meta[l, 1], meta[l, 4])
            bad += (not ok)
    return bad


def separable_dim(q, nrows=None, seed=0):
    """K3: kernel dimension (over K, = over F_p since coefficients are +-1) of the linear conditions
    alpha(l) - alpha(l + h) - alpha(l + k) + alpha(l + h + k) = 0, h in K v(t), k in K v(u), t != u,
    v(t) = (1, -t, t^2) (lines meeting at time t differ by a multiple of v(t)).  Random subset of
    rows; then the F_p-affine basis is checked against ALL rows of a larger random sample."""
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    p = F.p
    rng = np.random.default_rng(seed)

    def vt(t):
        return np.array([1, neg[t], M[t, t]])

    def add3(x, y):
        return np.array([A[x[i], y[i]] for i in range(3)])

    def sc(lam, v):
        return np.array([M[lam, v[i]] for i in range(3)])

    def idx(v):
        return (v[0] * q + v[1]) * q + v[2]

    nrows = nrows or 4 * q ** 3
    rows = []
    for _ in range(nrows):
        t, u = rng.choice(q, 2, replace=False)
        lam, mu = rng.integers(1, q, 2)
        l = rng.integers(0, q, 3)
        h, k = sc(lam, vt(t)), sc(mu, vt(u))
        r = np.zeros(q ** 3, dtype=np.int64)
        r[idx(l)] += 1
        r[idx(add3(l, h))] -= 1
        r[idx(add3(l, k))] -= 1
        r[idx(add3(add3(l, h), k))] += 1
        rows.append(r % p)
    Mx = np.array(rows, dtype=np.int64)
    # rank mod p
    Mx = Mx.copy()
    rank, col = 0, 0
    nr, nc = Mx.shape
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if Mx[r, col] % p:
                piv = r
                break
        if piv is None:
            continue
        Mx[[rank, piv]] = Mx[[piv, rank]]
        invp = pow(int(Mx[rank, col]), p - 2, p)
        Mx[rank] = (Mx[rank] * invp) % p
        nz = np.nonzero(Mx[:, col])[0]
        nz = nz[nz != rank]
        if len(nz):
            Mx[nz] = (Mx[nz] - np.outer(Mx[nz, col], Mx[rank])) % p
        rank += 1
    kernel_dim_upper = q ** 3 - rank
    # F_p-affine maps: coordinate functions x -> phi_i(x) with phi_i F_p-linear K -> K;
    # over K (as functions K -> K) they span x^{p^j}, j < r.  Check that they satisfy all rows.
    r_ = 1 if p == q else 2
    funcs = [np.ones(q ** 3, dtype=np.int64)]
    grid = np.array(list(itertools.product(range(q), repeat=3)))
    for coord in range(3):
        for j in range(r_):
            f = grid[:, coord].copy()
            for _ in range(j):  # Frobenius x -> x^p
                f = np.array([F.M[F.M[x, x], x] if p == 3 else x for x in f])
            funcs.append(f)
    # verify each basis function satisfies a fresh random sample of conditions (field arithmetic)
    viol = 0
    for _ in range(3000):
        t, u = rng.choice(q, 2, replace=False)
        lam, mu = rng.integers(1, q, 2)
        l = rng.integers(0, q, 3)
        h, k = sc(lam, vt(t)), sc(mu, vt(u))
        i1, i2, i3, i4 = idx(l), idx(add3(l, h)), idx(add3(l, k)), idx(add3(add3(l, h), k))
        for f in funcs:
            val = A[A[f[i1], neg[f[i2]]], A[neg[f[i3]], f[i4]]]
            viol += (val != 0)
    return kernel_dim_upper, len(funcs), viol


def wenger_two_paths(q, F):
    """All 2-paths in the 3D Wenger geometry: arrays (X, Y, Z, l1, l2) with lines l1 = XY, l2 = YZ."""
    A, M, neg = F.A, F.M, F.neg
    # lines (a,b,e) -> points by time
    a, b, e = [g.ravel() for g in np.meshgrid(*[np.arange(q)] * 3, indexing="ij")]
    LPw = np.zeros((q ** 3, q), dtype=np.int64)
    for x in range(q):
        LPw[:, x] = (x * q + A[M[a, x], b]) * q + A[M[b, x], e]
    order = np.argsort(LPw.ravel(), kind="stable")
    PLw = (order // q).reshape(q ** 3, q)
    out = []
    for Y in range(q ** 3):
        xY = Y // (q * q)
        for l1, l2 in itertools.permutations(PLw[Y], 2):
            xs = np.array([x for x in range(q) if x != xY])
            X = LPw[l1, xs]
            Z = LPw[l2, xs]
            XX = np.repeat(X, len(xs))
            ZZ = np.tile(Z, len(xs))
            out.append(np.stack([XX, np.full(len(XX), Y), ZZ, np.full(len(XX), l1), np.full(len(XX), l2)], 1))
    return np.concatenate(out), LPw, PLw


def theorem_B_bound(q, T, F, P):
    """K4: (q-1)^2 I_RB <= q * sum_{unordered Wenger pairs} |Im v|.  P = wenger_two_paths output."""
    A, M, neg = F.A, F.M, F.neg
    X, Y, Z, l1, l2 = P.T
    xX, xY, xZ = X // (q * q), Y // (q * q), Z // (q * q)
    Tw = T.reshape(-1)
    v = A[M[Tw[l1], A[xY, neg[xX]]], M[Tw[l2], A[xZ, neg[xY]]]]
    m = X < Z
    key = (X[m] * q ** 3 + Z[m]) * q + v[m]
    nimg = len(np.unique(key))
    return q * nimg / (q - 1) ** 2


def star_example(q):
    """K5: alpha = 1 on the q Wenger lines through the origin, 0 elsewhere.  For the lifts X0 of the
    origin: W_F(X0, X3) for X3 off time 0 must be <= 1 (every four-time quadrilateral through X0 is
    killed), and at time 0 the points with W >= 2 must number (q-1)^2, each with W = q (the
    two-time cliques survive), so G_X0 = (q-1)^2 disjoint K_q and alpha(G_X0) = (q-1)^2."""
    T = np.zeros((q, q, q), dtype=np.int64)
    T[:, 0, 0] = 1   # Wenger lines through (0,0,0): b = 0, e = 0
    LP, meta = slopefield(q, T)
    PL = point_lines(q, LP)
    NP = q ** 4
    out = []
    for z0 in range(q):
        X0 = z0 * q  # (x,y,z,w) = (0,0,z0,0)
        W = np.zeros(NP, dtype=np.int64)
        for l in PL[X0]:
            for P in LP[l]:
                if P == X0:
                    continue
                for m in PL[P]:
                    if m == l:
                        continue
                    for X3 in LP[m]:
                        if X3 != P:
                            W[X3] += 1
        t3 = np.arange(NP) // q ** 3
        off = int((W[t3 != 0] >= 2).sum())
        at0 = W[t3 == 0]
        out.append((off, int((at0 >= 2).sum()), tuple(sorted(set(at0[at0 >= 2].tolist())))))
    return out


def theorem_C_check(q, T, col):
    """K6: for every base point X0, U_X0 = {(l, P, L): l through X0, P in l minus X0, L through P,
    L != l, l and L coloured differently}.  Check sum |U_X0| = 2(q-1) I_RB, and that the far sets
    L minus P (v in U_X0) are pairwise disjoint (= U_X0 independent in G_X0).  Also report
    max |U_X0| / (q-1)^2 and the mean."""
    LP, meta = slopefield(q, T)
    PL = point_lines(q, LP)
    NP = q ** 4
    dR = np.bincount(LP[col == 1].ravel(), minlength=NP)
    dB = np.bincount(LP[col == 2].ravel(), minlength=NP)
    I = int((dR * dB).sum())
    tot, bad, badR, mx = 0, 0, 0, 0
    for X0 in range(NP):
        far = {1: [], 2: []}      # split by the colour of the star line l
        n = 0
        for l in PL[X0]:
            if col[l] == 0:
                continue
            for P in LP[l]:
                if P == X0:
                    continue
                for L in PL[P]:
                    if L == l or col[L] == 0 or col[L] == col[l]:
                        continue
                    n += 1
                    far[int(col[l])].extend(int(X) for X in LP[L] if X != P)
        tot += n
        mx = max(mx, n)
        allf = far[1] + far[2]
        bad += len(allf) - len(set(allf))
        badR += sum(len(f) - len(set(f)) for f in far.values())
    return I, tot, 2 * (q - 1) * I, bad, badR, mx / (q - 1) ** 2, tot / NP / (q - 1) ** 2


if __name__ == "__main__":
    t0 = time.time()
    print("=== round9b_bounds.py ===")
    print("--- K1  two-slice block formula (every 7th line, three time pairs)")
    for q in [5, 7, 9]:
        F = GF(q)
        for kind in ["rand", "a2", "b2"]:
            T = get_alpha(q, kind)
            print(f"   q={q} alpha={kind:5s}: mismatches = {check_blocks(q, T, F)}")

    print("--- K2  Theorem A bound  sum_t min_u q*S[t,u]  (S = sum_g sum_{y1<y2} |D|), and |D| histogram")
    print("        columns: alpha, q, bound/q^6, bound/(q^4(q-1)/2), mean|D|/q, |D|-histogram {size: count}")
    for q in [5, 7, 9, 11, 13]:
        F = GF(q)
        kinds = ["const", "e", "k2", "twoval", "a2", "a3", "fa", "b2", "a2e", "a2p", "rand"]
        if q == 9:
            kinds.append("norm")
        for kind in kinds:
            T = get_alpha(q, kind)
            S, hist = block_D_stats(q, T, F)
            S2 = S + np.diag([10 ** 18] * q)
            bound = q * S2.min(axis=1).sum()
            meanD = (hist * np.arange(q + 1)).sum() / hist.sum()
            h = {k: int(v) for k, v in enumerate(hist) if v}
            hs = str(h) if len(h) <= 6 else f"min={min(h)} max={max(h)} (#|D|=1: {h.get(1, 0)}/{hist.sum()})"
            print(f"   {kind:6s} q={q:2d}: bound/q^6={bound / q ** 6:.4f}  bound/(q^4(q-1)/2)={bound / (q ** 4 * (q - 1) / 2):7.3f}"
                  f"  mean|D|/q={meanD / q:.3f}  {hs}")
        sys.stdout.flush()

    print("--- K3  block-separable alpha  <=>  F_p-affine alpha")
    for q in [5, 7, 9]:
        kd, nf, viol = separable_dim(q)
        print(f"   q={q}: kernel dim of sampled separability system = {kd}; F_p-affine basis size = {nf}; "
              f"violations of affine basis on 3000 fresh conditions = {viol}")

    print("--- K4  Theorem B (pigeonhole with voltage images): bound/q^6")
    for q in [5, 7]:
        F = GF(q)
        P, _, _ = wenger_two_paths(q, F)
        for kind in ["const", "e", "k2", "a2", "a3", "rand"]:
            T = get_alpha(q, kind)
            bnd = theorem_B_bound(q, T, F, P)
            print(f"   q={q} alpha={kind:5s}: bound/q^6 = {bnd / q ** 6:.4f}")

    print("--- K5  star example alpha = 1 on the Wenger star of the origin, 0 elsewhere (lifts X0 of the origin)")
    for q in [5, 7]:
        res = star_example(q)
        print(f"   q={q}: per lift X0: (#X3 off time 0 with W>=2, #X3 at time 0 with W>=2, values of W there) = "
              f"{sorted(set(res))};  (q-1)^2 = {(q - 1) ** 2}")
    print("--- K6  Theorem C on search colourings: sum_X0 |U_X0| = 2(q-1) I_RB and U_X0 independent")
    rundir = sys.argv[1] if len(sys.argv) > 1 else None
    if rundir:
        import re
        best = {}
        for fn in sorted(os.listdir(rundir)):
            if not fn.startswith("search") or not fn.endswith(".log"):
                continue
            for line in open(os.path.join(rundir, fn)):
                m = re.search(r"inc_(\w+?)_(\d+)\.txt seed=(\d+) mode=(\w+) .*I_RB=(\d+) .*init=(\S+)", line)
                if not m:
                    continue
                tag, q, seed, mode, I, init = m.group(1), int(m.group(2)), m.group(3), m.group(4), int(m.group(5)), m.group(6)
                if q not in (5, 7):
                    continue
                f = os.path.join(rundir, f"col_{tag}_{q}_{mode}_{'seed' if init != '-' else 'rnd'}_{seed}.txt")
                if (tag, q, mode) not in best or I > best[(tag, q, mode)][0]:
                    best[(tag, q, mode)] = (I, f)
        print("        (all-collisions must be 0 for 2+2-free colourings; same-star-colour collisions must be 0 for")
        print("         RRBB-free colourings: Theorem C' gives I_RB <= (1/(q-1)) sum_X0 alpha(G_X0) in that case)")
        for (tag, q, mode), (I, f) in sorted(best.items()):
            if tag not in ("a2", "rand1", "k2", "fa1", "a3", "const"):
                continue
            T = np.load(os.path.join(rundir, f"alpha_{tag}_{q}.npy"))
            col = np.loadtxt(f, dtype=np.int64)
            I2, tot, rhs, bad, badR, mxr, mean = theorem_C_check(q, T, col)
            print(f"   {tag:6s} q={q} mode={mode:4s}: I_RB={I2}  sum|U_X0|={tot}  2(q-1)I_RB={rhs}  "
                  f"all-collisions={bad}  same-star-colour collisions={badR}  "
                  f"max|U_X0|/(q-1)^2={mxr:.3f}  mean|U_X0|/(q-1)^2={mean:.3f}")
    print(f"done in {time.time() - t0:.1f}s")


def clique_matching_structure(q):
    """K7: the Wenger-level closure graph at the origin = (q-1)^2 disjoint K_q (two-time edges; the
    clique of v is (x4, point of L(v) at time 0)) plus, between two cliques with different star times,
    either nothing or a perfect matching (four-time edges)."""
    from round9b_local_graph import build
    F, V, E = build(q)
    A, M, neg = F.A, F.M, F.neg
    s, x, m = V.T
    b = M[A[s, neg[m]], x]
    e = neg[M[b, x]]
    cid = (x * q + b) * q + e
    uc, inv, cnt = np.unique(cid, return_inverse=True, return_counts=True)
    two = E[:, 4] == E[:, 5]
    same_clique_two = bool(np.all(inv[E[two, 0]] == inv[E[two, 1]]))
    full_cliques = int(two.sum()) == len(uc) * q * (q - 1) // 2
    c1, c2 = inv[E[~two, 0]], inv[E[~two, 1]]
    lo, hi = np.minimum(c1, c2), np.maximum(c1, c2)
    pk, pc = np.unique(lo * len(uc) + hi, return_counts=True)
    layer = x[np.array([np.nonzero(inv == k)[0][0] for k in range(len(uc))])]
    same_layer = int((layer[pk // len(uc)] == layer[pk % len(uc)]).sum())
    return (len(uc), sorted(set(cnt.tolist())), same_clique_two, full_cliques, sorted(set(pc.tolist())),
            len(pk), (q - 1) ** 2 * (q - 2) * (q - 3) // 2, same_layer)


if __name__ == "__main__":
    print("--- K7  clique-matching structure of the Wenger-level closure graph at a point")
    for q in [5, 7, 9, 11, 13]:
        r = clique_matching_structure(q)
        print(f"   q={q}: #cliques={r[0]} (=(q-1)^2={(q - 1) ** 2}), clique sizes={r[1]}, two-time edges inside cliques={r[2]}, "
              f"cliques complete={r[3]}; four-time edges per joined clique pair={r[4]}, #joined pairs={r[5]} "
              f"(formula (q-1)^2(q-2)(q-3)/2={r[6]}), joined pairs in the same star-time layer={r[7]}")
