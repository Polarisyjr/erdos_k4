# Round 11b, part 4: "almost homogeneous" slope fields.
#  A1 S(alpha) = {tau : alpha o tau - alpha in span{1,a,b}} is a subgroup of the Heisenberg group:
#     checked on random alpha and on alpha = homogeneous + structured perturbations (closure under
#     composition of all pairs).  Also: dimension of the space of alpha that are homogeneous only
#     with respect to an index-p subgroup S < Heis (q = 9), by the same exact linear algebra as
#     round11b_classify (generators of S only).
#  A2 noise model: alpha = alpha_hom + (random values on a rho-fraction of the q^3 Wenger lines).
#     Reports the mean distance of alpha o tau - alpha to span{1,a,b} (homogeneity defect) and
#     the mean exact alpha(G_X0) over random base points (q = 7), to see whether CL(alpha) moves
#     with the defect.
# Usage: python round11b_almost.py A1 | A2
import sys
import time
import numpy as np
from multiprocessing import Pool
from round11b_common import GF, tau_params, in_span_1ab, alpha_table, local_graph_fast, mis, homogeneity_profile
from round11b_classify import rank_gf




def S_of(F, T):
    q = F.q
    S = []
    for x0 in range(q):
        for y0 in range(q):
            for w0 in range(q):
                ta, tb, te = tau_params(F, x0, y0, w0)
                if in_span_1ab(F, F.S[T[ta, tb, te], T]):
                    S.append((x0, y0, w0))
    return S


def closure_ok(F, S):
    """check S is closed under composition, using the action on line tables."""
    q = F.q
    maps = {}
    for g in S:
        ta, tb, te = tau_params(F, *g)
        maps[g] = (ta * q * q + tb * q + te).ravel()
    imgs = {tuple(v.tolist()): g for g, v in maps.items()}
    ok = True
    for g in S:
        for h in S:
            comp = maps[g][maps[h]]
            if tuple(comp.tolist()) not in imgs:
                ok = False
    return ok


def dim_S_homogeneous(F, gens):
    """dimension of {alpha : alpha o g - alpha in span{1,a,b} for g in gens}; gens = list of maps."""
    q = F.q
    ng = len(gens)
    nc = q ** 3 + 3 * ng
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    idx = (np.arange(q)[:, None, None] * q * q + np.arange(q)[None, :, None] * q + np.arange(q)[None, None, :])
    rows = []
    for gi, (ga, gb, ge) in enumerate(gens):
        img = (ga * q * q + gb * q + ge).ravel()
        src = idx.ravel()
        R = np.zeros((q ** 3, nc), dtype=np.int64)
        rr = np.arange(q ** 3)
        R[rr, img] = F.A[R[rr, img], 1]
        R[rr, src] = F.A[R[rr, src], F.neg[1]]
        base = q ** 3 + 3 * gi
        R[rr, base] = F.neg[1]
        R[rr, base + 1] = F.neg[a.ravel()]
        R[rr, base + 2] = F.neg[b.ravel()]
        rows.append(R)
    return nc - rank_gf(F, np.concatenate(rows))


def A1():
    for q in [5, 7]:
        F = GF(q)
        rng = np.random.default_rng(q)
        T0 = alpha_table(F, f=rng.integers(0, q, q), kQ=1)
        for name, T in [("random", rng.integers(0, q, (q, q, q))),
                        ("hom + one changed line", None), ("hom + change on plane a=0", None)]:
            if name == "hom + one changed line":
                T = T0.copy()
                T[1, 2, 3] = F.A[T[1, 2, 3], 1]
            elif name == "hom + change on plane a=0":
                T = T0.copy()
                T[0] = F.A[T[0], rng.integers(0, q, (q, q))]
            S = S_of(F, T)
            print(f"q={q} {name}: |S(alpha)| = {len(S)} of {q ** 3}; closed under composition: {closure_ok(F, S)}",
                  flush=True)
    # index-p subgroups at q = 9: S_x = {x0 in F_3}, S_y = {y0 in F_3}
    q = 9
    F = GF(q)
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    e = np.arange(q)[None, None, :] * np.ones((q, q, 1), dtype=np.int64)
    A, M = F.A, F.M

    def gmap(x0, y0, w0):
        return tau_params(F, x0, y0, w0)
    full = [gmap(0, 1, 0), gmap(0, 3, 0), gmap(0, 0, 1), gmap(0, 0, 3), gmap(1, 0, 0), gmap(3, 0, 0)]
    Sx = [gmap(0, 1, 0), gmap(0, 3, 0), gmap(0, 0, 1), gmap(0, 0, 3), gmap(1, 0, 0)]  # x0 in F_3
    Sy = [gmap(0, 1, 0), gmap(0, 0, 1), gmap(0, 0, 3), gmap(1, 0, 0), gmap(3, 0, 0)]  # y0 in F_3 (w0 free)
    Sw = [gmap(0, 1, 0), gmap(0, 3, 0), gmap(0, 0, 1), gmap(1, 0, 0), gmap(3, 0, 0)]  # generated subgroup
    for name, g in [("Heis (all)", full), ("S_x = {x0 in F_3}", Sx), ("S_y = {y0 in F_3}", Sy),
                    ("<b+1,b+w,e+1,g_1,g_w>", Sw)]:
        print(f"q=9: dim of alpha homogeneous w.r.t. {name}: {dim_S_homogeneous(F, g)}", flush=True)


def _a2job(args):
    q, rho, seed, npts = args
    F = GF(q)
    rng = np.random.default_rng(seed)
    T = alpha_table(F, f=rng.integers(0, q, q), kQ=1)
    mask = rng.random((q, q, q)) < rho
    T = np.where(mask, rng.integers(0, q, (q, q, q)), T)
    vals = []
    for _ in range(npts):
        X0 = tuple(int(t) for t in rng.integers(0, q, 4))
        k, E = local_graph_fast(F, T, X0)
        vals.append(mis(len(k), E, tl=60)[0])
    good, d = homogeneity_profile(F, T)
    return rho, seed, good, d.mean(), np.mean(vals), np.min(vals), np.max(vals)


def A2():
    q = 7
    jobs = [(q, rho, s, 12) for rho in [0.0, 0.002, 0.01, 0.03, 0.1, 0.3, 1.0] for s in range(4)]
    with Pool(len(jobs)) as P:
        res = P.map(_a2job, jobs)
    n2 = (q - 1) ** 2
    for rho in sorted(set(r[0] for r in res)):
        rr = [r for r in res if r[0] == rho]
        print(f"q=7 rho={rho:5.3f}: good tau {np.mean([r[2] for r in rr]):6.1f}/343, mean defect "
              f"{np.mean([r[3] for r in rr]):.3f}; alpha(G_X0)/(q-1)^2 over 4x12 base points: mean "
              f"{np.mean([r[4] for r in rr]) / n2:.3f}, min {min(r[5] for r in rr) / n2:.3f}, max {max(r[6] for r in rr) / n2:.3f}",
              flush=True)





def kernel_gf(F, R):
    """basis of the right kernel of R over GF(q) (RREF)."""
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    R = R.copy()
    nr, nc = R.shape
    piv_cols = []
    row = 0
    for col in range(nc):
        if row >= nr:
            break
        nz = np.flatnonzero(R[row:, col])
        if len(nz) == 0:
            continue
        p = row + nz[0]
        if p != row:
            R[[row, p]] = R[[p, row]]
        R[row] = M[inv[R[row, col]], R[row]]
        others = np.flatnonzero(R[:, col])
        others = others[others != row]
        if len(others):
            fac = R[others, col]
            R[others] = A[R[others], neg[M[fac[:, None], R[row][None, :]]]]
        piv_cols.append(col)
        row += 1
    free = [c for c in range(nc) if c not in set(piv_cols)]
    basis = []
    for fcol in free:
        v = np.zeros(nc, dtype=np.int64)
        v[fcol] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = neg[R[i, fcol]]
        basis.append(v)
    return basis


def A3():
    """q = 9: an alpha homogeneous only w.r.t. S_y = {y0 in F_3} (index 3); its local graphs on the
    three cosets of S_y."""
    q = 9
    F = GF(q)
    gens = [tau_params(F, 0, 1, 0), tau_params(F, 0, 0, 1), tau_params(F, 0, 0, 3), tau_params(F, 1, 0, 0),
            tau_params(F, 3, 0, 0)]
    ng = len(gens)
    nc = q ** 3 + 3 * ng
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    idx = (np.arange(q)[:, None, None] * q * q + np.arange(q)[None, :, None] * q + np.arange(q)[None, None, :])
    rows = []
    for gi, (ga, gb, ge) in enumerate(gens):
        img = (ga * q * q + gb * q + ge).ravel()
        R = np.zeros((q ** 3, nc), dtype=np.int64)
        rr = np.arange(q ** 3)
        R[rr, img] = F.A[R[rr, img], 1]
        R[rr, idx.ravel()] = F.A[R[rr, idx.ravel()], F.neg[1]]
        base = q ** 3 + 3 * gi
        R[rr, base] = F.neg[1]
        R[rr, base + 1] = F.neg[a.ravel()]
        R[rr, base + 2] = F.neg[b.ravel()]
        rows.append(R)
    K = kernel_gf(F, np.concatenate(rows))
    print(f"q=9, S_y-homogeneous kernel dimension {len(K)}", flush=True)
    found = 0
    for v in K:
        T = v[:q ** 3].reshape(q, q, q)
        S = S_of(F, T)
        if len(S) < q ** 3:
            found += 1
            # describe T: which variables it depends on
            dep = [name for name, ax in (("a", 0), ("b", 1), ("e", 2)) if not (np.diff(T, axis=ax) == 0).all()]
            vals = []
            for y0 in [0, 3, 6]:  # coset reps of S_y (y0 mod F_3; 3 = the element w)
                k, E = local_graph_fast(F, T, (0, y0, 0, 0))
                vals.append((y0, len(E), mis(len(k), E, tl=120)[0]))
            print(f"   non-homogeneous S_y-homogeneous alpha #{found}: |S(alpha)| = {len(S)} = q^3/3; depends on {dep}; "
                  f"(y0, e(G_X0), alpha(G_X0)) on the 3 cosets: {vals}", flush=True)
            if found >= 2:
                break


if __name__ == "__main__":
    t0 = time.time()
    print(f"=== round11b_almost.py {sys.argv[1]} ===", flush=True)
    {"A1": A1, "A2": A2, "A3": A3}[sys.argv[1]]()
    print(f"[{time.time() - t0:.0f}s]")
