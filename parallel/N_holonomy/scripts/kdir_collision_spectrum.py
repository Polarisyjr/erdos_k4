"""Crossing-collision graph of the direction-surface host inside the contact hyperplane K_q.

Host F_alpha with alpha = alpha(a,b):  L(a,b,d,e) = {(x, a x + b, alpha(a,b) x + d, b x + e)}.
Class v=(a,b), slice position zeta=(d,e) in K^2, beta(v) = (alpha(v), b).
Lines (v,zeta), (v',zeta') with a != a' meet iff zeta' = zeta + x(v,v') (beta(v) - beta(v')),
x(v,v') = (b'-b)/(a-a').  All matchings are translations of K^2, so the collision graph on
crossings (type e={v1,v2}, position Z in K^2) is translation invariant in Z and splits into
Fourier blocks M_xi (xi in K^2), each a Hermitian matrix indexed by crossing types.

A true quadrilateral with cyclic classes (v1,v2,v3,v4) exists (then q^2 of them) iff
  sum_i (x_{i,i+1} - x_{i-1,i}) beta(v_i) = 0   and consecutive times are distinct.
It joins crossing (e12, Z) to (e34, Z + tau), tau = (x23-x12) beta2 + (x34-x23) beta3.

S quadrilateral-free  =>  crossings of S form an independent set of this graph.
Hoffman: density <= -lam_min / (lam_max - lam_min).  We print lam_min / lam_max per block.
"""
import sys, time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


def build(q, alpha, verbose=True):
    n = q * q
    A = np.repeat(np.arange(q), q)
    B = np.tile(np.arange(q), q)
    AL = np.asarray(alpha, dtype=np.int64).reshape(n)
    inv = np.zeros(q, dtype=np.int64)
    for t in range(1, q):
        inv[t] = pow(t, q - 2, q)
    dA = (A[:, None] - A[None, :]) % q
    ok = dA != 0
    X = ((B[None, :] - B[:, None]) * inv[dA]) % q          # X[i,j] = x(v_i,v_j), valid where ok
    # crossing types: unordered pairs with a different
    pid = -np.ones((n, n), dtype=np.int64)
    iu, ju = np.nonzero(np.triu(ok, 1))
    pid[iu, ju] = np.arange(len(iu))
    pid[ju, iu] = np.arange(len(iu))
    T = len(iu)
    rows, cols, t1s, t2s = [], [], [], []
    for i1 in range(n):
        for i2 in range(n):
            if not ok[i1, i2]:
                continue
            x12 = X[i1, i2]
            x23 = X[i2, :][:, None]            # over v3 (rows)
            x41 = X[:, i1][None, :]            # over v4 (cols)
            x34 = X                            # [v3, v4]
            valid = ok[i2, :][:, None] & ok & ok[:, i1][None, :]
            valid &= (x23 != x12) & (x34 != x23) & (x41 != x34) & (x41 != x12)
            # flatness, two components (alpha, b)
            c1 = (x12 - x41) % q
            c2 = (x23 - x12) % q
            c3 = (x34 - x23) % q
            c4 = (x41 - x34) % q
            f_al = (c1 * AL[i1] + c2 * AL[i2] + c3 * AL[:, None] + c4 * AL[None, :]) % q
            f_b = (c1 * B[i1] + c2 * B[i2] + c3 * B[:, None] + c4 * B[None, :]) % q
            hit = valid & (f_al == 0) & (f_b == 0)
            r3, r4 = np.nonzero(hit)
            if len(r3) == 0:
                continue
            tau1 = (c2[r3, 0] * AL[i2] + c3[r3, r4] * AL[r3]) % q
            tau2 = (c2[r3, 0] * B[i2] + c3[r3, r4] * B[r3]) % q
            rows.append(np.full(len(r3), pid[i1, i2]))
            cols.append(pid[r3, r4])
            t1s.append(tau1)
            t2s.append(tau2)
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    t1s = np.concatenate(t1s); t2s = np.concatenate(t2s)
    return T, rows, cols, t1s, t2s


def block(q, T, rows, cols, t1, t2, xi):
    ph = np.exp(2j * np.pi * ((xi[0] * t1 + xi[1] * t2) % q) / q) * 0.5   # each directed edge seen twice
    M = sp.coo_matrix((ph, (rows, cols)), shape=(T, T)).tocsr()
    return M


def extremes(M):
    T = M.shape[0]
    herm = abs(M - M.getH()).max()
    if T <= 2500:
        w = np.linalg.eigvalsh(M.toarray())
        return w[0], w[-1], herm
    lo = eigsh(M, k=1, which='SA', return_eigenvectors=False, tol=1e-4)[0]
    hi = eigsh(M, k=1, which='LA', return_eigenvectors=False, tol=1e-4)[0]
    return lo, hi, herm


def alphas(q, rng):
    a = np.repeat(np.arange(q), q); b = np.tile(np.arange(q), q)
    return {
        'random': rng.integers(0, q, q * q),
        'a^2': (a * a) % q,
        'a*b': (a * b) % q,
        'a^3+b^2': (a ** 3 + b * b) % q,
        'zero': np.zeros(q * q, dtype=np.int64),
    }


if __name__ == '__main__':
    qs = [int(s) for s in sys.argv[1].split(',')]
    names = sys.argv[2].split(',') if len(sys.argv) > 2 else None
    rng = np.random.default_rng(2026)
    for q in qs:
        for name, al in alphas(q, rng).items():
            if names and name not in names:
                continue
            t0 = time.time()
            T, rows, cols, t1, t2 = build(q, al)
            deg = len(rows) / 2 / T
            print(f'q={q} alpha={name}: types={T} directed edges/2={len(rows)//2} mean type-degree={deg:.1f} (q^2={q*q}) build {time.time()-t0:.0f}s', flush=True)
            for xi in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 3)]:
                lo, hi, herm = extremes(block(q, T, rows, cols, t1, t2, xi))
                print(f'   xi={xi}: lam_min={lo:9.2f} lam_max={hi:9.2f}  lam_min/q^2={lo/q/q:7.3f}  lam_min/q={lo/q:7.2f}  hoffman={-lo/(q*q-lo):.3f}  herm_err={herm:.1e}', flush=True)
