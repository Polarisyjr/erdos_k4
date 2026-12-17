"""N3: P1 field alpha = b^2 - a e + c a^2 (2c nonsquare). The local graph (homogeneous, one
base point suffices) is a K^x-voltage lift over the base (u, rho = s/r).  Decompose along
multiplicative characters chi_j and compute the spectrum of every block T_chi.
Also runs for any homogeneous alpha with the (r,s)-scaling symmetry (e.g. b2-ae+(1/2)a2)."""
import sys, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as sla
from lg import inv_table, labels, poly

def prim_root(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in range(2, p) if (p - 1) % f == 0 and all(f % d for d in range(2, f))):
            return g

def rep_edges(alpha, p):
    inv = inv_table(p)
    b0, B = labels(alpha, p, (0, 0, 0))
    us = np.arange(1, p)
    lam = ((b0[None, None, :] - B) * inv[us][None, :, None]) % p     # [u-1, r-1, s]
    V, T = np.meshgrid(np.arange(1, p), np.arange(1, p), indexing='ij')
    V = V.reshape(-1).astype(np.int64); T = T.reshape(-1).astype(np.int64)
    s = np.arange(p, dtype=np.int64)
    X = []; Y = []; Lt = []
    r = 1
    for u in range(1, p):
        D0 = (r * u - T * V) % p
        mask = (V != u) & (T != r) & (D0 != 0)
        v = V[mask]; t = T[mask]; D0m = D0[mask]
        delta = (t * inv[v] - r * inv[u] + (r - t) ** 2 % p * inv[D0m]) % p
        gam = ((u * inv[t] - v * inv[r]) % p * inv[(v - u) % p]) % p
        S2 = (s[None, :] + delta[:, None]) % p
        lhs = (lam[u - 1, r - 1, s][None, :] - lam[v[:, None] - 1, t[:, None] - 1, S2]) % p
        rhs = (gam[:, None] * (b0[S2] - b0[s][None, :])) % p
        kk, ss = np.nonzero(lhs == rhs)
        tt = t[kk]; vv = v[kk]; s2 = S2[kk, ss]
        rho2 = (s2 * inv[tt]) % p
        X.append((u - 1) * p + ss); Y.append((vv - 1) * p + rho2); Lt.append(tt)
    return np.concatenate(X), np.concatenate(Y), np.concatenate(Lt)

def run(p, alpha, name):
    g = prim_root(p)
    dlog = np.zeros(p, dtype=np.int64)
    x = 1
    for k in range(p - 1):
        dlog[x] = k; x = x * g % p
    X, Y, Lt = rep_edges(alpha, p)
    nb = p * (p - 1)
    L = dlog[Lt]
    deg = np.bincount(X, minlength=nb)
    res = []
    t0 = time.time()
    for j in range(0, (p - 1) // 2 + 1):
        T = sps.csr_matrix((np.exp(2j * np.pi * j * L / (p - 1)), (X, Y)), shape=(nb, nb))  # duplicates summed
        herm = abs(T - T.conj().T).max()
        if nb <= 1500:
            w = np.linalg.eigvalsh(T.toarray())
            top2 = (w[-1], w[-2]); bot = w[0]
        else:
            wl = np.sort(sla.eigsh(T, k=2, which='LA', return_eigenvectors=False, tol=1e-8))
            top2 = (wl[-1], wl[-2]); bot = sla.eigsh(T, k=1, which='SA', return_eigenvectors=False, tol=1e-8)[0]
        res.append((j, top2[0], top2[1], bot, herm))
    lmax = res[0][1]
    nontriv = max(max(abs(r[1]), abs(r[3])) for r in res[1:])
    jworst = max(res[1:], key=lambda r: max(abs(r[1]), abs(r[3])))[0]
    lmin = min(r[3] for r in res)
    print(f"q={p} {name}: base deg [{deg.min()},{deg.max()}] avg {deg.mean():.2f} | T_1: lmax={lmax:.2f} l2={res[0][2]:.2f} lmin={res[0][3]:.2f}"
          f" | max_(chi!=1)||T_chi||={nontriv:.2f} (j={jworst}, order {(p-1)//np.gcd(jworst,p-1)}) | global lmin={lmin:.2f}"
          f" | ratios: l2(T1)/sqrt q={res[0][2]/np.sqrt(p):.2f} max||T_chi||/sqrt q={nontriv/np.sqrt(p):.2f} |lmin|/q={-lmin/p:.3f}"
          f" | herm err {max(r[4] for r in res):.1e} ({time.time()-t0:.0f}s)", flush=True)

if __name__ == '__main__':
    for p in [int(x) for x in sys.argv[1].split(',')]:
        n = next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)
        h = pow(2, p - 2, p)
        run(p, poly({(0,2,0):1, (1,0,1):-1, (2,0,0): n * h % p}), 'P1 b2-ae+(n/2)a2')
        if len(sys.argv) > 2:
            run(p, poly({(0,2,0):1, (1,0,1):-1, (2,0,0): h}), 'b2-ae+(1/2)a2 [2c=1 square]')
