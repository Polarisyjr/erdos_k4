# K route, check 3: phi-side. V_phi = {(phi(R')-phi(R))(R'-R) : R != R' in D} = hyperbolic (Q=xy) distance
# set of the graph E={(R,phi(R))}. J0: K(Y) >= |V_phi \ 0|. Anneal non-constant phi on D to MINIMIZE |V_phi\0|.
# Question: does min |V_phi\0| scale like p (linear), or like sqrt(p) (J2 bound) / p^{2/3}?
import numpy as np, sys, math
def run(p, D, steps, rng, init):
    D = np.array(sorted(D), dtype=np.int64); n = len(D)
    if init == 'affine': phi = (3 * D) % p
    elif init == 'outlier': phi = np.zeros(n, np.int64); phi[0] = 1
    elif init == 'inv': phi = np.array([pow(int(r), p - 2, p) for r in D], np.int64)
    else: phi = rng.integers(0, p, n)
    dR = (D[None, :] - D[:, None]) % p
    def vals_row(i, ph):  # values for pairs (i, j), j != i
        v = ((ph - ph[i]) * dR[i]) % p; return np.delete(v, i)
    cnt = np.zeros(p, np.int64)
    for i in range(n): cnt += np.bincount(vals_row(i, phi), minlength=p)
    def score(c): return int((c[1:] > 0).sum())
    cur = score(cnt); best = (cur, phi.copy())
    T0 = 3.0
    for s in range(steps):
        T = T0 * (1 - s / steps) + 0.05
        i = int(rng.integers(n)); old = phi[i]
        r = rng.random(); Vs = np.nonzero(cnt[1:])[0] + 1
        if r < 0.6 and len(Vs):
            j = int(rng.integers(n));
            if j == i: continue
            v = int(rng.choice(Vs)); new = (phi[j] - v * pow(int((D[j] - D[i]) % p), p - 2, p)) % p
        elif r < 0.8: new = phi[int(rng.integers(n))]
        else: new = int(rng.integers(p))
        if new == old: continue
        ph2 = phi.copy(); ph2[i] = new
        if (ph2 == ph2[0]).all(): continue
        rowo = vals_row(i, phi); rown = vals_row(i, ph2)
        c2 = cnt - 2 * np.bincount(rowo, minlength=p) + 2 * np.bincount(rown, minlength=p)
        sc = score(c2)
        if sc <= cur or rng.random() < math.exp((cur - sc) / T):
            phi, cnt, cur = ph2, c2, sc
            if cur < best[0]: best = (cur, phi.copy())
    return best
if __name__ != "__main__": args = []
else: args = [int(a) for a in sys.argv[1:]] or [31, 61, 101, 151, 211]
rng = np.random.default_rng(1)
for p in args:
    for dname in ('full', 'half'):
        D = list(range(1, p)) if dname == 'full' else sorted(rng.choice(np.arange(1, p), (p - 1) // 2, replace=False).tolist())
        res = []
        for init in ('affine', 'outlier', 'inv', 'random'):
            b, ph = run(p, D, 3000 if p > 150 else 5000, rng, init)
            res.append((b, init, len(set(ph.tolist())), max(np.bincount(ph % p))))
        bmin = min(res)
        print(f"p={p} D={dname}(|D|={len(D)}) min|V\\0|={bmin[0]} (/p={bmin[0]/p:.3f}, /sqrt|D|={bmin[0]/len(D)**.5:.2f}) via {bmin[1]}, #phi-values={bmin[2]}, maxfiber={bmin[3]}; all={[(r[0], r[1]) for r in res]}", flush=True)
