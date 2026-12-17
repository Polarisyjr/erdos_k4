"""Referee A: test geometric irreducibility of the generic 3-walk fibre W_ij and the
non-constancy of Phi on it, over prime fields p, by sampling endpoint pairs (i,j).
Edge rule: F(i,j)=0 with (u-v)(r-t)(ru-tv)!=0 -- this rule was checked against the
direct K^4 construction for q<=13 in local_graph.py.
If W_ij is geometrically irreducible: N(i,j)=q+O(sqrt q), E[N^2]/q^2 -> 1.
If it splits into 2 Galois-conjugate components: N in {~0, ~2q}, E[N^2]/q^2 -> 2.
Collisions C(i,j)=sum_phi c_phi^2: ~ N + N^2/q if Phi non-constant on the fibre, ~N^2 if constant.
Usage: python fibre_sample.py p npairs"""
import sys
import numpy as np
from collections import Counter

def neighbours(p, u, r, sqrt_tab, inv):
    v = np.arange(1, p, dtype=np.int64); v = v[v != u]
    B = (-r * (u + v) + u * v * v % p * ((u - v) % p)) % p
    C = (v * r % p * r - u * u % p * v % p * r % p * ((u - v) % p)) % p
    disc = (B * B - 4 * u * C) % p
    s = sqrt_tab[disc]
    ok = s >= 0
    v, B, s = v[ok], B[ok], s[ok]
    i2u = inv[(2 * u) % p]
    res = []
    for sign in (1, -1):
        t = ((-B + sign * s) % p) * i2u % p
        res.append((v, t))
    vv = np.concatenate([res[0][0], res[1][0]]); tt = np.concatenate([res[0][1], res[1][1]])
    # dedupe double roots
    keys = np.unique(vv * p + tt)
    vv, tt = keys // p, keys % p
    good = (tt != 0) & (tt != r) & ((r * u - tt * vv) % p != 0)
    vv, tt = vv[good], tt[good]
    # verify F=0
    F = ((r - tt) * ((r * vv - tt * u) % p) - (u - vv) * ((r * u - tt * vv) % p) % p * u % p * vv) % p
    assert np.all(F == 0)
    return vv, tt

def delta(p, inv, u, r, v, t):
    D = (r * u - t * v) % p
    return (t * inv[v] - r * inv[u] + (r - t) * (r - t) % p * inv[D]) % p

def main(p, npairs, seed=1):
    sqrt_tab = -np.ones(p, dtype=np.int64)
    for x in range(p): sqrt_tab[x * x % p] = x
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p): inv[x] = pow(x, p - 2, p)
    rng = np.random.default_rng(seed)
    cache = {}
    def nb(u, r):
        if (u, r) not in cache:
            if len(cache) > 20000: cache.clear()
            cache[(u, r)] = neighbours(p, u, r, sqrt_tab, inv)
        return cache[(u, r)]
    Ns, Cs = [], []
    for _ in range(npairs):
        u, r, v, t = (int(x) for x in rng.integers(1, p, 4))
        jv, jt = nb(v, t)
        jset = {(int(a), int(b)): delta(p, inv, int(a), int(b), v, t) for a, b in zip(jv, jt)}
        phis = Counter(); N = 0
        av, at = nb(u, r)
        for a1, a2 in zip(av.tolist(), at.tolist()):
            d1 = delta(p, inv, u, r, a1, a2)
            bv, bt = nb(a1, a2)
            for b1, b2 in zip(bv.tolist(), bt.tolist()):
                d3 = jset.get((b1, b2))
                if d3 is None: continue
                d2 = delta(p, inv, a1, a2, b1, b2)
                phis[(d1 + d2 + d3) % p] += 1; N += 1
        Ns.append(N); Cs.append(sum(c * c for c in phis.values()))
    Ns = np.array(Ns, float); Cs = np.array(Cs, float)
    print(f"p={p} pairs={npairs}: N/p mean={Ns.mean()/p:.4f} std={Ns.std()/p:.4f} min={Ns.min()/p:.3f} "
          f"max={Ns.max()/p:.3f}  E[N^2]/p^2={np.mean(Ns**2)/p**2:.4f}  "
          f"(N-p)/sqrt p: mean={np.mean((Ns-p)/np.sqrt(p)):.3f} maxabs={np.max(np.abs(Ns-p))/np.sqrt(p):.3f}  "
          f"collisions C/(N+N^2/p) mean={np.mean(Cs/(Ns+Ns**2/p+1e-9)):.3f}  C/N^2 mean={np.mean(Cs/np.maximum(Ns,1)**2):.4f}",
          flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
