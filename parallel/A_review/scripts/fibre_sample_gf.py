"""Referee A: same as fibre_sample.py but over GF(3^k) (characteristic 3), via table arithmetic.
Usage: python fibre_sample_gf.py k npairs"""
import sys, itertools
import numpy as np
from collections import Counter
import gf

def find_irred(p, k):
    for coeffs in itertools.product(range(p), repeat=k):
        if coeffs[0] == 0: continue
        gf.IRRED[(p, k)] = list(coeffs)
        try:
            gf.GF(p ** k); return coeffs
        except (AssertionError, IndexError):
            continue

def main(k, npairs, seed=3):
    p = 3; q = p ** k
    print("irreducible:", find_irred(p, k), flush=True)
    K = gf.GF(q); A, M, inv, neg = K.add, K.mul, K.inv, K.neg
    sub = lambda x, y: A[x, neg[y]]
    sqrt_tab = -np.ones(q, dtype=np.int64)
    for x in range(q): sqrt_tab[M[x, x]] = x
    two = A[1, 1]; four = A[two, two]
    def F(u, r, v, t):
        return sub(M[sub(r, t), sub(M[r, v], M[t, u])], M[M[M[sub(u, v), sub(M[r, u], M[t, v])], u], v])
    def nbrs(u, r):
        out = []
        for v in range(1, q):
            if v == u: continue
            B = A[neg[M[r, A[u, v]]], M[M[M[u, v], v], sub(u, v)]]
            C = sub(M[M[v, r], r], M[M[M[M[u, u], v], r], sub(u, v)])
            disc = sub(M[B, B], M[M[four, u], C])
            s = sqrt_tab[disc]
            if s < 0: continue
            for sg in {s, neg[s]}:
                t = M[sub(sg, B), inv[M[two, u]]]
                if t == 0 or t == r or M[r, u] == M[t, v]: continue
                assert F(u, r, v, t) == 0
                out.append((v, int(t)))
        return out
    def delta(u, r, v, t):
        D = sub(M[r, u], M[t, v])
        return A[sub(M[t, inv[v]], M[r, inv[u]]), M[M[sub(r, t), sub(r, t)], inv[D]]]
    rng = np.random.default_rng(seed); cache = {}
    def nb(u, r):
        if (u, r) not in cache: cache[(u, r)] = nbrs(u, r)
        return cache[(u, r)]
    Ns, Cs = [], []
    for _ in range(npairs):
        u, r, v, t = (int(x) for x in rng.integers(1, q, 4))
        jd = {b: delta(b[0], b[1], v, t) for b in nb(v, t)}
        phis = Counter(); N = 0
        for a in nb(u, r):
            d1 = delta(u, r, *a)
            for b in nb(*a):
                if b in jd:
                    phis[A[A[d1, delta(*a, *b)], jd[b]]] += 1; N += 1
        Ns.append(N); Cs.append(sum(c * c for c in phis.values()))
    Ns = np.array(Ns, float); Cs = np.array(Cs, float)
    print(f"q=3^{k}={q} pairs={npairs}: N/q mean={Ns.mean()/q:.4f} std={Ns.std()/q:.4f} min={Ns.min()/q:.3f} "
          f"max={Ns.max()/q:.3f} E[N^2]/q^2={np.mean(Ns**2)/q**2:.4f} maxabs (N-q)/sqrt q={np.max(np.abs(Ns-q))/np.sqrt(q):.3f} "
          f"collisions C/(N+N^2/q) mean={np.mean(Cs/(Ns+Ns**2/q+1e-9)):.3f}", flush=True)

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
