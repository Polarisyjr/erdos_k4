"""Referee E: sample random endpoint pairs (x,y) of the lemma graph (four-time edges, vertices
u r Psi(u) != 0) at the origin for a local quadratic (A..H), over GF(q) table arithmetic, and count
walks of length j between them.  Lemma predicts (T^j)_{xy} ~ q^{j-3} for generic pairs, with
E[N^2]/E[N]^2 -> 1 if the generic fibre is geometrically irreducible (-> 2 for two conjugate
components).  The edge rule used here was checked against K^4 geometry in e2_walks (q<=13).
usage: python e3_fibre_sample.py q j npairs A B C D E F H"""
import sys, random, time
from collections import Counter
import numpy as np
from gf import GF

def main():
    q, j, npairs = map(int, sys.argv[1:4])
    A, B, C, D, E, F, H = map(int, sys.argv[4:11])
    K = GF(q)
    fi = K.from_int
    A, B, C, D, E, F, H = [fi(x) if K.k == 1 else x for x in (A, B, C, D, E, F, H)]
    add, mul, inv, neg = K.add, K.mul, K.inv, K.neg
    ar = np.arange(q)
    def psi(x):
        x2 = mul[x, x]; x3 = mul[x2, x]; x4 = mul[x3, x]
        return add[add[add[add[A, neg[mul[B, x]]], mul[add[C, D], x2]], neg[mul[E, x3]]], mul[F, x4]]
    PSI = psi(ar)
    good_u = (ar != 0) & (PSI != 0)
    vv, tt = np.meshgrid(ar, ar, indexing='ij'); vv = vv.ravel(); tt = tt.ravel()
    base_ok = (vv != 0) & (tt != 0) & good_u[vv]
    vv, tt = vv[base_ok], tt[base_ok]
    psiv_over_v2 = mul[PSI[vv], inv[mul[vv, vv]]]
    invv = inv[vv]
    cache = {}
    def nbrs(x):
        if x in cache: return cache[x]
        u, r, s = x
        den = add[mul[r, u], neg[mul[tt, vv]]]
        ok = (vv != u) & (tt != r) & (den != 0)
        V, T, Dn = vv[ok], tt[ok], den[ok]
        umv = add[u, neg[V]]
        delta = mul[mul[mul[mul[r, T], mul[umv, umv]], inv[mul[mul[u, V], Dn]]], 1]
        br = add[add[add[mul[A, inv[u]], mul[A, invv[ok]]], neg[B]], mul[D, V]]
        Rv = add[add[add[mul[add[mul[D, s], H], umv], neg[mul[delta, br]]],
                     neg[mul[r, mul[int(psi(np.array(u))), inv[mul[u, u]]]]]], mul[T, psiv_over_v2[ok]]]
        sel = Rv == 0
        out = list(zip(V[sel].tolist(), T[sel].tolist(), add[s, delta[sel]].tolist()))
        cache[x] = out
        return out
    def ball(x, k):
        cnt = Counter({x: 1})
        for _ in range(k):
            new = Counter()
            for y, c in cnt.items():
                for z in nbrs(y):
                    new[z] += c
            cnt = new
        return cnt
    rng = random.Random(q * 31 + j)
    def rand_vertex():
        while True:
            u = rng.randrange(1, q)
            if good_u[u]: return (u, rng.randrange(1, q), rng.randrange(q))
    Ns, degs = [], []
    t0 = time.time()
    for it in range(npairs):
        x, y = rand_vertex(), rand_vertex()
        degs += [len(nbrs(x)), len(nbrs(y))]
        bx = ball(x, j // 2); by = ball(y, j - j // 2)
        if len(bx) > len(by): bx, by = by, bx
        N = sum(c * by.get(z, 0) for z, c in bx.items())
        Ns.append(N)
        if len(cache) > 200000: cache.clear()
    Ns = np.array(Ns, float)
    print(f'q={q} j={j} coeffs(A..H)={(A,B,C,D,E,F,H)} pairs={npairs}: deg mean={np.mean(degs):.2f} '
          f'(q={q}) deg range=[{min(degs)},{max(degs)}]; N/q^(j-3): mean={Ns.mean()/q**(j-3):.3f} '
          f'min={Ns.min()/q**(j-3):.3f} max={Ns.max()/q**(j-3):.3f}; E[N^2]/E[N]^2={np.mean(Ns**2)/np.mean(Ns)**2:.3f}; '
          f'max|N-q^(j-3)|/q^(j-3.5)={np.max(np.abs(Ns-q**(j-3)))/q**(j-3.5):.2f}; frac N=0: {np.mean(Ns==0):.3f} [{time.time()-t0:.0f}s]', flush=True)

if __name__ == '__main__':
    main()
