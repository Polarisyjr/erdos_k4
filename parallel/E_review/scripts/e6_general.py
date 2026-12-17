"""Referee E: walk-count sampling for the local graph at the origin of an arbitrary polynomial
local field F(a,b,e) (any degree), using the general 10a retention rule
   lambda(u,r,s) = (b0(s) - F(m,r,-ru))/r,  m = s - r/u,  b0(s)=F(s,0,0),
   four-time edge iff s'=s+delta and lambda(x)-lambda(y) = (1/u-1/v)(b0(s')-b0(s))/delta,
(equivalent to the K^4 meeting condition; checked symbolically in e1 for random degree-4 F).
usage: python e6_general.py q j npairs 'c:i:j:k,...'   (integer coefficients)"""
import sys, random, time
from collections import Counter
import numpy as np
from gf import GF

q, j, npairs = map(int, sys.argv[1:4])
K = GF(q)
mons = []
for tok in sys.argv[4].split(','):
    c, i, jj, k = map(int, tok.split(':'))
    mons.append(((c % K.p) if K.k == 1 else c, i, jj, k))
add, mul, inv, neg = K.add, K.mul, K.inv, K.neg
def powv(x, n):
    out = np.ones_like(x)
    for _ in range(n): out = mul[out, x]
    return out
def Fv(a, b, e):
    a, b, e = np.broadcast_arrays(np.asarray(a), np.asarray(b), np.asarray(e))
    out = np.zeros(a.shape, dtype=np.int64)
    for c, i, jj, k in mons:
        out = add[out, mul[mul[mul[c, powv(a, i)], powv(b, jj)], powv(e, k)]]
    return out
ar = np.arange(q)
b0 = Fv(ar, 0, 0)
vv, tt = np.meshgrid(ar, ar, indexing='ij'); vv = vv.ravel(); tt = tt.ravel()
ok0 = (vv != 0) & (tt != 0); vv, tt = vv[ok0], tt[ok0]
def lam(u, r, s):
    m = add[s, neg[mul[r, inv[u]]]]
    return mul[add[b0[s], neg[Fv(m, r, neg[mul[r, u]])]], inv[r]]
cache = {}
def nbrs(x):
    if x in cache: return cache[x]
    u, r, s = x
    den = add[mul[r, u], neg[mul[tt, vv]]]
    sel = (vv != u) & (tt != r) & (den != 0)
    V, T, Dn = vv[sel], tt[sel], den[sel]
    umv = add[u, neg[V]]
    delta = mul[mul[r, T], mul[mul[umv, umv], inv[mul[mul[u, V], Dn]]]]
    s2 = add[s, delta]
    lhs = add[int(lam(np.array(u), np.array(r), np.array(s))), neg[lam(V, T, s2)]]
    rhs = mul[mul[add[inv[u], neg[inv[V]]], add[b0[s2], neg[b0[s]]]], inv[delta]]
    hit = lhs == rhs
    out = list(zip(V[hit].tolist(), T[hit].tolist(), s2[hit].tolist()))
    cache[x] = out
    return out
def ball(x, k):
    cnt = Counter({x: 1})
    for _ in range(k):
        new = Counter()
        for y, c in cnt.items():
            for z in nbrs(y): new[z] += c
        cnt = new
    return cnt
rng = random.Random(q + 17 * j)
rv = lambda: (rng.randrange(1, q), rng.randrange(1, q), rng.randrange(q))
Ns, degs = [], []
t0 = time.time()
for it in range(npairs):
    x, y = rv(), rv()
    degs += [len(nbrs(x)), len(nbrs(y))]
    bx, by = ball(x, j // 2), ball(y, j - j // 2)
    Ns.append(sum(c * by.get(z, 0) for z, c in bx.items()))
    if len(cache) > 300000: cache.clear()
Ns = np.array(Ns, float)
print(f'q={q} j={j} F={sys.argv[4]} pairs={npairs}: deg mean={np.mean(degs):.2f} range=[{min(degs)},{max(degs)}]; '
      f'N/q^(j-3) mean={Ns.mean()/q**(j-3):.3f} min={Ns.min()/q**(j-3):.3f} max={Ns.max()/q**(j-3):.3f}; '
      f'E[N^2]/E[N]^2={np.mean(Ns**2)/np.mean(Ns)**2:.3f}; frac N=0: {np.mean(Ns==0):.3f} [{time.time()-t0:.0f}s]', flush=True)
