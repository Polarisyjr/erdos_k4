"""Checks of direction normalization, frequency overlaps and line projection variance."""
from collections import Counter
from itertools import product
from random import Random


def check(q):
    K = range(q)
    Q = q*q
    E = range(Q)
    m,n = next((m,n) for m,n in product(K,repeat=2)
               if all((x*x-n*x-m)%q for x in K))

    def sub(x,y):
        return (x%q-y%q)%q + q*((x//q-y//q)%q)

    def add(x,y):
        return sub(x, sub(0,y))

    def mul(x,y):
        a,b,c,d = x%q,x//q,y%q,y//q
        return (a*c+m*b*d)%q + q*((a*d+b*c+n*b*d)%q)

    bar = [(x%q+n*(x//q))%q + q*((-(x//q))%q) for x in E]
    inv = [0] + [next(y for y in E if mul(y,x)==1) for x in range(1,Q)]
    phases = {}
    for lam in range(q,Q):
        vs = [inv[add(s,lam)] for s in K]+[1]
        zs = [mul(add(s,bar[lam]),vs[s]) for s in K]+[1]
        assert len(set(zs))==q+1 and all(mul(z,bar[z])==1 for z in zs)
        assert max(Counter(sub(x,y) for x,y in product(zs,repeat=2) if x!=y).values())<=2
        for u,v in product(vs,repeat=2):
            if u!=v:
                assert (u%q*(v//q)-v%q*(u//q))%q
        phases[lam] = [[(a*(u%q)+b*(u//q))%q for u in vs]
                       for a,b in product(K,repeat=2) if a or b]
    peak = 0
    # One nonzero scalar component suffices to bound a vector coincidence.
    for lam in phases:
        for gam in phases:
            if gam<=lam or gam==bar[lam]:
                continue
            for f,g in product(phases[lam],phases[gam]):
                peak=max(peak,sum(a==b for a,b in zip(f,g)))
    assert peak<=4
    lines = [(1,x,y) for x,y in product(E,repeat=2)]+[(0,1,x) for x in E]+[(0,0,1)]
    rng = Random(341+q)
    # Fourier coefficients can be arbitrary complex numbers. Use integers here.
    coeff = [[rng.randrange(-5,6) for _ in range(Q-1)] for _ in lines]
    totals = list(map(sum,coeff))
    def orth(u,v):
        return add(add(mul(u[0],v[0]),mul(u[1],v[1])),mul(u[2],v[2]))==0
    lhs = 0
    for w in lines:
        indices = [i for i,u in enumerate(lines) if orth(u,w)]
        assert len(indices)==Q+1
        lhs += sum(totals[i] for i in indices)**2
    rhs = sum(totals)**2 + Q*sum(t*t for t in totals)
    assert lhs==rhs
    print(f'q={q} parameter choices={len(phases)} max coincidences={peak} '
          f'projection kernels={len(lines)} variance numerator={lhs}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for prime in (2,3,5,7):
        check(prime)
