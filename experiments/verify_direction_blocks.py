"""Direct projective counts and Fourier checks for conlon_direction_blocks."""
from collections import Counter
from itertools import product, permutations
import numpy as np
from verify_rank_one_closing import check


def test(q,lines,D,F,pts,lab,V,add,mul,sub,scale,direction):
    K = range(q)
    def dot(x,y):
        z = 0
        for a,b in zip(x,y):
            z = add(z,mul(a,b))
        return z
    def cross(x,y):
        return direction(tuple(sub(mul(x[i-2],y[i-1]),mul(x[i-1],y[i-2])) for i in range(3)))
    def proj(n):
        return [x for x in product(K,repeat=n) if any(x) and x==direction(x)]
    pg = proj(4)
    M = len(lines)
    m = Counter((1,)+L[:3] for L in lines)
    S = sum(v*v for v in m.values())
    p = Counter()
    for L,R in permutations(lines,2):
        if L[:3]==R[:3]:
            a = (1,)+L[:3]
            b = (0,)+tuple(map(sub,L[3:],R[3:]))
            p[a] += 1
            for t in K:
                p[direction(tuple(map(add,b,scale(t,a))))] += 1
    centered = {w:p[w]-m[w]**2 for w in pg}
    variance = dual = 0
    mapped = []
    for h in pg:
        ws = [w for w in pg if dot(w,h)==0]
        slices = Counter(((1,)+L[:3],dot(h[1:],L[3:])) for L in lines if not dot((1,)+L[:3],h))
        pairs = sum(t*(t-1) for t in slices.values())
        dual += pairs**2
        cnt = sum(m[w] for w in ws)
        vq = q*(pairs+cnt)-sum(m[w]**2 for w in ws)
        variance += vq
        assert sum(centered[w] for w in ws)==vq-q*cnt+S-M
        mapped.append(vq-q*cnt)
    assert dual==sum(t*t for t in p.values())
    assert variance==q**3*M-S
    def var(a):
        return len(a)*sum(i*i for i in a)-sum(a)**2
    assert var(mapped)==q**2*var(centered.values())
    dirs = proj(3)
    E = Counter()
    Eq = Counter()
    for P,Q in product(V,repeat=2):
        w = cross(P,Q)
        if any(w):
            E[w] += abs(F[P+Q])**2
            Eq[w,direction(Q)] += abs(F[P+Q])**2
    for w in dirs:
        j = next(i for i,x in enumerate(w) if x)
        def reduce(x):
            return tuple(map(sub,x,scale(x[j],w)))
        count = Counter((reduce(L[:3]),reduce(L[3:])) for L in lines)
        ann = [x for x in V if not dot(w,x)]
        assert abs(sum(abs(F[P+Q])**2 for P,Q in product(ann,repeat=2))-
                   q**-4*sum(v*v for v in count.values()))<1e-10
    err = 0
    for i,j in permutations(dirs,2):
        w = cross(i,j)
        block = D[np.ix_(lab==V.index(i),lab==V.index(j))]
        err = max(err,abs(np.linalg.norm(block)**2-(E[w]-Eq[w,i]-Eq[w,j])/q**2))
    assert err<1e-10
    print(f'q={q} lines={M} parallel={S-M} dual_squares={dual} q_sum_variance={variance} '
          f'blocks={len(dirs)*(len(dirs)-1)} max_error={err:.3g}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5):
        check(q,test)
