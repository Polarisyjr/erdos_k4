"""Finite checks for the all-characteristic tangent proof. No asymptotic test."""
from itertools import combinations, product
from collections import Counter
from random import Random
from verify_b3_local import field


def run(q):
    K = range(q)
    add, mul = field(q)
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    inv = [None]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    sub = lambda x,y: add(x,neg[y])
    div = lambda x,y: mul(x,inv[y])
    sq = lambda x: mul(x,x)
    poly = lambda f,t: add(f[0],mul(t,add(f[1],mul(t,f[2]))))
    rng = Random(q*812)
    for _ in range(5):
        k = [rng.randrange(q) for _ in K]
        u = (rng.randrange(q),rng.randrange(1,q),rng.randrange(q))
        def line(t,j,w,x):
            d = add(j,mul(w,mul(u[2],t)))
            y = add(mul(x,t),d)
            z = add(add(mul(x,sq(t)),mul(add(t,t),d)),sub(k[t],mul(w,poly(u,t))))
            return y,z
        phi = lambda t,r: div(sub(k[r],k[t]),sub(t,r))
        for _ in range(120):
            t,r = rng.sample(K,2)
            j,w = rng.choice(K),rng.choice(K)
            jp = sub(add(mul(u[1],w),phi(t,r)),j)
            x = div(sub(line(r,jp,w,0)[0],line(t,j,w,0)[0]),sub(t,r))
            assert line(r,jp,w,x)==line(t,j,w,x)
            assert all(line(r,add(jp,1),w,y)!=line(t,j,w,y) for y in K)
        for _ in range(25):
            t,r,b,c = rng.sample(K,4)
            closed = add(phi(t,r),phi(b,c))==add(phi(r,b),phi(c,t))
            def interpolant(x):
                ans = 0
                for i,j,h in ((t,r,b),(r,b,t),(b,t,r)):
                    ans=add(ans,mul(k[i],mul(div(sub(x,j),sub(i,j)),div(sub(x,h),sub(i,h)))))
                return ans
            assert closed == (interpolant(c)==k[c])
    print(f'q={q}: slice coordinates and divided differences OK')
    if q not in (4,9,16):
        return
    s = int(q**0.5)
    def bar(x):
        if x==q:
            return q
        v=1
        for _ in range(s):
            v=mul(v,x)
        return v
    F = [x for x in K if bar(x)==x]
    assert len(F)==s
    P=range(q+1)
    def mob(m,x):
        a,b,c,d=m
        t,v=(a,c) if x==q else (add(mul(a,x),b),add(mul(c,x),d))
        return q if v==0 else div(t,v)
    matrices=[m for m in product(K,repeat=4) if mul(m[0],m[3])!=mul(m[1],m[2])
              and next(i for i in m if i)==1]
    assert len(matrices)==q*(q*q-1)
    sublines={frozenset(mob(m,t) for t in F+[q]) for m in matrices}
    cnt=Counter(tr for l in sublines for tr in combinations(sorted(l),3))
    assert set(cnt.values())=={1} and len(cnt)==(q+1)*q*(q-1)//6
    graphs=[frozenset((t,mob(m,bar(t))) for t in P) for m in matrices]
    assert len(set(graphs))==len(graphs)
    grids=[frozenset(product(a,b)) for a,b in product(sublines, repeat=2)]
    models=graphs+grids
    for _ in range(2000):
        A,B=rng.sample(models,2)
        assert len(A&B)<=2*(s+1)
    def lift(pt):
        x,y=pt
        u,v=(1,x) if x!=q else (0,1)
        r,t=(1,y) if y!=q else (0,1)
        return mul(u,r),mul(u,t),mul(v,r),mul(v,t)
    norm=lambda a: sub(mul(a[0],a[3]),mul(a[1],a[2]))
    plus=lambda a,b: tuple(map(add,a,b))
    scale=lambda t,x: tuple(mul(t,z) for z in x)
    def normalized(x):
        return scale(inv[next(t for t in x if t)],x)
    def polar(x,y):
        return sub(sub(norm(plus(x,y)),norm(x)),norm(y))
    def secant(x,y):
        return {normalized(plus(x,scale(t,y))) for t in range(1,q)}
    checked=0
    for _ in range(300):
        x,y,z=rng.sample(P,3)
        a,b,c=rng.sample(P,3)
        triple={(x,a),(y,b),(z,c)}
        assert sum(triple<=g for g in graphs)==1
        assert sum(triple<=g for g in grids)==1
        # Four points on a regular conic and in both models, via a subline.
        if s<3:
            continue
        l=rng.choice(tuple(sublines))
        m=rng.choice(matrices)
        pts=[(t,mob(m,t)) for t in rng.sample(sorted(l),4)]
        i,j,k,h=map(lift,pts)
        centers=[secant(i,j)&secant(k,h),secant(i,k)&secant(j,h),secant(i,h)&secant(j,k)]
        assert all(len(r)==1 for r in centers)
        centers=[next(iter(r)) for r in centers]
        assert len(set(centers))==3
        assert all(polar(u,v)==0 for u,v in combinations(centers,2))
        assert sum(set(pts)<=g for g in models)==2
        checked+=1
    print(f'q={q}: sublines={len(sublines)}, grids={len(grids)}, graphs={len(graphs)}, '
          f'triples and intersections OK, three pairings checked on {checked} quadruples')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for size in (4,5,7,8,9,11,13,16):
        run(size)
