"""Exact finite checks for reflection_growth and prime_tangent, not rate tests."""
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    K = range(q)
    add, mul = field(q)
    neg = [next(y for y in K if not add(x, y)) for x in K]
    inv = [None] + [next(y for y in K if mul(x, y) == 1) for x in range(1,q)]
    sub = lambda x, y: add(x, neg[y])
    div = lambda x, y: mul(x, inv[y])
    diff = lambda x,y: tuple(map(sub, x, y))
    plus = lambda x,y: tuple(map(add, x, y))
    times = lambda a,x: tuple(mul(a, v) for v in x)
    sq = lambda x: mul(x,x)
    pts = list(product(K, repeat=2))
    dirs = [(1,i) for i in K]+[(0,1)]
    zero = (0,0)
    d = next(t for t in K if all(add(add(sq(x),x),t) for x in K))
    rng = Random(82+q)
    good = 0
    for split, Q in enumerate((lambda x: add(add(sq(x[0]),mul(*x)),mul(d,sq(x[1]))),
                               lambda x: mul(*x))):
        B = lambda a,b: sub(sub(Q(plus(a,b)), Q(a)), Q(b))
        axes = [(h,r) for h in dirs if Q(h) for r in K]
        R = lambda h,r,x: diff(x,times(div(sub(B(h,x),r),Q(h)),h))
        perms = {(h,r): {x:R(h,r,x) for x in pts} for h,r in axes}
        rotations = set()
        for h,r in axes:
            if r:
                continue
            H = perms[h,r]
            for j,t in axes:
                J = perms[j,t]
                A = {x:H[J[x]] for x in pts}
                fixed = [x for x in pts if A[x]==x]
                assert len(fixed) == (1 if h!=j else q*q if not t else 0)
                if t:
                    continue
                trace = add(A[1,0][0], A[0,1][1])
                assert all(plus(A[x],J[H[x]]) == times(trace,x) for x in pts)
                rotations.add(tuple(A.values()))
                if not split and q in (4,9,16) and pow_field(trace,int(q**0.5),mul)==trace:
                    assert all(A[x]==x for x in pts) or all(A[x]==times(neg[1],x) for x in pts)
        assert len(rotations) == (q-1 if split else q+1)
        if len(rotations)<3:
            continue
        for _ in range(220):
            t0,t1,t2 = rng.sample(axes,3)
            if len({t[0] for t in (t0,t1,t2)})!=3:
                continue
            A,D,E = (perms[t] for t in (t0,t1,t2))
            if any(A[x]==D[x]==E[x]==x for x in pts):
                continue
            # [AD,AE] = AD AE DA EA
            def comm(x):
                for M in (A,E,A,D,E,A,D,A):
                    x=M[x]
                return x
            v=comm(zero)
            assert Q(v) and all(diff(comm(x),x)==v for x in pts)
            good+=1
    if q in (4,9,16):
        s=int(q**0.5)
        base=[x for x in K if pow_field(x,s,mul)==x]
        assert len(base)==s
        grid=set(product(base,repeat=2))
        for a,b in product(base,repeat=2):
            if a:
                assert {(add(mul(a,y),b),div(sub(x,b),a)) for x,y in grid}==grid
    print('q=%d: rotation counts, fixed points, traces and %d commutators OK'%(q,good))


def pow_field(x,n,mul):
    z=1
    for _ in range(n):
        z=mul(z,x)
    return z


def check_planes(q):
    # For every smooth direction plane and offset, verify uniqueness of the
    # lifted reflection parameter for a fixed nontrivial image of that plane.
    K=range(q)
    V=list(product(K,repeat=4))
    dirs=[x for x in V if next((v for v in x if v),0)==1]
    Q=lambda x:(x[0]*x[1]+x[2]*x[3])%q
    B=lambda x,y:sum(x[i]*y[i^1] for i in range(4))%q
    sub=lambda x,t,y:tuple((a-t*b)%q for a,b in zip(x,y))
    def normalize(x):
        v=next(a for a in x if a)
        return tuple(a*pow(v,-1,q)%q for a in x)
    axes=[u for u in dirs if Q(u)]
    rng=Random(113+q)
    n=0
    for u in axes:
        # W=u^perp. Represent a linear form by its unique normal in W.
        ell=rng.choice(V)
        ell=sub(ell,B(u,ell)*pow(B(u,u),-1,q),u)
        images={}
        for s in axes:
            R=lambda x:sub(x,B(x,s)*pow(Q(s),-1,q),s)
            if s==u:
                continue
            w=normalize(R(u))
            assert R(R(u))==u and Q(R(u))==Q(u)
            for z in K:
                r=R(sub(ell,z*pow(Q(s),-1,q),s))
                r=sub(r,B(w,r)*pow(B(w,w),-1,q),w)
                if (w,r)==(u,ell):
                    continue
                images[w,r]=images.get((w,r),0)+1
                n+=1
        assert max(images.values())<=2
    print('q=%d: %d nontrivial plane images, multiplicity <= 2'%(q,n))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for q in (3,4,5,7,8,9,11,13,16):
        check(q)
    for q in (3,5):
        check_planes(q)
