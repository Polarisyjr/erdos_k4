"""Test the paired reflection identities in split and nonsplit tangent planes."""
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    rng = Random(7403+q)
    K = range(q)
    add, mul = field(q)
    neg = [next(y for y in K if not add(x,y)) for x in K]
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    sub = lambda a,b: add(a,neg[b])
    div = lambda a,b: mul(a,inv[b])
    plus = lambda a,b: tuple(map(add,a,b))
    minus = lambda a,b: tuple(map(sub,a,b))
    scale = lambda t,a: tuple(mul(t,u) for u in a)
    square = lambda t: mul(t,t)
    pairs = list(product(K, repeat=2))
    hlist = [(1,j) for j in K]+[(0,1)]
    total = quads = tests = 0
    # x^2+xy+D y^2 anisotropic
    D = next(d for d in K if all(add(add(square(x),x),d) for x in K))
    for form in (lambda x,y: mul(x,y),
                 lambda x,y: add(add(square(x),mul(x,y)),mul(D,square(y)))):
        def Q(z):
            return add(mul(z[0],z[1]), form(*z[2:]))
        def B(z,w):
            return sub(Q(plus(z,w)),add(Q(z),Q(w)))
        def refl(z,h,r):
            return minus(z,scale(div(sub(B(z,h),r),Q(h)),h))
        U = [(0,0,x,y) for x,y in pairs]
        axes = [(0,0,x,y) for x,y in hlist if form(x,y)]
        perms = []
        for h in axes:
            for r in K:
                p = {z: refl(z,h,r) for z in U}
                assert all(p[p[z]]==z and ((z==p[z])==(B(h,z)==r)) for z in U)
                perms.append(p)
        n = len(U)
        for _ in range(24):
            E = set(rng.sample(U,rng.randrange(n+1)))
            lhs = sum((n*sum(p[z] in E for z in E)-len(E)**2)**2 for p in perms)
            assert lhs <= 2*q*(len(E)*(n-len(E)))**2
            tests += 1
        a,b = (1,0,0,0),(0,1,0,0)
        s = plus(a,b)
        for h in axes:
            for t in K:
                if t in (0,1) or mul(t,sub(1,t)) != neg[Q(h)]:
                    continue
                c = plus((t,sub(1,t),0,0),h)
                d = minus(s,c)
                assert Q(c)==Q(d)==0
                origin = tuple(rng.choice(K) for _ in range(4))
                def trans(P,i):
                    step = div(B(i,minus(P,origin)),B(i,a))
                    return plus(P,scale(step,minus(i,a))),step
                for z in U:
                    P = plus(origin,z)
                    M,u = trans(P,c)
                    N,v = trans(P,d)
                    assert trans(plus(origin,refl(z,h,0)),c)[0] == N
                    assert (M==N)==(u==0)==(v==0)
                    for Y,i,j,k in ((M,c,d,u),(N,d,c,v)):
                        assert B(i,Y)==B(i,origin) and B(j,Y)==B(j,origin)
                        X = minus(P,scale(k,a))
                        Z = plus(P,scale(k,b))
                        assert X==minus(Y,scale(k,i))
                        assert Z==plus(Y,scale(k,j))
                        if k:
                            assert len({P,X,Y,Z})==4
                            quads += 1
                    total += 1
    print(f'q={q}: reflection compositions={total}, true cycles={quads}, variance tests={tests}')
    return total


if __name__ == '__main__':
    assert __debug__
    assert sum(check(q) for q in (3,4,5,7,8,9,11,13,16)) > 0
