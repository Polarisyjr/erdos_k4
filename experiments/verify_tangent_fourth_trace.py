"""Four-step transports on actual tangent-plane lines and exact four-row test."""
from fractions import Fraction
from itertools import product, combinations
from random import Random
from verify_b3_local import field


def four_rows():
    maxima = [-100]*5
    expected = Fraction(0)
    p = Fraction(49,100)
    p3 = Fraction(401,1000)
    maxima3 = [-100]*5
    expected3 = Fraction(0)
    for rows in product(range(4),repeat=4):
        i,j,k,l = [rows.count(z) for z in range(4)]
        possible = any(all(rows[z] & (1 if z in left else 2) for z in range(4))
                       for left in combinations(range(4),2))
        assert possible == (i==0 and min(j,k)+l>=2)
        g = -20+8*i+20*l-i*(i-1)-l*(l-1)-14*i*l+6*j*k
        u,v = j+l,k+l
        t = u*(u-1)*v - 2*l*(u-1) + v*(v-1)*u - 2*l*(v-1)
        assert t == sum(1 for a,b,c in product(range(4),repeat=3) if len({a,b,c})==3
                        for side in (1,2) if rows[a]&side and rows[b]&side and rows[c]&(3-side))
        h = -18+12*i-18*l-3*i*(i-1)-5*l*(l-1)+6*i*l-6*j*k+6*t
        if not possible:
            maxima3[i]=max(maxima3[i],h)
            assert h<=0
            assert g<=0
            maxima[i] = max(maxima[i],g)
        ones = j+k+2*l
        expected3 += h*p3**ones*(1-p3)**(8-ones)
        expected += g*p**ones*(1-p)**(8-ones)
    assert maxima3==[0,0,0,0,-6] and expected3==Fraction(917828697,31250000000)
    print(f"256 three-row tests: maxima={maxima3}, independent expectation={expected3}")
    assert maxima==[0,0,0,-2,0] and expected==Fraction(80997,2500000)
    print(f'256 patterns: maxima={maxima}, independent expectation={expected}')


def check(q):
    K = range(q)
    add,mul = field(q)
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    sub = lambda x,y: add(x,neg[y])
    div = lambda x,y: mul(x,inv[y])
    plus = lambda x,y: tuple(map(add,x,y))
    minus = lambda x,y: tuple(map(sub,x,y))
    scale = lambda t,z: tuple(mul(t,x) for x in z)
    square = lambda t: mul(t,t)
    D = next(d for d in K if all(add(add(square(x),x),d) for x in K))
    rng = Random(422+q)
    rand = lambda: rng.choice(K)
    V = list(product(K,repeat=4))
    counts = [0,0,0]
    for form in (lambda x,y: mul(x,y),
                 lambda x,y: add(add(square(x),mul(x,y)),mul(D,square(y)))):
        def Q(z):
            return add(mul(z[0],z[1]), form(*z[2:]))
        def B(z,w):
            return sub(Q(plus(z,w)),add(Q(z),Q(w)))
        a,b = (1,0,0,0),(0,1,0,0)
        candidates = [z for z in V if z[0]==1 and z[1] and not Q(z)]
        U = [(0,0,x,y) for x,y in product(K,repeat=2)]
        for independent in (True,False):
            for _ in range(6):
                c = rng.choice(candidates)
                options = [z for z in candidates if B(z,c) and
                           bool(sub(mul(z[2],c[3]),mul(z[3],c[2])))==independent]
                if not options:
                    continue
                d = rng.choice(options)
                origin = tuple(rand() for _ in range(4))
                directions = [a,b,c,d]
                for defect in ([0] if independent else [0,rng.choice(range(1,q))]):
                    off = [B(v,origin) for v in directions]
                    off[3] = add(off[3],defect)
                    def move(X,i,j):
                        v,w = directions[i],directions[j]
                        Y = plus(X,scale(div(sub(off[j],B(w,X)),B(w,v)),v))
                        assert B(v,Y)==off[i] and B(w,Y)==off[j]
                        return Y
                    def walk(z,indices):
                        X = plus(origin,z)
                        for i,j in zip(indices,indices[1:]):
                            X = move(X,i,j)
                        return minus(X,origin)
                    returns = {z:walk(z,[0,1,2,3,0,1]) for z in U}
                    assert set(returns.values())==set(U)
                    shift = returns[U[0]]
                    if independent:
                        assert sum(minus(y,shift)==z for z,y in returns.items())==1
                        counts[0] += 1
                    else:
                        assert all(minus(y,z)==shift for z,y in returns.items())
                        assert bool(Q(shift))==bool(defect)
                        if defect:
                            counts[1] += 1
                            continue
                        counts[2] += 1
                        for z in U:
                            hs = (0,0,c[2],c[3])
                            R = minus(z,scale(div(B(z,hs),Q(hs)),hs))
                            for i,j in combinations((1,2,3),2):
                                assert walk(z,[0,i,j,0,1])==R
                            if R==z:
                                continue
                            def line(i,x):
                                start = plus(origin,x)
                                if i:
                                    start = move(start,0,i)
                                return {plus(start,scale(t,directions[i])) for t in K}
                            lines = [line(0,R),line(1,z),line(2,R),line(3,R)]
                            hits = [lines[i]&lines[j] for i in (0,1) for j in (2,3)]
                            assert all(len(S)==1 for S in hits) and len(set.union(*hits))==4
    print(f'q={q}: independent, nonzero translation, linear={counts}')
    assert all(counts)


if __name__=='__main__':
    assert __debug__
    four_rows()
    for size in (4,5,7,8,9,11):
        check(size)
