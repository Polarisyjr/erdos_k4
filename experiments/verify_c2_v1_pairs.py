"""Finite checks for the C2 v1 involution walk, in characteristic two.

E is represented by K[g]/(g^3+H*g+C).  The line checks use actual
intercepts and slopes, independently of the product-constant identity.
"""
from collections import Counter
from itertools import product, permutations
from functools import lru_cache
from verify_b3_local import field


def check(q, pure):
    if q == 2:
        mul = int.__and__
    elif q == 32:
        def mul(x, y):
            z = 0
            while y:
                if y & 1:
                    z ^= x
                y >>= 1
                x <<= 1
                if x & 32:
                    x ^= 0b100101
            return z
    else:
        _, mul = field(q)
    K = range(q)
    inv = [0]+[next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    sq = lambda x: mul(x, x)
    cube = lambda x: mul(sq(x), x)
    H = 0 if pure else 1
    C = next(c for c in range(1, q) if all(cube(x)^mul(H,x)^c for x in K))
    def matprod(A, B):
        a,b,c,d = A
        e,f,g,h = B
        return (mul(a,e)^mul(b,g),mul(a,f)^mul(b,h),
                mul(c,e)^mul(d,g),mul(c,f)^mul(d,h))
    def proj(A):
        k = inv[next(x for x in A if x)]
        return tuple(mul(x,k) for x in A)
    def surf(A):
        a,b,c,d = A
        return (mul(mul(a,b)^mul(H,mul(c,d))^mul(C,sq(c)),
                    mul(b,d)^mul(H,mul(a,c))^mul(C,sq(c)))
                ^mul(mul(C,c),cube(a^d)))
    def act(A, x):
        a,b,c,d = A
        if x == q:
            return mul(a,inv[c]) if c else q
        denom = mul(c,x)^d
        return mul(mul(a,x)^b,inv[denom]) if denom else q
    S = [(C,sq(u)^mul(u,H),u,C) for u in K]
    double = Counter()
    for u,v in product(K,repeat=2):
        g = proj(matprod(S[u],S[v]))
        assert not surf(g)
        if u and v and u != v:
            double[g] += 1
    assert max(double.values(),default=0) <= 1
    good = Counter()
    bad = 0
    for u,v,w in product(K, repeat=3):
        g = proj(matprod(matprod(S[u],S[v]),S[w]))
        if not u or not v or u == v or not surf(g):
            bad += 1
        else:
            good[g] += 1
    assert max(good.values(),default=0) <= 8

    # Coordinates in the extension are triples in the basis 1,g,g^2.
    one = (1,0,0)
    plus = lambda x,y: tuple(a^b for a,b in zip(x,y))
    scale = lambda t,x: tuple(mul(t,a) for a in x)
    def times(x,y):
        z = [0]*5
        for i,r in enumerate(x):
            for j,s in enumerate(y):
                z[i+j] ^= mul(r,s)
        for i in (4,3):
            z[i-3] ^= mul(C,z[i])
            z[i-2] ^= mul(H,z[i])
        return tuple(z[:3])
    @lru_cache(None)
    def reciprocal(x):
        y = one
        n = q**3-2
        a = x
        while n:
            if n&1:
                y = times(y,a)
            a = times(a,a)
            n >>= 1
        assert times(x,y)==one
        return y
    slope = [reciprocal((0,a,1)) for a in K]
    @lru_cache(None)
    def pair(a,b):
        x = reciprocal(plus(slope[a],slope[b]))
        return x, times(x,slope[a]), times(x,slope[b])
    cycles = 0
    for a,b in permutations(K,2):
        x,L,M = pair(a,b)
        assert plus(L,M)==one
        swaps = 0
        for u in range(1,q):
            c,d = act(S[u],a),act(S[u],b)
            assert act(S[u],c)==a and act(S[u],d)==b
            if q in (c,d):
                continue
            y,N,P = pair(c,d)
            assert plus(x,scale(u,L))==plus(y,scale(u,P))
            assert plus(x,scale(u,M))==plus(y,scale(u,N))
            assert (x==y)==(a==d and b==c)
            if x==y:
                swaps += 1
                continue
            assert len({(x,L),(x,M),(y,N),(y,P)}) == 4
            assert plus(x,scale(u,L)) != plus(x,scale(u,M))
            cycles += 1
        assert swaps <= 2
    print(f'q={q} H={H} C={C} ordered_cycles_at_unit_difference={cycles} '
          f'good_triples={q**3-bad}/{q**3} max_good_fiber={max(good.values(),default=0)}')


if __name__=='__main__':
    assert __debug__
    for q in (2,4,8,16,32):
        check(q, False)
        if q in (4,16):
            check(q, True)
