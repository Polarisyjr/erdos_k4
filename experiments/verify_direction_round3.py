"""Verify A1 transfer ratios and B2 moment identities on prime and extension fields."""
from collections import Counter
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    rng = Random(72+q)
    add, mul = field(q)
    k = range(q)
    minus = [next(y for y in k if not add(x,y)) for x in k]
    inv = {x: next(y for y in k if mul(x,y)==1) for x in k if x}

    def dot(v,w):
        s = 0
        for x,y in zip(v,w):
            s = add(s,mul(x,y))
        return s

    def cross(v,w):
        return tuple(add(mul(v[i-2],w[i-1]),minus[mul(w[i-2],v[i-1])]) for i in range(3))

    def proj(n):
        return [(0,)*i + (1,) + v for i in range(n) for v in product(k,repeat=n-i-1)]

    # Nonzero transfer slopes along the three intersections of the assigned planes.
    local = proj(3)
    slopes = 0
    for _ in range(300):
        a,b,c = rng.sample(local,3)
        if not dot(a,cross(b,c)):
            continue
        fa,fb,fc = (rng.choice([f for f in local if not dot(f,d)]) for d in (a,b,c))
        if not all((dot(fa,b),dot(fa,c),dot(fb,a),dot(fb,c),dot(fc,a),dot(fc,b))):
            continue

        def slope(x,y,f,g):
            z = cross(f,g)
            # Evaluate the two coordinates with independently chosen auxiliaries.
            e = rng.choice([d for d in local if dot(f,d)])
            h = rng.choice([d for d in local if dot(g,d)])
            sx = mul(dot(x,cross(e,z)),inv[dot(f,e)])
            sy = mul(dot(y,cross(h,z)),inv[dot(g,h)])
            assert sx and sy
            return mul(sy, inv[sx])

        ratio = mul(mul(dot(fa,b),dot(fb,c)),dot(fc,a))
        ratio = mul(ratio,inv[mul(mul(dot(fb,a),dot(fc,b)),dot(fa,c))])
        direct = slope(a,b,fa,fb)
        via = mul(slope(a,c,fa,fc),slope(c,b,fc,fb))
        assert mul(via,ratio)==minus[direct]
        slopes += 1
    assert slopes

    pg = proj(4)
    planes = [tuple(i for i,p in enumerate(pg) if not dot(p,n)) for n in pg]
    N, b = len(pg), q*q+q+1
    assert all(len(pi)==b for pi in planes)
    def falling3(n):
        return n*(n-1)*(n-2)

    for size in (q, q*q, 2*q*q):
        sample = rng.sample(pg,size)
        # Each pair spans a unique projective line. Count all pairs with that key.
        pairs = Counter()
        for i,x in enumerate(sample):
            for y in sample[:i]:
                wedges = [add(mul(x[a],y[c]),minus[mul(x[c],y[a])])
                          for a in range(4) for c in range(a)]
                scale = inv[next(t for t in wedges if t)]
                pairs[tuple(mul(t,scale) for t in wedges)] += 1
        counts = {d*(d-1)//2:d for d in range(2,q+2)}
        linesum = sum(falling3(counts[w]) for w in pairs.values())
        chosen = set(sample)
        occ = [sum(pg[i] in chosen for i in pi) for pi in planes]
        assert sum(occ)==b*size and sum(x*x for x in occ)==b*size+(q+1)*size*(size-1)
        assert sum(falling3(x) for x in occ) - falling3(size) == q*linesum
    print(f'q={q}: {slopes} transfer ratios and 3 direction moment tests passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for size in (3,4,5,7,8,9):
        check(size)
