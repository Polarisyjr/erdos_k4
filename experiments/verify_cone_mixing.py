"""Check cone matching coordinates, secant multiplicities and the weighted trace identity."""
from collections import Counter, defaultdict
from cmath import exp, pi
from itertools import combinations, permutations, product
from random import Random

from verify_b3_local import field


def six_pairs():
    valid = 0
    for bits in product((0,1),repeat=8):
        A, B = bits[:4], bits[4:]
        if any(A[i]*B[j]*A[k]*B[l] for i,j,k,l in permutations(range(4))):
            continue
        valid += 1
        y = sum(A[i]*B[j] for i,j in permutations(range(4),2))
        z = sum(A[i]*B[i^1] for i in range(4))
        assert 3*(y+z) <= 4*sum(bits)
    print(f'six-pair inequality OK on all {valid} admissible patterns')


def check(q):
    add, mul = field(q)
    K = range(q)
    rng = Random(271 * q)
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    inv = {x: next(y for y in K if mul(x, y) == 1) for x in K if x}
    sub = lambda a, b: add(a, neg[b])
    div = lambda a, b: mul(a, inv[b])
    sq = lambda x: mul(x, x)
    two = add(1, 1)
    p = next(t for t in range(2, q + 1) if q % t == 0)
    psi = [exp(2j*pi*(x % p)/p) for x in K]
    assert all(abs(psi[add(x,y)] - psi[x]*psi[y]) < 1e-7 for x,y in product(K, repeat=2))
    D = [[(k, rng.randrange(q)) for k in K if rng.random() < .87] for _ in K]
    def polynomial(f, a):
        return add(f[0], mul(a, add(f[1], mul(a, f[2]))))

    def point(a, u, k, b, e, x):
        return x, add(mul(a,x),u), add(add(mul(sq(a),x),mul(mul(two,a),u)),k), add(e,mul(b,x))

    def label(a, u, k, e, G, P):
        return (add(u, mul(G[2],a)), sub(sub(e,mul(P[1],u)),mul(P[2],add(mul(mul(two,a),u),k))))

    for _ in range(250):
        G, P = rng.choices(K,k=3), rng.choices(K,k=3)
        a,c = rng.sample(K,2)
        k,l = polynomial(G,a), polynomial(G,c)
        b,d = polynomial(P,a), polynomial(P,c)
        u,e = rng.choices(K,k=2)
        v = neg[add(u, div(sub(k,l),sub(a,c)))]
        x = div(sub(v,u),sub(a,c))
        f = add(e,mul(sub(b,d),x))
        assert point(a,u,k,b,e,x) == point(c,v,l,d,f,x)
        j,w = label(a,u,k,e,G,P)
        assert label(c,v,l,f,G,P) == (neg[add(j,G[1])],w)

    counts = [Counter() for _ in K]
    for a in K:
        for (k,b),(l,d) in combinations(D[a],2):
            counts[a][div(sub(b,d),sub(k,l))] += 1
    # For each two chords there are two possible pairings.
    singular = 0
    for a,c in combinations(K,2):
        records = Counter((r,add(k,mul(r,l)),add(b,mul(r,d)))
                          for (k,b),(l,d),r in product(D[a],D[c],inv))
        n = sum(m*(m-1)//2 for m in records.values())
        assert n == 2*sum(counts[a][t]*counts[c][t] for t in K)
        singular += n

    lam = rng.choice(list(inv))
    U = defaultdict(Counter)
    for a in K:
        for k,b in D[a]:
            for l,d in D[a]:
                if l != k:
                    h = sub(k,l)
                    U[a][div(sub(b,d),h),h] += 1
    for a,c in product(K,repeat=2):
        if a == c:
            continue
        m = div(lam,sq(sub(a,c)))
        matrix = [[psi[mul(m,sub(mul(b,l),mul(k,d)))] for l,d in D[c]] for k,b in D[a]]
        trace = sum(abs(sum(x*y.conjugate() for x,y in zip(X,Y)))**2 for X,Y in product(matrix,repeat=2))
        expanded = len(D[a])*len(D[c])**2
        for (t,h),count in U[a].items():
            expanded += count*abs(sum(psi[mul(mul(m,h),sub(mul(t,l),d))] for l,d in D[c]))**2
        assert abs(trace-expanded) < 1e-6
    if q <= 9:
        labels = list(product(K,repeat=2))
        dot = lambda x,y: add(mul(x[0],y[0]),mul(x[1],y[1]))
        f, g = [], []
        for _ in range(2):
            values = [rng.randrange(3) for x in labels]
            avg = sum(values)/q**2
            (f if not f else g).extend(t-avg for t in values)
        f, g = dict(zip(labels,f)), dict(zip(labels,g))
        def spectrum(table):
            return {s:abs(sum(table[x]*psi[dot(s,x)] for x in labels)/q**2)**2
                    for s in labels}
        sf, sg = spectrum(f), spectrum(g)
        def autocorr(table,v,w):
            return sum(table[u,e]*table[add(u,v),add(e,w)] for u,e in labels)/q**2
        def proj(table,v,w):
            if p == 2 or not v:
                return autocorr(table,v,w)
            return sum(autocorr(table,v,t) for t in K)/q
        projected = sum(proj(f,v,w)*proj(g,neg[v],w) for v,w in labels)/q**2
        main = sum(sf[s]*sg[s] for s in labels if p == 2 or not s[1])
        extra = 0.
        if p != 2:
            def residual(table):
                vals = [autocorr(table,0,t) for t in K]
                return [z-sum(vals)/q for z in vals]
            extra = sum(a*b for a,b in zip(residual(f),residual(g)))/q**2
        assert abs(projected-main-extra) < 1e-8
        for _ in range(15):
            a,c = rng.sample(K,2)
            k,l,b,d = rng.choices(K,k=4)
            h = sub(a,c)
            slope = div(sub(b,d),h)
            def match(u,e):
                v = neg[add(u,div(sub(k,l),h))]
                return v,add(e,mul(slope,sub(v,u)))
            for _ in range(10):
                u,e,v,w = rng.choices(K,k=4)
                U,E = match(u,e)
                assert match(add(u,v),add(e,w)) == (sub(U,v),sub(add(E,w),mul(mul(two,slope),v)))
    print(f'q={q}: label and trace identities OK, two-row collisions={singular}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    six_pairs()
    for size in (3,4,5,7,8,9,11,13,16):
        check(size)
