"""Small-field checks for additive rows, conflicts and fourth traces."""
from collections import Counter
from itertools import product
from random import Random

from verify_b3_local import field


def check(q):
    _, mul = field(q)
    r = range(q)
    rng = Random(q)
    sq = [mul(x, x) for x in r]
    root = [sq.index(x) for x in r]

    def trace(x):
        value = 0
        for i in range(q.bit_length() - 1):
            value ^= x
            x = sq[x]
        assert value in (0, 1)
        return value

    def psi(x):
        return 1 - 2 * trace(x)

    def row(kind, c):
        v, w = 1, rng.choice(r)
        if kind == 'poly':
            return [mul(c, x) ^ mul(w, sq[x]) ^ mul(v, sq[sq[x]]) for x in r]
        if kind == 'root':
            return [mul(c, x) ^ mul(v, root[x]) for x in r]
        return [mul(c, x) ^ mul(v, root[root[x]]) for x in r]

    cross = blocks = linear = 0
    for kind, (c, d) in product(('poly', 'root', 'fourth_root'), ((1,1), (2,3), (1,0))):
        f = row(kind, c)
        g = f if c == d else row(kind, d)

        def B(h, l):
            return mul(f[h], l) ^ mul(g[l], h)

        S = [(h,l) for h,l in product(r,r) if h and l and not B(h,l)]
        if c == d:
            S = [(h,h) for h in r if h]
            assert all(not B(h,l) for h,l in S)
        for h,l in S:
            for x,y in product(r, r):
                z = rng.choice(r)
                w = z ^ B(x,y)
                zz = z ^ B(h,y)
                ww = zz ^ B(x ^ h, y ^ l)
                assert z ^ ww == B(x, y ^ l)
                assert zz ^ w == B(x ^ h, y)
                assert zz ^ B(h, y ^ l) == z
                cross += 1
        # Track repeated points in the image S' with multiplicity.
        for beta in range(1, q):
            alpha = rng.choice(r)
            R = []
            for h in r:
                b = [psi(mul(beta, B(h,y))) for y in r]
                R.append(next(t for t in r if b == [psi(mul(t,y)) for y in r]))
            energies = Counter((R[h]^R[v],l^u) for (h,l),(v,u) in product(S,S))
            mat = [[0]*q for _ in r]
            for y in r:
                for h,l in S:
                    mat[y][y^l] += psi(mul(alpha,h) ^ mul(beta, B(h,y)))
            assert mat == list(map(list,zip(*mat)))
            fourth_trace = sum(sum(a*b for a,b in zip(s,t))**2 for s,t in product(mat,mat))
            assert fourth_trace <= q * sum(x*x for x in energies.values())
            blocks += 1
            if c == d:
                for i in r:
                    mat[i][i] += 1
                for i,j in product(r,r):
                    actual = sum(a*b for a,b in zip(mat[i],mat[j]))
                    t = i ^ j
                    expected = q*psi(mul(alpha,t) ^ mul(beta, B(t,i))) if R[t] == 0 else 0
                    assert actual == expected
                linear += 1
    print(f'q={q} checked {cross} crosses, {blocks} fourth traces, {linear} linear blocks')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for size in (8,16):
        check(size)


def check_quadratic(q):
    _, mul = field(q)
    k = range(q)
    inv = {v: next(i for i in k if mul(i, v) == 1) for v in k if v}
    cube = [mul(x, mul(x, x)) for x in k]
    rng = Random(11*q)
    for delta in k:
        def plus(x, y):
            return x[0]^y[0], x[1]^y[1]^mul(delta, mul(x[0], y[0]))

        def gamma(t):
            return t, cube[t]

        for t in k:
            assert plus(gamma(t), gamma(t^delta)) == gamma(delta)
        ca = rng.choice(k)
        cc = ca ^ delta
        va, vc = rng.choices(range(1, q), k=2)
        m = mul(va, vc)
        for x, y, z in product(k, repeat=3):
            w = z ^ mul(mul(x, y), mul(va,x) ^ mul(vc,y) ^ delta)
            r, s = mul(va, x), mul(vc, y)
            X = r, mul(m,z)^cube[r]
            Y = s, mul(m,w)^cube[s]
            assert plus(X, Y) == gamma(r^s)
            assert plus(X, X) == (0, mul(delta, mul(r,r)))
            xx = mul(inv[va], r)
            yy = mul(inv[vc], s)
            assert xx == x and yy == y
            f = mul(x, mul(va,x)^ca)
            g = mul(y, mul(vc,y)^cc)
            assert z ^ w == mul(f, y) ^ mul(x, g)
    print(f'q={q} checked quadratic labels and reflected steps for all {q} offsets')


if __name__ == '__main__':
    for size in (8,16):
        check_quadratic(size)
