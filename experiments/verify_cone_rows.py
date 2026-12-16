"""Verify the characteristic-two row reduction directly over small fields."""
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    rng = Random(q)
    add, mul = field(q)
    assert add(1, 1) == 0
    k = range(q)
    sq = [mul(i, i) for i in k]
    cube = [mul(i, sq[i]) for i in k]
    root = [sq.index(i) for i in k]
    inv = {i: next(j for j in k if mul(i, j) == 1) for i in k if i}

    def trace(z):
        val = 0
        for _ in range(q.bit_length() - 1):
            val ^= z
            z = sq[z]
        assert val in (0, 1)
        return val

    spec = max(abs(sum((-1)**trace(mul(i,z) ^ mul(j,cube[z])) for z in k))
               for i, j in product(k, repeat=2) if i or j)
    assert spec**2 <= 4*q
    rows = list(product(k, repeat=2))
    for _ in range(10):
        a, c = rng.sample(k, 2)
        h = a ^ c
        va, vc = rng.choices(range(1, q), k=2)
        ua, uc, C, X, Z = rng.choices(k, k=5)
        l, m = mul(h, va), mul(h, vc)
        scale = mul(l, m)

        def b(i, j):
            f = Z ^ mul(sq[i], X) ^ mul(sq[h], j)
            U, V = (ua, va) if i == a else (uc, vc)
            return U ^ mul(V, root[f]) ^ mul(C, f)

        def height(r, d, u, e):
            left = d ^ mul(b(c, 0), r) ^ mul(b(a, r), u)
            right = e ^ mul(b(a, 0), u) ^ mul(b(c, u), r)
            return left, right

        for (r,d), (u,e) in product(rows, repeat=2):
            x, y = mul(m, root[r]), mul(l, root[u])
            left, right = height(r, d, u, e)
            assert (left == right) == (mul(scale, d ^ e) ^ cube[x] ^ cube[y] == cube[x ^ y])
        # Recover four actual lines from one additive square and inspect all corners.
        def line(x, y, coeff):
            return sq[mul(inv[coeff], x)], mul(inv[scale], y ^ cube[x])

        for s in k:
            t = rng.choice([i for i in k if i != s])
            i, j = rng.choice(rows)
            ls = [line(i, j, m), line(i ^ s ^ t, j ^ cube[s] ^ cube[t], m)]
            rs = [line(i ^ z, j ^ cube[z], l) for z in (s, t)]
            assert len({(r,u) for (r,d),(u,e) in product(ls,rs)}) == 4
            for (r,d), (u,e) in product(ls,rs):
                x, y = height(r,d,u,e)
                assert x == y
    print(f'q={q}: all row adjacency and square checks passed, max nonconstant eigenvalue={spec}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for size in (4, 8, 16):
        check(size)
