"""Check layer transfers and zero-offset collisions in conlon_a1_round4."""
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    add, mul = field(q)
    K = range(q)
    rng = Random(43 + q)
    neg = [next(y for y in K if not add(x, y)) for x in K]
    inv = [0] + [next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    sub = lambda x, y: add(x, neg[y])
    plus = lambda x, y: tuple(map(add, x, y))
    minus = lambda x, y: tuple(map(sub, x, y))
    scale = lambda c, x: tuple(mul(c, a) for a in x)

    def B(x, y):
        return add(sub(mul(x[0], y[1]), mul(x[1], y[0])),
                   sub(mul(x[2], y[3]), mul(x[3], y[2])))

    def rand():
        return tuple(rng.choices(K, k=4))

    closed = 0
    for _ in range(300):
        t = rng.sample(K, 4)
        p, k = rand(), rand()
        steps = [(0, 2), (2, 1), (1, 3), (3, 0)]

        def phi(i, j, u):
            return mul(mul(sub(p[i], p[j]), sub(u[i], u[j])),
                       inv[sub(t[j], t[i])])

        def F(u):
            f = 0
            for i, j in steps:
                f = add(f, phi(i, j, u))
            return f

        for h in K:
            y = minus(k, scale(h, p))
            z0 = z = rng.randrange(q)
            for i, j in steps:
                x = mul(sub(y[i], y[j]), inv[sub(t[j], t[i])])
                point = (x, add(y[i], mul(t[i], x)), add(z, mul(p[i], x)), h)
                z = add(z, phi(i, j, y))
                assert add(z, mul(p[j], x)) == point[2]
                for a in (i, j):
                    assert B((1, t[a], p[a], 0), point) == k[a]
            assert sub(z, z0) == sub(F(k), mul(h, F(p)))
            closed += z0 == z

    points = list(product(K, repeat=4))
    collisions = 0
    while collisions < 20:
        u, v, c = rand(), rand(), rand()
        s = plus(u, v)
        if not B(s, u) or B(s, u) != B(s, c) or not B(c, u):
            continue
        if any(c == plus(scale(a, u), scale(b, v)) for a, b in product(K, repeat=2)):
            continue
        d = minus(s, c)
        im = set()
        zeros = 0
        for P in points:
            if B(u, P) or B(v, P):
                continue
            r = mul(B(c, P), inv[B(c, u)])
            Y = plus(P, scale(r, minus(c, u)))
            assert B(c, Y) == B(d, Y) == 0
            assert mul(B(u, Y), inv[B(u, c)]) == r
            A = minus(P, scale(r, u))
            Z = plus(P, scale(r, v))
            assert A == minus(Y, scale(r, c)) and Z == plus(Y, scale(r, d))
            if r:
                assert len({P, Y, A, Z}) == 4
            else:
                zeros += 1
            im.add(Y)
        assert len(im) == q*q and zeros == q
        collisions += 1
    print(f"q={q}: {300*q} layer checks, {closed} closures, "
          f"{collisions} collision bijections")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for q in (4, 5, 7, 8, 9):
        check(q)
