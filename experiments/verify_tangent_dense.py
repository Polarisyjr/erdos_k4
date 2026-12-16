"""Finite checks for the plane bijections and the characteristic-two exception."""
from collections import defaultdict
from itertools import combinations, product
from random import Random

from verify_b3_local import field


def check(q, cone):
    rng = Random(100*q+cone)
    k = range(q)
    add, mul = field(q)
    opp = [next(y for y in k if add(x, y) == 0) for x in k]
    inv = {x: next(y for y in k if mul(x, y) == 1) for x in k if x}

    def sub(x, y):
        return add(x, opp[y])

    def scale(c, u):
        return tuple(mul(c, a) for a in u)

    def plus(u, v):
        return tuple(add(a, b) for a, b in zip(u, v))

    def polar(u, v):
        if cone:
            return sub(add(mul(u[0], v[2]), mul(u[2], v[0])),
                       mul(add(1, 1), mul(u[1], v[1])))
        return sub(add(mul(u[0], v[3]), mul(u[3], v[0])),
                   add(mul(u[1], v[2]), mul(u[2], v[1])))

    # k=b on the cone makes many secants coincide. For the smooth quadric
    # choose random offsets. Last coordinate of each row stores the offset.
    rows = [(1, a, mul(a, a), b, b) if cone
            else (1, a, b, mul(a, b), rng.randrange(q)) for a, b in product(k, repeat=2)]
    slots = defaultdict(list)
    for a, b in combinations(rows, 2):
        if not polar(a, b):
            continue
        for t in range(1, q):
            total = plus(a, scale(t, b))
            c = inv[next(x for x in total[:4] if x)]
            slots[scale(c, total)].append((scale(c, a), scale(mul(t, c), b)))
    keys = [s for s in slots if len(slots[s]) > 1]
    rng.shuffle(keys)
    assert keys
    pairs = shared = grids = 0
    for key in keys[:24]:
        (u, v), (w, z) = rng.sample(slots[key], 2)
        if not polar(w, u):
            w, z = z, w
        assert polar(w, u) and plus(u, v) == plus(w, z)
        # Brute-force the two affine planes in independent coordinates.
        p1, p2 = set(), set()
        for p in product(k, repeat=4):
            if polar(u, p) == u[4] and polar(v, p) == v[4]:
                p1.add(p)
            if polar(w, p) == w[4] and polar(z, p) == z[4]:
                p2.add(p)
        assert len(p1) == len(p2) == q*q
        shared += int(p1 == p2)
        image = set()
        for p in p1:
            t = mul(sub(polar(w, p), w[4]), inv[polar(w, u)])
            x = plus(p, scale(opp[t], u[:4]))
            y = plus(p, scale(t, v[:4]))
            r = plus(x, scale(t, w[:4]))
            assert plus(r, scale(t, z[:4])) == y
            if t:
                assert len({x, y, p, r}) == 4
                grids += 1
            else:
                assert p in p2
            image.add(r)
        assert image == p2
        if not (cone and add(1, 1) == 0):
            assert len(p1 & p2) <= q
        else:
            assert p1 == p2 or not p1 & p2
        pairs += 1
    if cone and add(1, 1) == 0:
        # Verify the repeated label test in section 7, with V(a)=a and V=0.
        for linear in (True, False):
            for a, c in combinations(range(1, q), 2):
                labels = defaultdict(list)
                for t, s in product(k, repeat=2):
                    label = sub(mul(t, inv[a]), mul(s, inv[c])) if linear else sub(t, s)
                    labels[label].append((t, s))

                def last(a, t):
                    return add(mul(a, t) if linear else 0, mul(t, t))

                for group in labels.values():
                    for (t, s), (r, h) in combinations(group, 2):
                        dt = sub(mul(t, t), mul(r, r))
                        ds = sub(mul(s, s), mul(h, h))
                        assert dt and ds
                        assert mul(ds, sub(last(a, t), last(a, r))) == mul(dt, sub(last(c, s), last(c, h)))
    print(f"q={q}  {'cone' if cone else 'split'}  bijections={pairs}  equal planes={shared}  quadrangles={grids}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for size in (3, 4, 5, 8, 9):
        for kind in (False, True):
            check(size, kind)
