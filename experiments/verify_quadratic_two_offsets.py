"""Finite checks for the vector pairing in conlon_quadratic_two_offsets.md."""
from itertools import permutations, product
from random import Random

from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q):
    add, mul = field(q)
    k = range(q)
    neg = {a: next(b for b in k if add(a, b) == 0) for a in k}
    inv = {a: next(b for b in k if mul(a, b) == 1) for a in range(1, q)}
    rng = Random(q)
    g = [(rng.randrange(q), rng.randrange(q)) for _ in k]
    g[0] = g[1] = (0, 0)
    g[2] = (1, 0)
    g[3] = (0, 1)
    pairs = edges = cycles = 0
    for b, c in permutations(k, 2):
        h = add(b, neg[c])
        gamma = tuple(mul(h, add(x, neg[y])) for x, y in zip(g[b], g[c]))

        def line(side, v):
            m, d, e = v
            intercept = (b, c)[side]
            a, z = g[intercept]
            d0 = add(d, mul((h, neg[h])[side], m))
            bucket = m, add(d0, neg[mul(add(intercept, intercept), m)]), e
            pts = {(x, add(mul(m, x), intercept),
                    add(d0, mul(x, add(mul(m, m), a))), add(e, mul(x, z))) for x in k}
            return bucket, pts

        def step(v, t):
            return tuple(add(x, y) for x, y in zip(v, (t, mul(inv[t], gamma[0]),
                                                       mul(inv[t], gamma[1]))))

        for v in product(k, repeat=3):
            key, pts = line(0, v)
            assert key == line(1, v)[0]
            pairs += 1
            if v[1:] != (0, 0):
                continue  # simultaneous translation in the last two coordinates
            expected = {step(v, t) for t in range(1, q)}
            observed = {w for w in product(k, repeat=3) if pts & line(1, w)[1]}
            assert observed == expected
            edges += len(expected)
            for r, t in permutations(range(1, q), 2):
                if r == neg[t]:
                    continue
                walk = [v, step(v, r), step(step(v, r), t), step(v, t)]
                lines = [line(i % 2, w)[1] for i, w in enumerate(walk)]
                intersections = [lines[i-1] & lines[i] for i in range(4)]
                assert all(len(s) == 1 for s in intersections)
                assert len(set.union(*intersections)) == 4
                cycles += 1
    print(f"q={q}  pairs={pairs}  edges={edges}  lifted cycles={cycles}")


if __name__ == "__main__":
    for size in (4, 5, 7, 8, 9):
        check(size)
