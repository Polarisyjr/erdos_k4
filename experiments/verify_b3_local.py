"""Check per-line B2 reachability in T_q from actual finite intersections."""
from collections import Counter, defaultdict
from itertools import combinations, product

from verify_twisted_cubic_and_pgl4_barriers import gf9_add, gf9_mul

if not __debug__:
    raise RuntimeError("Enable assertions")


def field(q):
    if q == 9:
        return gf9_add, gf9_mul
    if q in (4, 8, 16):
        poly = {4: 0b111, 8: 0b1011, 16: 0b10011}[q]

        def mul(x, y):
            z = 0
            while y:
                if y & 1:
                    z ^= x
                x <<= 1
                if x >= q:
                    x ^= poly
                y >>= 1
            return z

        return int.__xor__, mul
    assert q in (3, 5, 7, 11, 13)
    return lambda a, b: (a+b) % q, lambda a, b: (a*b) % q


def check(q):
    add, mul = field(q)
    k = range(q)
    neg = {x: next(y for y in k if add(x, y) == 0) for x in k}
    squares = Counter(mul(x, x) for x in k if x)
    two = add(1, 1)
    three = add(1, two)
    pts = defaultdict(list)
    for a, b in product(k, repeat=2):
        aa = mul(a, a)
        offset = add(mul(two, mul(a, b)), neg[mul(a, aa)])
        for x in k:
            pts[x, add(mul(a, x), b), add(mul(aa, x), offset)].append((a, b))

    adj = defaultdict(dict)
    for pt, incident in pts.items():
        assert len(incident) <= 3
        for u, v in combinations(incident, 2):
            assert v not in adj[u]
            adj[u][v] = adj[v][u] = pt

    hist = Counter()
    for u in product(k, repeat=2):
        a, b = u
        assert len(adj[u]) == q - 1
        ends = set()
        for m, x in adj[u].items():
            for v, y in adj[m].items():
                if v == u:
                    continue
                # A second common neighbor would already be an ordinary graph C4.
                assert v not in ends and v[0] != a
                ends.add(v)
                assert (x == y) == (v in adj[u])
        count = len(ends - adj[u].keys())
        h = add(mul(three, mul(a, a)), neg[mul(two, b)])
        expected = (q-1)*(q-2) if h == 0 else (q-1)*(q-3) + squares[h]
        assert count == expected
        hist[count] += 1
    total = sum(x*n for x, n in hist.items())
    assert total == q*(q-1)**2*(q-2)
    print(f"q={q:2d}  reach -> lines {dict(sorted(hist.items()))}  total={total}")


if __name__ == "__main__":
    for size in (3, 4, 5, 7, 8, 9, 11, 13, 16):
        check(size)
