"""Compare skew-pair differences from coordinates and displacement lines.

The encoding and the determinant test do not assume absence of quadrangles.
Use repeated parallel planes and translates intentionally to exercise collisions.
"""
from collections import Counter, defaultdict
from itertools import product, permutations
from random import Random
from functools import lru_cache
from verify_b3_local import field


def test(q):
    K = range(q)
    add, mul = field(q) if q != 2 else (int.__xor__, int.__and__)
    neg = [next(y for y in K if not add(x, y)) for x in K]
    inv = [0]+[next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    scale = lambda t, x: tuple(mul(t, a) for a in x)
    plus = lambda x, y: tuple(map(add, x, y))
    sub = lambda x, y: plus(x, scale(neg[1], y))
    first = lambda v: next((a for a in v if a), 0)
    norm = lambda v: scale(inv[first(v)], v)
    dirs = [v for v in product(K, repeat=4) if first(v) == 1]
    zero = (0,)*4

    @lru_cache(None)
    def dot(l, v):
        t = 0
        for a, b in zip(l, v):
            t = add(t, mul(a, b))
        return t

    def reduce_by(v, e):
        return sub(v, scale(v[e.index(1)], e))

    @lru_cache(None)
    def annihilators(e, f):
        return [l for l in dirs if not dot(l, e) and not dot(l, f)]

    rng = Random(91+q)
    lines = {}
    def insert(P, a):
        L = frozenset(plus(P, scale(s, a)) for s in K)
        lines[L] = (P, a)

    for i, j in product(range(2), repeat=2):
        for a in dirs:
            if a[2:] == (0, 0):
                insert((0, 0, i, j), a)
    for _ in range(11):
        insert(tuple(rng.choice(K) for _ in zero), rng.choice(dirs))

    pairs = [(L, H) for L, H in permutations(lines, 2)
             if not L & H and lines[L][1] != lines[H][1]]
    direct = Counter()
    for l in dirs:
        table = {}
        for L, (P, a) in lines.items():
            g = dot(l, a)
            if g:
                u = scale(inv[g], a)
                table[L] = u, sub(P, scale(dot(l, P), u))
        for L, H in pairs:
            if L in table and H in table:
                u, x = table[L]
                v, y = table[H]
                direct[l, sub(v, u), sub(y, x)] += 1

    recorded = Counter()
    groups = defaultdict(list)
    for L, H in pairs:
        a, b = lines[L][1], lines[H][1]
        base = {sub(y, x): x for x in L for y in H}
        assert len(base) == q*q and zero not in base
        T = frozenset(norm(plus(a, scale(t, b))) for t in K) | {b}
        for e in T-{a, b}:
            for z in {reduce_by(v, e) for v in base}:
                f = norm(z)
                bar = lambda v: reduce_by(reduce_by(v, e), f)
                Z = bar(base[z])
                A = sub(bar(base[plus(z, e)]), Z)
                assert A != zero
                for s in K:
                    assert bar(base[plus(z, scale(s, e))]) == plus(Z, scale(s, A))
                groups[e, z].append((A, Z, T, frozenset((a, b))))
                for l in annihilators(e, f):
                    g = dot(l, A)
                    if g:
                        w = scale(inv[g], e)
                        recorded[l, w, sub(z, scale(dot(l, Z), w))] += 1
    assert direct == recorded
    # Compute p_j directly from distinct parallel lines.
    @lru_cache(None)
    def span(a, b):
        return frozenset(norm(plus(a, scale(t, b))) for t in K) | {b}
    par = Counter()
    masses = Counter(a for P, a in lines.values())
    for L, H in permutations(lines, 2):
        P, a = lines[L]
        Q, b = lines[H]
        if a == b:
            par[span(a, norm(sub(P, Q)))] += 1
    assert sum(par.values()) == sum(m*(m-1) for m in masses.values())
    assert sum(n*sum(masses[a] for a in j) for j, n in par.items()) <= (
        q*len(lines)**2 + sum(n**3 for n in masses.values()))
    expected = sum(n*n for n in direct.values())
    cases = Counter()
    for (e, z), records in groups.items():
        # Test (3) with every excluded direction space T.  Use a
        # hyperplane equation as the key for W, independently of T.
        by_slope = defaultdict(Counter)
        for A, Z, T, ab in records:
            by_slope[A][T] += 1
        for A, counts in by_slope.items():
            normal, = (l for l in annihilators(e, norm(z)) if dot(l, A) == 0)
            assert all(e in j and all(dot(normal, a) == 0 for a in j) for j in counts)
            mass = sum(n for a, n in masses.items() if dot(normal, a) == 0)
            bound = mass + sum(n for j, n in par.items()
                               if e in j and all(dot(normal, a) == 0 for a in j))
            assert sum(counts.values()) <= bound
            for T, n in counts.items():
                assert sum(counts.values()) - n <= bound - par[T]
        for (A, Z, T, ab), (B, Y, U, cd) in product(records, repeat=2):
            number = sum(dot(l, A) == dot(l, B) != 0 and dot(l, Y) == dot(l, Z)
                         for l in annihilators(e, norm(z)))
            if A == B and Z == Y:
                assert number == q
                kind = 'same'
            elif A == B:
                assert number <= 1
                kind = 'parallel'
            else:
                assert number <= 1
                if number:
                    assert sum(plus(Z, scale(t, A)) == plus(Y, scale(t, B)) for t in K) == 1
                kind = 'crossing'
            cases[kind] += number
    assert expected == sum(cases.values())
    # Test the exceptional direction bound on every ordered pair in a projective line.
    test_dirs = [a for a in dirs if a[2:] == (0, 0)]
    det = lambda a, b: add(mul(a[0], b[1]), neg[mul(a[1], b[0])])
    def value(a, b, e):
        return mul(det(e, a), mul(det(e, b), inv[det(a, b)]))
    for (a, b), (c, d) in product(permutations(test_dirs, 2), repeat=2):
        if {a, b} != {c, d}:
            assert sum(value(a, b, e) == value(c, d, e) for e in test_dirs) <= 2
    print(f'q={q} lines={len(lines)} skew_pairs={len(pairs)} charts={len(dirs)} '
          f'skew_energy_sum={expected} cases={dict(cases)} parallel_pairs={sum(par.values())}')


if __name__ == '__main__':
    assert __debug__
    for q in (2, 3, 4, 5):
        test(q)
