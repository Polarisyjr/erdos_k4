"""Direct finite checks for the two round 12 notes. Standard library only."""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

from lines_fq4 import LineSpace
from round11c_common import GF


def check_paths(q):
    space = LineSpace.build(q, 4)
    rng = Random(302 + q)
    order = list(range(len(space.lines)))
    rng.shuffle(order)
    chosen = set()
    stars = [set() for _ in space.pt_lines]
    for line in order:
        if not space.creates_c4(chosen, stars, line):
            chosen.add(line)
            for x in space.line_pts[line]:
                stars[x].add(line)
    pts = list(map(set, space.line_pts))
    triangles = 0
    for i, j, k in combinations(chosen, 3):
        if pts[i] & pts[j] and pts[j] & pts[k] and pts[k] & pts[i]:
            triangles += not (pts[i] & pts[j] & pts[k])
    J = sum(len(star) * (len(star) - 1) for star in stars)
    n = collisions = lost = conflicts = 0
    for x, star in enumerate(stars):
        ends = Counter()
        for i in star:
            for p in pts[i] - {x}:
                for line in stars[p] - {i}:
                    n += 1
                    ends.update(pts[line] - {p})
        collisions += sum(t * (t - 1) // 2 for t in ends.values())
        for start in range(0, len(star), q):
            marks = defaultdict(list)
            for i in sorted(star)[start:start + q]:
                for p in pts[i] - {x}:
                    for line in stars[p] - {i}:
                        marks[line].append(p)
            lost += sum(len(b) for b in marks.values() if len(b) > 1)
            far = [pts[line] - set(b) for line, b in marks.items() if len(b) == 1]
            conflicts += sum(bool(a & b) for a, b in combinations(far, 2))
    assert n == (q - 1) * J and 2 * triangles <= J
    assert collisions == 6 * (q - 2) * triangles
    assert lost <= 12 * triangles and conflicts <= collisions
    print(f'paths q={q} lines={len(chosen)} T={triangles} J={J} '
          f'marks={n} lost={lost} conflicts={conflicts} collisions={collisions}')


def check_quadratic(q):
    F = GF(q)
    A, M, sub, div = F.add, F.mul, F.sub, F.div
    K, nz = range(q), range(1, q)
    # A a^2 + B ab + C b^2 + E e. Use the actual four-dimensional
    # coordinates to recover all intersections, including extraneous edges.
    rng = Random(q)
    coeffs = set(product(K, repeat=4)) if q <= 5 else {
        tuple(rng.randrange(q) for _ in range(4)) for _ in range(18)}
    coeffs.update([(1, 0, 0, 1), (1, 0, 0, 0), (1, 1, 1, 0), (1, 1, 0, 0)])
    for c, b, h, E in sorted(coeffs):
        def f(u):
            return A[sub(div(c, u), b)][M[h][u]]
        def slope(a, r, e):
            return A[A[M[c][M[a][a]]][M[b][M[a][r]]]][A[M[h][M[r][r]]][M[E][e]]]
        buckets = defaultdict(list)
        for u, r, s in product(nz, nz, K):
            a = sub(s, div(r, u))
            e = F.neg[M[r][u]]
            z = slope(a, r, e)
            d = M[sub(slope(s, 0, 0), z)][u]
            for x in K:
                if x != u:
                    point = x, A[M[a][x]][r], A[M[z][x]][d], A[M[r][x]][e]
                    buckets[point].append((u, r, s))
        real = {tuple(sorted(pair)) for group in buckets.values()
                for pair in combinations(group, 2)}
        expected = set()
        for u, r in product(nz, nz):
            if A[div(c, u)][div(c, u)] == b:
                expected.update(((u, r, s), (u, r, t)) for s, t in combinations(K, 2))
            for v in range(u + 1, q):
                for t in nz:
                    D = sub(M[r][u], M[t][v])
                    if not D or r == t:
                        continue
                    lhs = M[sub(r, t)][sub(M[r][f(u)], M[t][f(v)])]
                    if lhs != M[E][M[sub(u, v)][D]]:
                        continue
                    delta = A[sub(div(t, v), div(r, u))][div(M[sub(r,t)][sub(r,t)], D)]
                    if not E and c and f(u):
                        j = M[r][f(u)]
                        den = sub(M[c][A[F.inv[u]][F.inv[v]]], b)
                        assert den and delta == div(M[j][sub(F.inv[v], F.inv[u])], den)
                    expected.update(((u, r, s), (v, t, A[s][delta])) for s in K)
        assert real == expected, (q, c, b, h, E, next(iter(real ^ expected)))
    print(f'local edges q={q} coefficient tuples={len(coeffs)} OK')


def check_polar(q):
    F = GF(q)
    K, M, A = range(q), F.mul, F.add
    rows = []
    for t, u in combinations(K, 2):
        s, p = A[t][u], M[t][u]
        rows.append((A[1][1], F.neg[s], A[p][p], A[M[t][t]][M[u][u]],
                     F.neg[M[p][s]], A[M[p][p]][M[p][p]]))
    counts = Counter()
    for coeffs in product(K, repeat=6):
        zeros = 0
        for row in rows:
            value = 0
            for x, y in zip(row, coeffs):
                value = A[value][M[x][y]]
            zeros += value == 0
        counts[zeros] += 1
        if F.p == 2:
            b, d, e = coeffs[1], coeffs[3], coeffs[4]
            assert bool(zeros) == bool(e or (b and d) or (not b and not d))
    pairs = len(rows)
    assert sum(z * n for z, n in counts.items()) == pairs * q**5
    assert sum(z * (z - 1) * n for z, n in counts.items()) == pairs * (pairs - 1) * q**4
    print(f'polar q={q} exceptional={counts[0]}/{q**6} moments OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for q in (3, 5):
        check_paths(q)
    for q in (3, 4, 5, 7, 8, 9, 11):
        check_quadratic(q)
    for q in (3, 4, 5, 7, 8):
        check_polar(q)
