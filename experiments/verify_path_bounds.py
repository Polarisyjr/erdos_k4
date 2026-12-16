"""Finite regression tests for proofs/conlon_path_bounds.md. Run without -O."""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random

from lines_fq4 import LineSpace, greedy_search

if not __debug__:
    raise RuntimeError("Enable assertions")


def choose2(n):
    return n * (n - 1) // 2


def audit(lines, exhaustive=False):
    """Uses only sets of finite points, independent of stored parallel classes."""
    m = len(lines)
    adj = defaultdict(set)
    meet = [dict() for _ in lines]
    for i, line in enumerate(lines):
        for x in line:
            for j in adj[x]:
                assert j not in meet[i]
                meet[i][j] = meet[j][i] = x
            adj[x].add(i)

    triangles = []
    for i, neighbors in enumerate(meet):
        for j, k in combinations(sorted(j for j in neighbors if j > i), 2):
            if k in meet[j] and neighbors[j] != neighbors[k]:
                triangles.append({neighbors[j], neighbors[k], meet[j][k]})

    # Endpoints are unordered here, so the two collision formulae lose a factor 2.
    paths = defaultdict(list)
    for mid, neighbors in enumerate(meet):
        for a, b in combinations(sorted(neighbors), 2):
            x, y = neighbors[a], neighbors[b]
            if x != y:
                paths[a, b].append((x, y))
    for records in paths.values():
        for (x, y), (v, w) in combinations(records, 2):
            if len({x, y, v, w}) == 4:
                return None

    points = sorted(adj)
    degree = {x: len(adj[x]) for x in points}
    layers = sorted(set(degree.values()))
    if exhaustive:
        subsets = ({x for i, x in enumerate(points) if mask >> i & 1}
                   for mask in range(1 << len(points)))
    else:
        subsets = [set(points)]
        for d in layers:
            subsets.extend([{x for x in points if degree[x] == d},
                            {x for x in points if degree[x] <= d}])
        rng = Random(1713)
        subsets.extend({x for x in points if rng.randrange(2)} for _ in range(5))

    checks = 0
    for u in subsets:
        t = [tri for tri in triangles if tri <= u]
        s = sum(degree[x] * (degree[x] - 1) for x in u)
        cap = max([2] + [degree[x] for x in u])
        assert 2 * len(t) <= s
        g = [sum(degree[x] - 1 for x in line & u) for line in lines]
        counts = [sum(x in u and y in u for x, y in rec) for rec in paths.values()]
        assert sum(g) == s
        assert 2 * sum(counts) == sum(v*v for v in g) - sum(
            degree[x] * (degree[x] - 1)**2 for x in u)
        assert sum(map(choose2, counts)) == sum(
            degree[x] - 2 for tri in t for x in tri)
        assert s*s <= m*m*(m-1) + (4*cap-7)*m*s
        checks += 1

    q = len(lines[0]) if lines else 2
    i_pairs = sum(choose2(d) for d in degree.values())
    bends = Counter()
    for x, incident in adj.items():
        for a, b in combinations(incident, 2):
            for y in lines[a] - {x}:
                for z in lines[b] - {x}:
                    bends[min(y, z), max(y, z)] += 1
    assert sum(bends.values()) == (q - 1)**2 * i_pairs
    assert sum(map(choose2, bends.values())) == 3 * (q - 2) * len(triangles)
    return checks, 2 * sum(map(len, paths.values())), m*(m-1) + 5*i_pairs


def half_star_spread():
    # F_11, nonsquare 2. Lexicographic split, one line per direction.
    slopes = list(product(range(11), repeat=2))[1:]
    return [{(x, (a*x+b) % 11, (c*x+d) % 11) for x in range(11)}
            for i, (a, c) in enumerate(slopes)
            for b, d in ([(0, 0)] if i < 60 else [(c, 2*a)])]


def main():
    for p, expected in [(2, 54), (3, 704)]:
        lines = list(map(set, LineSpace.build(p, 2).line_pts))
        n = checks = 0
        for mask in range(1 << len(lines)):
            result = audit([l for i, l in enumerate(lines) if mask >> i & 1], True)
            if result is not None:
                n += 1
                checks += result[0]
        assert n == expected
        print(f"F_{p}^2: {n} C4-free families, {checks} point subsets on supports")

    for p, dim in [(2, 3), (3, 3), (5, 3), (3, 4)]:
        space = LineSpace.build(p, dim)
        for seed in range(4):
            _, family = greedy_search(space, trials=1, seed=seed)
            assert audit([set(space.line_pts[i]) for i in family]) is not None
        print(f"F_{p}^{dim}: four greedy samples passed")

    _, actual, claimed = audit(half_star_spread())
    assert actual > claimed
    print(f"F_11^3: IV.3(2) fails, ordered paths {actual} > {claimed}")


if __name__ == "__main__":
    main()
