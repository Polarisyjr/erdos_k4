"""Exact checks in the group algebra of K*, before evaluating any characters."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations, product
from verify_b3_local import field
from verify_endpoint_projection import sample

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q, planted=False):
    K = range(q)
    add, mul = field(q)
    lines, dirs, _, plus, scale, neg = sample(q)
    sub = lambda a, b: add(a, neg[b])
    diff = lambda x, y: tuple(map(sub, x, y))
    inv = [0] + [next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    if planted:
        cycle = [(0,0,0,0), (1,0,0,0), (1,1,0,0), (0,0,1,0)]
        for x, y in zip(cycle, cycle[1:]+cycle[:1]):
            L = frozenset(plus(x, scale(t, diff(y, x))) for t in K)
            if L not in lines:
                lines.append(L)
    at = defaultdict(list)
    for i, L in enumerate(lines):
        for x in L:
            at[x].append(i)
    U = {x for x in at if planted or len(at[x]) <= 4}
    def normalize(v):
        s = next(x for x in v if x)
        return scale(inv[s], v), s

    def wedge(v, w):
        return normalize(tuple(sub(mul(v[i], w[j]), mul(v[j], w[i]))
                               for i, j in combinations(range(4), 2)))[0]

    rays = defaultdict(list)
    for p in U:
        for i, j in permutations(at[p], 2):
            for x, y in product(lines[i]-{p}, lines[j]-{p}):
                v, s = normalize(diff(y, x))
                rays[x, v].append((s, i, wedge(diff(p, x), v)))
    A, first, cross, rank3 = (Counter() for _ in range(4))
    for row in rays.values():
        for (s, i, H), (r, j, J) in product(row, repeat=2):
            t = mul(s, inv[r])
            A[t] += 1
            if i == j:
                assert H == J
                first[t] += 1
            elif H == J:
                cross[t] += 1
            else:
                rank3[t] += 1
    assert (rank3[1] > 0) == planted
    assert len({first[t] for t in range(2, q)}) == 1
    N = sum(map(len, rays.values()))
    assert N == (q-1)**2 * sum(len(at[x])*(len(at[x])-1) for x in U)
    assert A[1] >= N
    E, D = Counter(), 0
    for xi in dirs:
        level = {p: reduce(add, map(mul, xi, p)) for p in at}
        flat = {i for i, L in enumerate(lines) if len({level[p] for p in L}) == 1}
        h = {p: q*len(flat.intersection(at[p]))-len(at[p])+1 if p in U else 0
             for p in at}
        rows = defaultdict(Counter)
        for i, L in enumerate(lines):
            if i in flat:
                continue
            D += q*sum(h[p]**2 for p in L)-sum(h[p] for p in L)**2
            for x, p in permutations(L, 2):
                rows[x][sub(level[p], level[x])] += h[p]
        for row in rows.values():
            for (s, a), (r, b) in product(row.items(), repeat=2):
                E[mul(s, inv[r])] += a*b
    # Nontrivial transforms agree iff coefficient vectors differ by a constant.
    assert D == q**3*(first[1]-first[2])
    assert len({E[t]-q**3*A[t] for t in range(1, q)}) == 1
    assert len({E[t]-D*(t == 1)-q**3*(rank3[t]+cross[t]) for t in range(1, q)}) == 1
    print(f"GF({q}) planted={planted} lines={len(lines)} excluded={len(at)-len(U)} "
          f"paths={N} same-first(1,other)={first[1]},{first[2]} "
          f"rank3={[rank3[t] for t in range(1,q)]} exact transforms OK")


if __name__ == '__main__':
    for size in (3, 4, 5, 7):
        for positive in (False, True):
            check(size, positive)
