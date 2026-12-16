"""Finite checks for conlon_bilinear_rank_two and transverse_centers §§3,5."""
from collections import Counter
from itertools import combinations, product
from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check(q):
    add, mul = field(q)
    k, nz = range(q), range(1, q)
    neg = [next(y for y in k if add(x, y) == 0) for x in k]
    inv = {x: next(y for y in nz if mul(x, y) == 1) for x in nz}
    def sub(a, b):
        return add(a, neg[b])
    def det(a, b):
        return sub(mul(a[0], b[1]), mul(a[1], b[0]))
    def step(g, h):
        return mul(g[0], h[0]), add(g[1], h[1])

    n = Counter((add(x, y), add(inv[x], inv[y])) for x, y in product(nz, repeat=2))
    assert n[0, 0] == q-1 and all(s and t and c <= 2 for (s, t), c in n.items() if (s, t) != (0, 0))
    edges = cycles = 0
    for lam in (1, 2):
        lines = {}
        for u, p in product(nz, k):
            lines[u, p] = set()
            for t in k:
                y = mul(u, add(t, p))
                z = add(mul(u, y), mul(lam, mul(u, u)))
                lines[u, p].add((t, y, z))
        steps = {(r, mul(lam, sub(r, inv[r]))) for r in nz if r != 1}
        for g, h in combinations(lines, 2):
            meet = lines[g] & lines[h]
            delta = mul(h[0], inv[g[0]]), sub(h[1], g[1])
            assert len(meet) == int(delta in steps)
            if meet:
                assert next(iter(meet))[1] == neg[mul(lam, add(g[0], h[0]))]
                edges += 1
        for s, t in product(steps, repeat=2):
            if s == t or step(s, t) == (1, 0):
                continue
            vs = [(1, 0), s, step(s, t), t]
            assert len({g[0] for g in vs}) == 4
            points = [lines[g] & lines[h] for g, h in zip(vs, vs[1:] + vs[:1])]
            assert all(len(p) == 1 for p in points) and len(set.union(*points)) == 4
            cycles += 1

    # Joint rank three: U=(x,y), T=(y,z), k=z. Joint rank four:
    # U=(x,y), T=(z,w), k=w. For both, L={x=y=0}.
    bad3 = bad4 = exceptional = 0
    planes = [(0,)*i + (1,) + b for i in range(4) for b in product(k, repeat=3-i)]
    for a, b, c, d in planes:
        bad3 += d == 0
        exceptional += c == 0 and d == 0
        m, ell = (neg[c], neg[d]), (a, b)
        D = det(m, ell)
        if not D or not c:
            bad4 += 1
            continue

        def lift(x, y):
            return mul(inv[D], sub(mul(b, x), mul(m[1], y))), mul(inv[D], sub(mul(m[0], y), mul(a, x)))
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        for x, y, z in basis:
            U, T = lift(x, y), lift(y, z)
            assert add(add(mul(a, U[0]), mul(b, U[1])), add(mul(c, T[0]), mul(d, T[1]))) == 0
            if z:
                assert T[1] != 0
            for i, j, h in basis:
                assert mul(D, det(U, lift(j, h))) == det((x, y), (j, h))
    assert bad3 == q*q+q+1 and bad4 == len(planes)-q*q*(q-1)
    assert exceptional == q+1
    print(f"GF({q:2}) pairs meeting={edges:5} commuting cycles={cycles:3} "
          f"energy={sum(c*c for c in n.values()):3} bad W={bad3},{bad4} W containing L={exceptional}")


if __name__ == '__main__':
    for size in [3, 4, 5, 7, 8, 9, 11, 13, 16]:
        check(size)
