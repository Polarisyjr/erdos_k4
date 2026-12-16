"""Check the special slices of conlon_b3_many_slices.md, sections 8 to 10.

All offsets and directions in each selected slice are included. No assertion
here verifies interpolation, descent, or an asymptotic incidence estimate.
"""
from collections import defaultdict
from itertools import product

from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q):
    k = range(q)
    add, mul = field(q)
    neg = [next(y for y in k if add(x, y) == 0) for x in k]
    inv = {x: next(y for y in k if mul(x, y) == 1) for x in k if x}

    def sub(x, y):
        return add(x, neg[y])

    def sq(x):
        return mul(x, x)

    def poly(coef, x):
        r = 0
        for a in reversed(coef):
            r = add(mul(r, x), a)
        return r

    two = add(1, 1)
    # Field elements are encoded as integers. 2 need not equal 1+1.
    p0, p1, p2, p3, alpha, beta = 1, 2, 1, 1, 2, 1
    s2 = mul(neg[p3], inv[alpha])
    f = (1, 2, 1)
    g = (2, 1)

    def cone_offset(a, b):
        return add(poly((p0, p1, p2, p3), a), mul(add(mul(alpha, a), beta), b))

    def split_offset(a, b):
        return add(poly(f, a), mul(poly(g, a), b))

    def verify_slice(split, s0, s1, c):
        if split:
            coeff = (mul(add(f[0], mul(g[0], s0)), inv[s1]),
                     mul(add(add(f[1], c), add(mul(s1, g[0]), mul(s0, g[1]))), inv[s1]),
                     mul(add(f[2], mul(s1, g[1])), inv[s1]))
        else:
            coeff = (add(p0, mul(beta, s0)), add(p1, add(mul(alpha, s0), mul(beta, s1))),
                     add(p2, add(mul(alpha, s1), mul(beta, s2))))
        # For each direction enumerate all the q lines by solving the original
        # four-dimensional tangent-plane equation at X=0, Y=d.
        points = defaultdict(list)
        for a, d in product(k, repeat=2):
            if split:
                b = poly((s0, s1), a)
                z0 = add(mul(s1, d), c)
                t0 = add(split_offset(a, b), add(mul(a, z0), mul(b, d)))
                z_local = mul(sub(t0, mul(s0, d)), inv[s1])
            else:
                b = poly((s0, s1, s2), a)
                z0 = add(cone_offset(a, b), mul(two, mul(a, d)))
                t0 = add(c, add(mul(s1, d), mul(s2, z0)))
                z_local = z0
            assert sub(z_local, mul(two, mul(a, d))) == poly(coeff, a)
            for x in k:
                y = add(mul(x, a), d)
                z = add(z0, mul(x, b if split else sq(a)))
                t = add(t0, mul(x, mul(a, b) if split else b))
                points[x, y, z, t].append((a, d))
        hits = set()
        for lines in points.values():
            for i, j in product(lines, repeat=2):
                if i != j:
                    assert (i, j) not in hits
                    hits.add((i, j))
        for a, d in product(k, repeat=2):
            j = add(d, mul(coeff[2], a))
            mate = sub(neg[coeff[1]], j)
            for other in k:
                if other != a:
                    e = sub(mate, mul(coeff[2], other))
                    assert ((a, d), (other, e)) in hits
        assert len(hits) == q * q * (q-1)
        return coeff[1] == 0

    for split in (False, True):
        # Check slices with vanishing linear term and enough others to exercise
        # all possible s0 and s1. For the cone c just translates T.
        exceptional = checked = 0
        for s0, s1, c in product(k, k, k):
            if split and not s1:
                continue
            if split:
                c_star = neg[add(f[1], add(mul(s1, g[0]), mul(s0, g[1])))]
                if c not in (c_star, add(c_star, 1)):
                    continue
            elif c != 0:
                continue
            exceptional += verify_slice(split, s0, s1, c)
            checked += 1
        assert exceptional == (q*(q-1) if split else q)

    # Cone, alpha=0. Check the height change on the full grid for every pair.
    grids = 0
    for a, b in product(k, repeat=2):
        if a == b:
            continue
        c = mul(sq(sub(a, b)), inv[beta])
        A = sub(sq(a), poly((p0, p1, p2, p3), a))  # P=(1,0,0), beta=1
        B = sub(sq(b), poly((p0, p1, p2, p3), b))
        for u, r in product(k, repeat=2):
            x, y, z = add(1, add(u, r)), add(mul(a, u), mul(b, r)), add(mul(sq(a), u), mul(sq(b), r))

            def slope(j):
                linear = sub(add(z, mul(sq(j), x)), mul(two, mul(j, y)))
                return sub(linear, poly((p0, p1, p2, p3), j))

            gauged = add(add(mul(A, u), mul(B, r)), mul(c, mul(u, r)))
            assert add(mul(slope(a), u), mul(B, r)) == gauged
            assert add(mul(slope(b), r), mul(A, u)) == gauged
        grids += 1
    # Section 10. Count common neighbors and test every non-original
    # infinity plane for the full model (before any C4-free selection).
    adj = {(a, u): {(b, sub(mul(a, b), u)) for b in k}
           for a, u in product(k, repeat=2)}
    for row, col in product(adj, repeat=2):
        expected = (q if row == col else int(row[0] != col[0]))
        assert len(adj[row] & adj[col]) == expected
    old = defaultdict(list)
    for a, u, x in product(k, repeat=3):
        b = add(u, sq(a))
        y = add(mul(a, x), b)
        z = sub(add(mul(sq(a), x), mul(two, mul(a, b))), mul(sq(a), a))
        old[x, y, z].append((a, u))
    assert max(map(len, old.values())) <= 3
    for lines in old.values():
        for i, j in product(lines, repeat=2):
            if i != j:
                assert j in adj[i]
    assert sum(len(lines)*(len(lines)-1) for lines in old.values()) == q*q*(q-1)
    normals = [(1, y, z) for y, z in product(k, repeat=2)]
    normals += [(0, 1, z) for z in k] + [(0, 0, 1)]
    for normal in normals:
        assert sum(poly(normal, a) == 0 for a in k) <= 2
        losses = [0]*q
        for (x, y, z), lines in old.items():
            index = add(add(mul(normal[0], x), mul(normal[1], y)), mul(normal[2], z))
            losses[index] += len(lines)*(len(lines)-1)//2
        assert max(losses) <= 3*q*q
    print(f"q={q}  cone={q*q}  split={2*q*(q-1)}  grids={grids}  infinity planes={q*len(normals)}  OK")


if __name__ == "__main__":
    for size in (3, 4, 5, 7, 8, 9):
        check(size)
