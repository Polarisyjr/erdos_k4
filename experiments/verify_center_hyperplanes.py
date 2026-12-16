"""Exhaust the third line in PG(4,q) for a fixed skew pair; check local fiber ranks."""
from itertools import product, combinations
from collections import Counter
from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check(q):
    add, mul = field(q)
    K = range(q)
    def projective(d):
        for i in range(d):
            for tail in product(K, repeat=d-i-1):
                yield (0,)*i+(1,)+tail
    def point(x, y, t):
        return tuple(add(a, mul(t,b)) for a, b in zip(x,y))
    def dot(x, y):
        z = 0
        for a, b in zip(x, y):
            z = add(z, mul(a,b))
        return z

    # The two skew lines have disjoint coordinate blocks 0,1 and 2,3.
    a = frozenset(x+(0,0,0) for x in projective(2))
    b = frozenset((0,0)+x+(0,) for x in projective(2))
    common = [frozenset([y]+[point(x,y,t) for t in K]) for x,y in product(a,b)]
    assert len(set(common)) == (q+1)**2
    degrees = Counter(x for line in common for x in line)
    hist = Counter()
    # RREF gives unique bases of all projective lines. For a third line c,
    # sum of degrees counts intersections, with q+1 copies if c is itself a transversal.
    seen = 0
    via = set(common)
    for i,j in combinations(range(5),2):
        free = [h for h in range(i+1,5) if h != j]
        for z in product(K, repeat=len(free)+4-j):
            x = [int(r==i) for r in range(5)]
            y = [int(r==j) for r in range(5)]
            for h,t in zip(free,z):
                x[h] = t
            y[j+1:] = z[len(free):]
            line = frozenset([tuple(y)]+[point(x,y,t) for t in K])
            assert len(line) == q+1
            seen += 1
            if line == a or line == b:
                continue
            count = sum(degrees[u] for u in line) - (q+1)*(line in via)
            if q == 3:
                assert count == sum(bool(c & line) and c != line for c in common)
            assert count <= 3*q+1
            hist[count] += 1
    assert seen == (q**5-1)*(q**4-1)//((q*q-1)*(q-1))
    assert max(hist) == 2*q+1
    # B diagonal of rank r. Count distinct restrictions by row reduction on the
    # normal coordinate, also when the hyperplane contains the entire radical.
    normals = list(projective(4))
    for r in range(1,5):
        for n in normals:
            j = n.index(1)
            basis = []
            for i in range(4):
                if j == i:
                    continue
                w = [int(k == i) for k in range(4)]
                w[j] = next(t for t in K if add(t,n[i]) == 0)
                assert dot(w,n) == 0
                basis.append(w)
            values = Counter(tuple(dot(w[:r],p) for w in basis) for p in product(K,repeat=r))
            rank = r-int(not any(n[r:]))
            assert len(values) == q**rank and set(values.values()) == {q**(r-rank)}
    print(f"GF({q}) lines={seen} common neighbors by third line={dict(sorted(hist.items()))} "
          f"restriction ranks checked={4*len(normals)}")


if __name__ == '__main__':
    for q in [3,4,5]:
        check(q)
