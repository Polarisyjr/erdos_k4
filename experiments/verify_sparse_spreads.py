"""Pointwise check of the two-spread construction. No external packages."""
from collections import defaultdict
from itertools import product, combinations


def odd(q):
    D = next(i for i in range(2, q) if pow(i, (q - 1)//2, q) == q - 1)
    a = next(i for i in range(1, q) if all((s*s - D*i*i) % q != 1 for s in range(q)))
    inv = pow(a, -1, q)

    def label_a(v):
        x, y = v
        return 2*x % q, (x*x - D*y*y) % q

    def label_b(v):
        x, y = v
        r = y*inv % q
        return r, (x*x - 2*x*r - D*y*y) % q

    def point(v, t, color):
        x, y = v
        if color == 0:
            return (x*t + D*y*a) % q, (y*t + x*a) % q
        r = y*inv % q
        return (x*t - D*y*a) % q, (y*t + (2*r-x)*a) % q

    def incident(u, v):
        x, y = label_a(u)
        r, h = label_b(v)
        return (y - x*r - h) % q == 0

    return (D, a), label_a, label_b, point, incident


def even(q):
    mod = {4: 7, 8: 11, 16: 19, 32: 37}[q]

    def mul(x, y):
        r = 0
        while y:
            if y % 2:
                r ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= mod
        return r

    def sq(x):
        return mul(x, x)

    # a^2 = b*a + c
    b, c = next((b,c) for b,c in product(range(1,q), repeat=2)
                if {0,1}.isdisjoint({sq(s) ^ mul(s,b) ^ c for s in range(q)}))

    def label_a(v):
        x, y = v
        return mul(b,y), sq(x) ^ mul(x,mul(y,b)) ^ mul(c,sq(y))

    def label_b(v):
        x, y = v
        return y, label_a((x ^ y, y))[1] ^ sq(y)

    def point(v, t, color):
        x, y = v
        p0 = mul(x,t) ^ mul(c,y)
        p1 = x ^ mul(y,t ^ b)
        if color:
            p0 ^= mul(b,x ^ y)
            p1 ^= mul(b,y)
        return p0, p1

    def incident(u, v):
        x, y = label_a(u)
        r, h = label_b(v)
        return y ^ mul(x,r) ^ h == 0

    return (b, c), label_a, label_b, point, incident


def check(q):
    params, label_a, label_b, point, incident = (odd if q % 2 else even)(q)
    directions = list(product(range(q), repeat=2))
    graph = {v: set() for v in directions}
    for label in (label_a, label_b):
        groups = defaultdict(list)
        for v in directions:
            groups[label(v)].append(v)
        for vs in groups.values():
            assert len(vs) <= 2
            if len(vs) == 2:
                x, y = vs
                graph[x].add(y)
                graph[y].add(x)

    colors = {}
    for v in directions:
        if v in colors:
            continue
        colors[v] = 0
        queue = [v]
        while queue:
            u = queue.pop()
            for w in graph[u]:
                if w not in colors:
                    colors[w] = 1 - colors[u]
                    queue.append(w)
                assert colors[w] != colors[u]

    edges = {v: set() for v in directions}
    for t in range(q):
        points = defaultdict(list)
        for v in directions:
            points[point(v,t,colors[v])].append(v)
        for vs in points.values():
            assert len(vs) <= 2
            if len(vs) == 2:
                x, y = vs
                if colors[x]:
                    x, y = y, x
                assert colors[x] == 0 and colors[y] == 1 and incident(x,y)
                assert y not in edges[x]
                edges[x].add(y)
                edges[y].add(x)
    paths = set()
    assert not edges[(0,0)]
    for v in directions:
        assert v == (0,0) or abs(2*len(edges[v]) - (q+1)) <= 2
        for ends in combinations(sorted(edges[v]), 2):
            assert ends not in paths
            paths.add(ends)
    print(q, *params, sum(len(z) for z in edges.values())//2, len(paths)*2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    print('q params[0] params[1] I W_unique')
    for q in (4,5,7,8,11,13,16,17,19,23,29,31,32,37,41,43):
        check(q)
