"""Check the closing-line count, character factorization and Fourier pairing."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from random import Random
from cmath import exp, pi
from verify_b3_local import field


def check(q):
    K = range(q)
    add, mul = field(q)
    neg = [next(y for y in K if not add(x, y)) for x in K]
    inv = [0]+[next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    diff = lambda a, b: add(a, neg[b])
    scale = lambda t, x: tuple(mul(t, a) for a in x)
    sub = lambda x, y: tuple(map(diff, x, y))
    def dot(x, y):
        z = 0
        for a, b in zip(x, y):
            z = add(z, mul(a, b))
        return z
    chi = [(-1)**(t % 2) if q == 4 else exp(2j*pi*t/q) for t in K]
    assert all(abs(chi[add(a,b)] - chi[a]*chi[b]) < 1e-9 for a,b in product(K, repeat=2))
    rng = Random(731+q)
    points = {}
    def pos(L, u):
        return tuple(map(add, scale(u, L[:3]), L[3:]))
    def insert(L):
        X = {(u, pos(L,u)) for u in K}
        for Y,Z in combinations(points.values(), 2):
            if not X&Y or not X&Z or X&Y == X&Z:
                continue
            if any(W != Y and W != Z and Y&W and Z&W and
                   len((X&Y)|(X&Z)|(Y&W)|(Z&W)) == 4 for W in points.values()):
                return
        points[L] = X
    O = (0,)*3
    for u in (0,1,2):
        for i in range(7):
            a = tuple(rng.choice(K) for _ in O)
            insert(a+scale(neg[u], a))
    at = defaultdict(set)
    for L, X in points.items():
        for x in X:
            at[x].add(L)
    group = []
    expected = 0
    for L in points:
        others = [at[u,pos(L,u)]-{L} for u in K]
        ds = list(map(len, others))
        expected += (q-2)*(q-3)*(sum(ds)**2-sum(d*d for d in ds))
        for u,v,w,t in permutations(K, 4):
            if others[v] and others[w]:
                group.append((u,t,list(others[v]),list(others[w])))
    mass = Counter()
    triangles = Counter()
    for u,t,left,right in group:
        for A,B in product(left,right):
            y,z = pos(A,u),pos(B,t)
            a = scale(inv[diff(u,t)], sub(y,z))
            x = a+sub(y,scale(u,a))
            assert pos(x,u)==y and pos(x,t)==z
            if x in points:
                assert x in (A,B)
                triangles[x] += 1
            else:
                mass[x] += 1
    assert sum(mass.values())+sum(triangles.values()) == expected > 0
    assert sum(mass.values())>0
    trip = sum(bool(X&Y and Y&Z and X&Z and not X&Y&Z) for X,Y,Z in combinations(points.values(),3))
    assert sum(triangles.values()) == 12*(q-3)*trip
    kept = sum(mass.values())
    total = 0j
    maximum = 0
    probes = {tuple(rng.choice(K) for _ in range(6)) for _ in range(20)}
    probes.update((O+O, (1,0,0)+O, O+(1,0,0)))
    for xi in product(K,repeat=6):
        F = sum(chi[dot(xi,x)] for x in points)/q**4
        g = sum(n*chi[dot(xi,x)] for x,n in mass.items())/kept
        total += F*g.conjugate()
        if any(xi):
            maximum = max(maximum,abs(g))
        if xi in probes:
            P,Q = xi[:3],xi[3:]
            h = 0j
            for u,t,left,right in group:
                a = scale(inv[diff(u,t)],sub(P,scale(t,Q)))
                b = scale(inv[diff(t,u)],sub(P,scale(u,Q)))
                h += sum(chi[dot(a,pos(A,u))] for A in left)*sum(chi[dot(b,pos(B,t))] for B in right)
            h -= sum(n*chi[dot(xi,x)] for x,n in triangles.items())
            assert abs(g-h/kept)<1e-9
    assert abs(total)<1e-9
    print(f'q={q} lines={len(points)} paths={expected} degenerate={sum(triangles.values())} closing_lines={len(mass)} '
          f'frequencies={q**6} factorization_checks={len(probes)} '
          f'pairing_error={abs(total):.2g} max_nonzero={maximum:.5g}')


if __name__ == '__main__':
    assert __debug__
    for q in (4,5):
        check(q)
