"""Check the conic closure and non-symmetric diagonal calculations."""
from itertools import product
from random import Random
from verify_b3_local import field


def check(q):
    add, mul = field(q)
    K = range(q)
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    inv = [0]+[next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    sub = lambda x, y: add(x, neg[y])
    div = lambda x, y: mul(x, inv[y])
    plus = lambda x, y: tuple(map(add, x, y))
    minus = lambda x, y: tuple(map(sub, x, y))
    scale = lambda t, x: tuple(mul(t, u) for u in x)
    rng = Random(331*q)
    rand = lambda: rng.randrange(q)
    rv = lambda: tuple(rand() for _ in range(4))
    a, c, h, e = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    zero = (0,)*4

    def dot(x, y):
        z = 0
        for u, v in zip(x, y):
            z = add(z, mul(u, v))
        return z

    def invert(rows):
        rows = [list(x+y) for x, y in zip(rows, (a, c, h, e))]
        for i in range(4):
            k = next((j for j in range(i, 4) if rows[j][i]), None)
            if k is None:
                return
            rows[i], rows[k] = rows[k], rows[i]
            rows[i] = list(scale(inv[rows[i][i]], rows[i]))
            for j in range(4):
                if j != i:
                    rows[j] = list(minus(rows[j], scale(rows[j][i], rows[i])))
        return [r[4:] for r in rows]

    count = closures = degenerate = exceptions = collisions = 0
    for _ in range(900):
        # e1,e2 lie on Q=0 and e3 is polar-orthogonal to both.
        A, C, m = [rng.randrange(1, q) for _ in range(3)]
        if add(A, C) == 0:
            continue
        u, v = rand(), rand()
        rows = [(0,A,neg[u],rand()), (C,0,neg[v],rand()),
                (u,v,neg[mul(m,add(A,C))],rand()), rv()]
        inverse = invert(rows)
        if not inverse or (A == C and add(u,u) == add(v,v) == 0):
            continue
        solve = lambda w: tuple(dot(row,w) for row in inverse)
        B = lambda x, y: dot(x, tuple(dot(row,y) for row in rows))
        conic = lambda j: (j,div(m,j),1,0)
        x, y = rng.sample(range(1,q),2)
        b, d = conic(x), conic(y)
        assert B(b,b) == B(d,d) == 0
        if not all(B(i,j) for i,j in ((b,c),(d,a),(c,b),(a,d))):
            continue
        count += 1
        ka, kc, kb, kd = rv()
        if count % 4 == 0:
            kb, kd = (add(dot(i,(ka,kc,0,0)),1) for i in (b,d))
        constant = div(x,B(b,c)) == div(div(m,y),B(d,a))
        hits = []
        for z in K:
            P = solve((ka,kc,z,0))
            t = div(sub(kb,B(b,P)),B(b,c))
            r = div(sub(kd,B(d,P)),B(d,a))
            T, R = plus(P,scale(t,c)), plus(P,scale(r,a))
            assert B(b,T) == kb and B(d,R) == kd
            # Independent test in the original four coordinates.
            Bline = {plus(T,scale(i,b)) for i in K}
            Dline = {plus(R,scale(j,d)) for j in K}
            meet = Bline & Dline
            assert bool(meet) == (mul(x,t) == mul(div(m,y),r))
            if not meet:
                continue
            P2, = meet
            assert len({P,P2,T,R}) == (4 if t else 1)
            t_back = div(sub(kc,B(c,P2)),B(c,b))
            r_back = div(sub(ka,B(a,P2)),B(a,d))
            assert plus(P2,scale(t_back,b)) == T
            assert plus(P2,scale(r_back,d)) == R
            assert sub(kb,B(b,P)) == mul(mul(div(m,y),r),add(A,div(v,x)))
            for j in K:
                shift = solve((0,0,0,j))
                assert B(b,shift) == B(d,shift) == 0
                assert plus(P2,shift) in {plus(plus(T,shift),scale(i,b)) for i in K}
            hits.append(t)
        if constant:
            assert len(hits) in (0,q)
            exceptions += 1
        else:
            assert len(hits) == 1
            closures += bool(hits[0])
            degenerate += not hits[0]

        # u1+v1=c1+d1 with B(s,u1)=B(s,c1) and all four null.
        # Enumerate all decompositions in W and compare pairs of them.
        s = plus(a,c)
        for j in range(1,q):
            w = conic(j)
            if not add(B(s,w),B(w,s)):
                continue
            c1 = scale(div(B(s,s),add(B(s,w),B(w,s))),w)
            d1 = minus(s,c1)
            assert B(d1,d1) == 0
            if B(s,c1) != B(s,a):
                continue
            assert B(d1,c) == B(c1,a) and B(c,d1) == B(a,c1)
            if not B(c1,a) or not B(a,c1):
                continue
            images = set()
            for i, j2 in product(K, repeat=2):
                P = solve((0,0,i,j2))
                t = div(B(c1,P),B(c1,a))
                P2 = plus(P,scale(t,minus(c1,a)))
                assert B(c1,P2) == B(d1,P2) == 0
                assert div(B(a,P2),B(a,c1)) == t
                assert minus(P,scale(t,a)) == minus(P2,scale(t,c1))
                assert plus(P,scale(t,c)) == plus(P2,scale(t,d1))
                images.add(P2)
            assert len(images) == q*q
            collisions += 1
    assert count == closures+degenerate+exceptions and closures and degenerate
    print(f"q={q}: regular={closures}, concurrent={degenerate}, "
          f"coefficient cancellations={exceptions}, diagonal bijections={collisions}")
    return collisions


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert sum(check(q) for q in (4,5,7,8,9,11)) > 0
