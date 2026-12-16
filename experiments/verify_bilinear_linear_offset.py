"""Finite tests for the conic Cayley graph and the four-linear-factor estimate."""
from itertools import product
from random import Random
import numpy as np
from verify_b3_local import field


def check(q):
    add, mul = field(q)
    K = range(q)
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    inv = [0]+[next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    sub = lambda x, y: add(x,neg[y])
    div = lambda x, y: mul(x,inv[y])
    plus = lambda x, y: tuple(map(add,x,y))
    scale = lambda a, x: tuple(mul(a,z) for z in x)
    bracket = lambda x, y: sub(mul(x[0],y[1]),mul(x[1],y[0]))
    dot = lambda a, b: add(add(mul(a[0],b[0]),mul(a[1],b[1])),mul(a[2],b[2]))
    cross = lambda a, b: tuple(sub(mul(a[i-2],b[i-1]),mul(a[i-1],b[i-2]))
                               for i in range(3))
    p1 = [(1,i) for i in K]+[(0,1)]
    proj = lambda x: (1,div(x[1],x[0])) if x[0] else (0,1)
    ver = lambda x: (mul(x[0],x[0]),mul(x[0],x[1]),mul(x[1],x[1]))
    # Choose a generator for multiplicative Fourier transforms.
    for g in range(1,q):
        powers = [1]
        for _ in range(q-2):
            powers.append(mul(powers[-1],g))
        if len(set(powers)) == q-1:
            break
    rng = Random(97*q)
    models = {}
    for _ in range(3000):
        a,b,c,d = [rng.randrange(q) for j in range(4)]
        if not sub(mul(a,d),mul(b,c)) or not add(a,d):
            continue
        L = lambda x: (add(mul(a,x[0]),mul(b,x[1])),add(mul(c,x[0]),mul(d,x[1])))
        fixed = sum(proj(L(x)) == x for x in p1)
        if fixed > 2:
            continue
        models.setdefault(fixed,(a,b,c,d))
    assert 0 in models and 2 in models
    count = cycles = char_checks = 0
    for fixed,(a,b,c,d) in sorted(models.items()):
        P = lambda x,y: bracket(L(x),y)
        sigma = {x:proj(L(x)) for x in p1}
        si = {v:k for k,v in sigma.items()}
        omega = [x for x in p1 if sigma[x] != x]
        base = omega[0]
        # Build the group action in projective coordinates.
        action = {}
        for i,j in p1:
            T = lambda x: plus(scale(i,x),scale(j,L(x)))
            if (0,0) in [T(x) for x in p1]:
                continue
            perm = {x:proj(T(x)) for x in omega}
            assert set(perm.values()) == set(omega)
            action[perm[base]] = perm
        assert set(action) == set(omega)
        for x,y in product(omega,repeat=2):
            assert action[x][y] == action[y][x]
            assert (not P(x,y)) == (y == sigma[x])
        # Construct each affine line using omega(a_x,X,.)=u B(a_x,.).
        pts, labels = {}, {}
        for x in omega:
            def functional(y):
                return mul(bracket(x,y),P(x,y))
            p, r0 = functional((1,0)),functional((0,1))
            f = p,sub(sub(functional((1,1)),p),r0),r0
            assert all(dot(f,ver(y)) == functional(y) for y in p1)
            rep = next(X for X in product(K,repeat=3) if cross(ver(x),X) == f)
            for u in powers:
                labels[x,u] = {plus(scale(u,rep),scale(t,ver(x))) for t in K}
                for Y in labels[x,u]:
                    pts.setdefault(Y,set()).add((x,u))
        assert all(len(through) <= 2 for through in pts.values())
        steps = [(y,div(P(base,y),P(y,base))) for y in omega
                 if base != y and P(base,y) and P(y,base)]
        assert len(steps) == len(omega)-3
        for (x,u), line in labels.items():
            actual = set().union(*(pts[Y] for Y in line))-{(x,u)}
            predicted = {(action[x][t],mul(u,h)) for t,h in steps}
            assert actual == predicted
            count += len(actual)
        for (x,u),(y,v) in product(steps,repeat=2):
            z = action[x][y]
            if len({base,x,y,z}) != 4:
                continue
            ring = [(base,1),(x,u),(z,mul(u,v)),(y,v)]
            meet = [labels[ring[j-1]] & labels[ring[j]] for j in range(4)]
            assert all(len(p)==1 for p in meet) and len(set.union(*meet)) == 4
            cycles += 1
        lambdas = []
        for y in omega:
            A,B,C,D = sigma[base],si[y],si[base],sigma[y]
            if len({A,B,C,D}) < 4:
                continue
            lm = div(mul(bracket(D,A),bracket(B,C)),mul(bracket(D,C),bracket(B,A)))
            assert lm not in (0,1)
            lambdas.append((y,lm))
        assert all(sum(b0==l for _,b0 in lambdas)<=2 for l in K)
        for k in range(1,q-1):
            chi = {x:np.exp(2j*np.pi*k*j/(q-1)) for j,x in enumerate(powers)}
            chi[0] = 0j
            S = [sum(chi[mul(t,sub(t,1))]*chi[sub(t,l)].conjugate()
                     for t in K) for l in K]
            rhs = q*(q-2)-abs(sum(chi[mul(t,sub(t,1))] for t in K))**2
            assert abs(sum(abs(z)**2 for z in S)-rhs) < 1e-6
            # Include the diagonal and fixed directions, removing O(1)
            # truncation errors in the change of coordinates.
            for y,lm in lambdas:
                inner = sum(chi[div(mul(P(base,z),P(z,y)),mul(P(z,base),P(y,z)))]
                            for z in p1)
                assert abs(abs(inner)-abs(S[lm])) < 1e-6
                char_checks += 1
    print(f"q={q}: fixed point types={sorted(models)}, oriented edges={count}, "
          f"parallelograms at identity={cycles}, character identities={char_checks}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for q in (4,5,7,8,9,11,13,16):
        check(q)
