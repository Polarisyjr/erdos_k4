"""Verify the slice identities over integers. Spectral bounds use floats."""
from itertools import combinations, permutations
from functools import reduce

import numpy as np

from verify_b3_local import field
from verify_endpoint_projection import sample

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q, planted):
    add, mul = field(q)
    lines, normals, rng, plus, scale, neg = sample(q)
    F = {L for L in lines if rng.randrange(2)}
    T = set(lines)-F
    if planted:
        # One diagonal has a prescribed F path and a prescribed T path.
        cycle = [(0,0,0,0), (1,0,0,0), (1,1,0,0), (0,0,1,0)]
        for i,(x,y) in enumerate(zip(cycle,cycle[1:]+cycle[:1])):
            delta = plus(y, tuple(neg[t] for t in x))
            L = frozenset(plus(x,scale(s,delta)) for s in range(q))
            (F if i<2 else T).add(L)
            (T if i<2 else F).discard(L)
        # Avoid accidentally joining the two diagonal endpoints.
        for L in list(T|F):
            if cycle[0] in L and cycle[2] in L:
                F.discard(L)
                T.discard(L)
    assert not F&T
    points = sorted(set().union(*F,*T))
    idx = {p:i for i,p in enumerate(points)}
    n = len(points)
    F,T = [[np.array([idx[p] for p in L]) for L in group] for group in (F,T)]
    def adj(group):
        a = np.zeros((n,n), dtype=np.int64)
        for L in group:
            a[np.ix_(L,L)] += 1
        d = np.diag(a).copy()
        np.fill_diagonal(a,0)
        return a,d
    A,df = adj(F)
    R,d = adj(T)
    U = np.ones(n,dtype=np.int64) if planted else (df+d<=4).astype(np.int64)
    W = np.zeros_like(A)
    for L,M in permutations(F,2):
        inter = set(L).intersection(M)
        if inter:
            x, = inter
            W[np.ix_(L[L!=x], M[M!=x])] += 1
    W *= np.outer(U,U)
    assert np.array_equal(W,(A@A-(q-2)*A-(q-1)*np.diag(df))*np.outer(U,U))
    G = ((W>0)&(A+R==0)).astype(np.int64)
    delta = W-G
    hits = np.sum(G*(R@R))
    assert (hits>0)==planted
    e,Q = np.linalg.eigh(delta.astype(float))
    absolute = (Q*np.abs(e))@Q.T
    # Store q*Z, q*B and q^2*V for exact integer checks.
    pp = np.zeros((n,n),dtype=np.int64)
    bydir = {}
    for L in T:
        v = plus(points[L[0]],scale(neg[1],points[L[1]]))
        key = frozenset(scale(t,v) for t in range(1,q))
        bydir.setdefault(key,np.zeros(n,dtype=np.int64))[L]=1
    for row in bydir.values():
        pp += np.outer(U*row,U*row)
    all_B = []
    all_V = []
    all_Z = []
    tr = pair_tr = 0
    nuclear = 0.
    negative_pairs = 0
    for xi in normals:
        levels = np.array([reduce(add,map(mul,xi,x)) for x in points])
        M = np.eye(q,dtype=np.int64)[levels]
        Z = q*M-1
        dh = np.zeros(n,dtype=np.int64)
        for L in T:
            if np.all(levels[L]==levels[L[0]]):
                dh[L] += 1
        B = (U*(q*dh-d))[:,None]*M
        V = q*B - B.sum(axis=1,keepdims=True)
        assert np.array_equal(V,U[:,None]*(R@Z))
        all_B.append(B)
        all_Z.append(Z)
        all_V.append(V)
        tr += np.trace(V.T@G@V)
        nuclear += np.abs(np.linalg.eigvalsh((V.T@delta@V).astype(float))).sum()
        GB = B.T@G@B
        for h,k in combinations(range(q),2):
            v = B[:,h]-B[:,k]
            support = U*(M[:,h]+M[:,k])
            size = support.sum()
            pair_tr += GB[h,h]+GB[k,k]-2*GB[h,k]
            if size:
                f = v*size-v.sum()*support
                assert f.sum()==0 and not np.any(f*(1-support))
                j = np.flatnonzero(f)
                if len(j):
                    y = f[j]@G[np.ix_(j,j)]@f[j]
                    negative_pairs += int(y<0)
    Z = np.hstack(all_Z)
    V = np.hstack(all_V)
    sigma = V@V.T
    assert np.array_equal(Z@Z.T, q**5*np.eye(n,dtype=np.int64)-q)
    assert np.array_equal(sigma, (q**5*(R@R)-q*(q-1)**2*np.outer(d,d))*np.outer(U,U))
    B0 = np.hstack(all_B)
    correction = q**2*(B0@B0.T)-sigma
    assert np.array_equal(correction, q**5*pp-q*(q-1)*np.outer(U*d,U*d))
    assert tr == q**5*hits-q*(q-1)**2*(d@G@d)
    assert pair_tr*q == tr
    assert nuclear <= np.sum(absolute*sigma)+1e-5
    print(f"GF({q}) planted={planted} F={len(F)} T={len(T)} excluded={n-U.sum()} "
          f"closed={hits} trace*q^4={tr} centred_negative_pairs={negative_pairs} "
          f"nuclear_bound_OK mean_correction_OK exact_identities_OK")


if __name__ == '__main__':
    for q in (3,4,5,7):
        for planted in (False,True):
            check(q,planted)
