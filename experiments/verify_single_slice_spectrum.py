"""Incidence counts and matrix identities for the single-slice argument."""
from collections import defaultdict
from functools import reduce
from itertools import combinations, permutations

import numpy as np
from verify_b3_local import field
from verify_endpoint_projection import sample

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q, pencil=False):
    add, mul = field(q)
    lines, normals, rng, plus, scale, neg = sample(q)
    if pencil:
        # q distinct first lines through a common endpoint on one of two
        # parallel terminal lines. Every first line meets both terminal lines.
        F = [frozenset((t,mul(t,s),0,0) for t in range(q)) for s in range(q)]
        T = [frozenset((u,t,0,0) for t in range(q)) for u in (0,1)]
    else:
        F = [L for L in lines if rng.randrange(2)]
        T = [L for L in lines if L not in F]
    points = sorted(set().union(*F,*T))
    n = len(points)
    ids = {p:i for i,p in enumerate(points)}
    bydir = defaultdict(list)
    for L in T:
        p,r = list(L)[:2]
        a = plus(p,scale(neg[1],r))
        bydir[frozenset(scale(t,a) for t in range(q))].append(L)
    def incidence(group):
        M = np.zeros((n,len(group)),dtype=np.int64)
        for col,L in enumerate(group):
            M[[ids[x] for x in L],col] = 1
        return M
    NF,NT = incidence(F),incidence(T)
    df,dt = NF.sum(axis=1),NT.sum(axis=1)
    good = np.ones(n,dtype=bool) if pencil else (df+dt<=5)
    directions = np.stack([incidence(group).sum(axis=1) for group in bydir.values()],axis=1)
    C = (NF*good[:,None]).T@directions
    triples = int(np.sum(C*(C-1)))
    parallel_budget = sum(len(g)*(len(g)-1) for g in bydir.values())
    all_inc = df@dt
    assert triples <= parallel_budget+2*all_inc
    direct = 0
    for group in bydir.values():
        for l,m in permutations(group,2):
            direct += sum(any(good[ids[p]] for p in J&l) and
                          any(good[ids[p]] for p in J&m) for J in F)
    assert triples==direct
    if pencil:
        assert parallel_budget==2 and triples==2*q
    A = NF@NF.T-np.diag(df)
    R = NT@NT.T-np.diag(dt)
    W = (A@A-(q-2)*A-(q-1)*np.diag(df))*np.outer(good,good)
    G = ((W>0)&(A+R==0)).astype(float)
    assert np.sum(G*(R@R))==0
    k0 = 1+max(df[good])/q
    assert np.linalg.eigvalsh(W)[0]>=-k0*q*q-1e-8
    m = int(np.sqrt(q))
    raw = np.column_stack([np.ones(n)]+[np.array([rng.random() for _ in points])
                                         for _ in range(m-1)])
    Z = np.linalg.qr(raw*good[:,None])[0]
    lam,Q = np.linalg.eigh(G)
    D = (Q*np.maximum(0,-k0*q*q-lam))@Q.T
    L0 = G+D+(k0+1)*q*q*np.eye(n)
    L = L0+q**5.25*Z@Z.T
    vals,U = np.linalg.eigh(L)
    P = U[:,vals>q**3.7]
    Q = np.eye(n)-P@P.T
    low = Q@L@Q
    assert (np.linalg.eigvalsh(low-L0)>1e-7).sum()<=m
    grams = np.zeros((n,n),dtype=np.int64)
    proj_sum = 0.
    orth_sum = 0.
    tested = negative = 0
    for xi in normals:
        levels = np.array([reduce(add,map(mul,xi,x)) for x in points])
        directions_in_slice = np.array([len({levels[ids[p]] for p in J})==1 for J in T])
        b = (NT@directions_in_slice - dt/q)*good
        for t in range(q):
            mask = levels==t
            s = mask.astype(np.int64)*q-1
            grams += np.outer(s,s)
            proj_sum += np.sum((s[:,None]*P)*(L@(s[:,None]*P)))
            B = Z[mask].T@Z[mask]
            orth_sum += np.linalg.norm(q*B-np.eye(m))**2
            x = b*mask
            y = x-q*mask*(P@(P.T@x))
            err = s*(P@(P.T@x))
            assert np.allclose(y,Q@x-err)
            assert err@L@err <= np.linalg.norm(P.T@x)**2*np.sum(
                (s[:,None]*P)*(L@(s[:,None]*P)))+1e-7
            if np.linalg.eigvalsh(B)[0] < .5/q:
                continue
            u = mask*(Z@np.linalg.solve(B,Z.T@y))
            f = y-u
            assert np.allclose(Z.T@f,0) and np.allclose(f[~(mask&good)],0)
            assert u@u <= 2*q*np.linalg.norm(Z.T@y)**2+1e-8
            tested += 1
            negative += int(f@G@f < -1e-8)
    assert np.array_equal(grams,q**5*np.eye(n,dtype=np.int64)-q)
    expected = np.sum(P*((q**5*np.diag(np.diag(L))-q*L)@P))
    assert np.isclose(proj_sum,expected)
    assert np.isclose(orth_sum,q**5*np.sum(np.sum(Z*Z,axis=1)**2)-q*m)
    print(f"GF({q}) pencil={pencil} triples={triples} parallel_budget={parallel_budget} "
          f"slices_checked={tested} negative={negative} identities_OK")


if __name__=='__main__':
    for q in (3,4,5,7):
        check(q,True)
        check(q)
