"""Exact finite checks for the rank-one cone and the two independent path labels."""
from collections import Counter
from itertools import product


def run(q):
    K=range(q)
    G=list(product(K,repeat=4))
    def rank(x):
        a,b,c,d=x
        return 2 if (a*d-b*c)%q else int(any(x))
    C=[x for x in G if rank(x)<2]
    assert len(C)==q**3+q*q-q
    def dot(a,b):
        return sum(u*v for u,v in zip(a,b))%q
    def add(a,b):
        return tuple((u+v)%q for u,v in zip(a,b))
    # A sum of phases over the cone is integral because the cone is invariant
    # under simultaneous nonzero scaling. Compute it by zero-fibre counts.
    expected=[len(C),q*q-q,-q]
    for xi in G:
        zeros=sum(dot(xi,x)==0 for x in C)
        assert q*zeros-len(C)==(q-1)*expected[rank(xi)]
    reps=Counter(add(a,b) for a in C for b in C)
    assert all(reps[x]==q*(q+1) for x in G if rank(x)==2)
    def color(x):
        a,b,c,d=x
        u,v=(a,b) if a or b else (c,d)
        return (v*pow(u,q-2,q))%q if u else q
    # For a fixed invertible matrix every ordered pair of distinct row colors occurs once.
    tested=0
    for D in ((1,0,0,1),(1,1,0,1),(0,1,1,0)):
        pairs=[]
        for H in C:
            J=tuple((u-v)%q for u,v in zip(D,H))
            if rank(J)==1:
                pairs.append((color(H),color(J)))
        assert len(set(pairs))==len(pairs)==q*(q+1)
        assert all(a!=b for a,b in pairs)
        tested+=1
    if q<=5:
        for h,j in product(range(q+1),repeat=2):
            if h==j: continue
            a=next(x for x in C if rank(x)==1 and color(x)==h)
            b=next(x for x in C if rank(x)==1 and color(x)==j)
            counts=Counter((dot(a,L),dot(b,L)) for L in G)
            assert len(counts)==q*q and set(counts.values())=={q*q}
    print(f'Q={q} cone={len(C)} Fourier values={expected} invertible targets={sum(rank(x)==2 for x in G)} '
          f'decompositions per target={q*(q+1)} direction tests={tested}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for p in (2,3,5,7):
        run(p)
