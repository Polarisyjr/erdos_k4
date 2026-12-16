"""Compute the quotient variance both by rank and by actual time charts."""
from collections import Counter, defaultdict
from itertools import product,combinations
from random import Random
from verify_b3_local import field


def test(q):
    K=range(q)
    add,mul=field(q) if q!=2 else (int.__xor__, int.__and__)
    neg=[next(y for y in K if not add(x,y)) for x in K]
    inv=[0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    scale=lambda c,x: tuple(mul(c,u) for u in x)
    plus=lambda x,y: tuple(map(add,x,y))
    minus=lambda x,y: plus(x,scale(neg[1],y))
    def dot(l,x):
        z=0
        for u,v in zip(l,x):
            z=add(z,mul(u,v))
        return z
    def first(x):
        return next((v for v in x if v),0)
    norm=lambda x: scale(inv[first(x)],x)
    dirs=[v for v in product(K,repeat=4) if first(v)==1]
    rng=Random(813+q)
    O=(0,)*4
    lines=[]
    # A star with extra random lines, accepting only true-cycle-free additions.
    def insert(P,a):
        L={plus(P,scale(i,a)) for i in K}
        if any(L==X for X,_,_ in lines):
            return
        for (X,_,_),(Y,_,_) in combinations(lines,2):
            if not L&X or not L&Y or L&X==L&Y:
                continue
            for Z,_,_ in lines:
                if Z!=X and Z!=Y and X&Z and Y&Z and len((L&X)|(L&Y)|(X&Z)|(Y&Z))==4:
                    return
        lines.append((L,P,a))
    for a in rng.sample(dirs,10):
        insert(O,a)
    for _ in range(22):
        insert(tuple(rng.choice(K) for _ in O),rng.choice(dirs))
    records=defaultdict(list)
    for (X,_,a),(Y,_,b) in combinations(lines,2):
        if X&Y:
            P=next(iter(X&Y))
            for u,w in ((a,b),(b,a)):
                for t in range(1,q):
                    v=minus(scale(t,w),u)
                    records[norm(v)].append((scale(inv[first(v)],u),P))
    sums=Counter()
    charts=0
    for v,B in records.items():
        j=v.index(1)
        bar=lambda x: minus(x,scale(x[j],v))
        ranks=Counter()
        for (a,x),(b,y) in product(B,repeat=2):
            A,Z=bar(minus(a,b)),bar(minus(x,y))
            if A==Z==O:
                ranks[0]+=1
            elif A==O or Z==O or norm(A)==norm(Z):
                ranks[1]+=1
            else:
                ranks[2]+=1
        sums.update(ranks)
        left=0
        for l in dirs:
            if dot(l,v):
                continue
            R=Counter((dot(l,a),dot(l,P)) for a,P in B)
            left+=sum(z*z for z in R.values())
            direct=Counter()
            table={}
            for _,P,a in lines:
                if dot(l,a):
                    u=scale(inv[dot(l,a)],a)
                    table[u,minus(P,scale(dot(l,P),u))]=1
            for u,x in table:
                for g in range(1,q):
                    diff=scale(inv[g],v)
                    for t in K:
                        if (plus(u,diff),minus(x,scale(t,diff))) in table:
                            direct[g,t]+=1
            assert direct==Counter({k:w for k,w in R.items() if k[0]})
            charts+=1
        assert left==len(B)**2+q*ranks[1]+(q*q+q)*ranks[0]
    assert all(sums[i] for i in range(3))
    print(f'q={q}, lines={len(lines)}, charts with direction={charts}, rank counts={[sums[i] for i in range(3)]}')


if __name__=='__main__':
    assert __debug__
    for q in (2,3,4):
        test(q)
