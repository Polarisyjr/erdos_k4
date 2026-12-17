"""Sample repeated projected line differences. Check the geometry before any graph pruning."""
from collections import Counter, defaultdict
from itertools import combinations, product
from random import Random


def run(q):
    rng=Random(20261217+q)
    E=range(q*q)
    m,n=next((a,b) for a,b in product(range(q),repeat=2)
             if all((t*t-b*t-a)%q for t in range(q)))
    def add(a,b):
        return (a%q+b%q)%q+q*((a//q+b//q)%q)
    def mul(a,b):
        i,j,k,l=a%q,a//q,b%q,b//q
        return (i*k+j*l*m)%q+q*((i*l+k*j+j*l*n)%q)
    neg=[next(b for b in E if add(a,b)==0) for a in E]
    inv=[0]+[next(b for b in E if mul(a,b)==1) for a in list(E)[1:]]
    bar=[(a%q+n*(a//q))%q+q*((-1*(a//q))%q) for a in E]
    def sub(a,b):
        return add(a,neg[b])
    def div(a,b):
        assert b
        return mul(a,inv[b])
    def norm(a):
        return mul(a,bar[a])
    def diff(a,b):
        return tuple(sub(u,v) for u,v in zip(a,b))
    def rank(vectors):
        rows={}
        for vec in vectors:
            for i,row in sorted(rows.items()):
                vec=tuple(sub(x,mul(y,vec[i])) for x,y in zip(vec,row))
            if any(vec):
                j=next(i for i,x in enumerate(vec) if x)
                rows[j]=tuple(div(x,vec[j]) for x in vec)
        return len(rows)
    def vec(x,y):
        return x%q,x//q,y%q,y//q
    def project(b,v):
        x,y=b[0]+q*b[1],b[2]+q*b[3]
        l,h=v[0]+q*v[1],v[2]+q*v[3]
        t=bar[x]
        U=tuple(div(a,bar[l]) for a in v)
        B=tuple(sub(a,mul(t,u)) for a,u in zip(b,U))
        def other(x0,y0):
            a=div(y0,bar[l])
            return a,sub(x0,mul(t,a))
        label=other(bar[y],bar[h])+other(y,h)
        return label,U,B
    # Test all ordered differences of direction representatives for a fixed plane.
    unit=[z for z in E if norm(z)==1]
    assert len(unit)==q+1
    cnt=Counter(sub(a,b) for a,b in product(unit,unit) if a!=b)
    assert max(cnt.values())<=2
    for A,B in product(E,E):
        if not A*B or norm(A)==norm(B): continue
        reps=[1]+list(range(q,2*q))
        for i,j in combinations(reps,2):
            labels=[project((0,)*4,vec(l,add(mul(A,l),mul(B,bar[l]))))[0] for l in (i,j)]
            dp,_,dc,_=diff(*labels)
            assert dp==mul(bar[B],sub(div(i,bar[i]),div(j,bar[j])))
            assert div(dc,dp)==div(A,bar[B])
    data=[]
    seen=set()
    for l,h in product([1]+list(range(q,2*q)),list(E)[1:]):
        v=vec(l,h)
        for x,y in product(E,E):
            if (x,y) in seen: continue
            seen.update((add(x,mul(t,l)),add(y,mul(t,h))) for t in range(q))
            b=vec(x,y)
            data.append((b,v,*project(b,v)))
        seen.clear()
    rng.shuffle(data)
    data=data[:min(len(data),530)]
    buckets=defaultdict(list)
    for i,(b,v,L,U,B) in enumerate(data):
        for j,(c,w,M,V,C) in enumerate(data):
            if i==j: continue
            r=rank((v,w,diff(b,c)))
            kind='parallel' if v==w else 'skew' if r==3 else 'meet'
            buckets[(kind,diff(L,M))].append((i,j))
    counts=Counter()
    checked=0
    for (kind,label),lst in buckets.items():
        if kind=='meet': continue
        for (i,j),(k,l) in combinations(lst[:7],2):
            four=[data[u] for u in (i,j,k,l)]
            b,v,Y,U,B=zip(*four)
            def alt(U):
                return diff(diff(U[0],U[1]),diff(U[2],U[3]))
            du,db=alt(U),alt(B)
            for D in (du,db):
                assert D[2:]==(0,0) and add(D[0],mul(bar[q],D[1]))==0
            r=rank(v)
            if not any(du):
                if r==3:
                    assert len({div(u[0]+q*u[1],bar[u[0]+q*u[1]]) for u in v})==1
                assert r<=3
            elif kind=='skew':
                assert r>=3
                pos=next(t for t,z in enumerate(du) if z)
                t=div(neg[db[pos]],du[pos])
                Z=[tuple(add(a,mul(t,h)) for a,h in zip(s,w)) for s,w in zip(B,U)]
                assert not any(alt(Z))
                assert rank([diff(Z[i],Z[0]) for i in (1,2,3)]) in (1,2)
                if r==4:
                    assert all(a<q for row in Z for a in row)
            if kind=='parallel':
                assert not any(du)
                if not any(db):
                    assert rank((v[0],v[2],alt(b)))==r
            if not any(du) and not any(db):
                assert rank((*v,alt(b)))==r
            counts[(kind,r,int(any(du)),int(any(db)))]+=1
            checked+=1
    print(f'q={q} lines={len(data)} repeated differences checked={checked} max unit-difference multiplicity={max(cnt.values())}')
    print('  (type, rank, U_nonzero, B_nonzero)',dict(sorted(counts.items())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for p in (2,3,5):
        run(p)
