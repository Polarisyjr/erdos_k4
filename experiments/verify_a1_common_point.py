"""Check the arbitrary-normal closure line, including its projective endpoint."""
from itertools import permutations, combinations
from random import Random
from verify_b3_local import field


def check(q):
    add,mul=field(q)
    K=range(q)
    rng=Random(4109+q)
    rand=lambda: rng.randrange(q)
    neg=[next(y for y in K if not add(x,y)) for x in K]
    inv=[0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    sub=lambda a,b: add(a,neg[b])
    scale=lambda r,x: tuple(mul(r,v) for v in x)
    plus=lambda x,y: tuple(map(add,x,y))
    minus=lambda x,y: tuple(map(sub,x,y))
    zero=(0,)*4
    def dot(x,y):
        r=0
        for u,v in zip(x,y):
            r=add(r,mul(u,v))
        return r
    def rref(rows,n):
        rows=list(rows)
        piv=[]
        for j in range(n):
            i=len(piv)
            k=next((r for r in range(i,len(rows)) if rows[r][j]),None)
            if k is None:
                continue
            rows[i],rows[k]=rows[k],rows[i]
            rows[i]=scale(inv[rows[i][j]],rows[i])
            for h in range(len(rows)):
                if h!=i:
                    rows[h]=minus(rows[h],scale(rows[h][j],rows[i]))
            piv.append(j)
        return rows,piv
    def rank(rows):
        return len(rref(rows,len(rows[0]))[1])
    A=[(1,0,0,0),(0,1,0,0),(0,0,1,0),(neg[1],)*3+(0,)]
    orders=list(permutations(range(4)))
    counts=[0,0,0]
    tested=0
    for trial in range(500):
        u=rng.randrange(1,q)
        v=rng.choice([x for x in range(1,q) if add(u,x)])
        w=neg[add(u,v)]
        sym=[(0,u,v,w),(u,0,w,v),(v,w,0,u),(w,v,u,0)]
        F=[]
        for i in range(4):
            if trial%4==0:
                coeff=sym[i]
            else:
                x=rng.randrange(1,q)
                y=rng.choice([z for z in range(1,q) if add(x,z)])
                coeff=[x,y,neg[add(x,y)]]
                coeff.insert(i,0)
            F.append(tuple(coeff[:3])+(0 if trial%4==1 else rand(),))
        k=[rand() for _ in range(4)]
        if rank([r+(k[i],) for i,r in enumerate(F)])!=4:
            continue
        G=[[dot(f,a) for a in A] for f in F]
        assert all(bool(G[i][j])==(i!=j) for i in range(4) for j in range(4))
        full=rank(F)==4
        successes=[]
        for order in orders:
            V={}
            z=zero
            for i in order:
                V[i]=z
                z=plus(z,A[i])
            rows,piv=rref([f+(dot(f,V[i]),k[i]) for i,f in enumerate(F)],5)
            if len(piv)==4:
                successes.append((order,V,rows,piv))
        if not successes:
            counts[2]+=1
            assert not full
            for i,j,h in combinations(range(4),3):
                assert mul(G[i][j],mul(G[j][h],G[h][i]))==mul(G[j][i],mul(G[h][j],G[i][h]))
            continue
        if full:
            assert len(successes)==24
        counts[int(not full)]+=1
        order,V,rows,piv=rng.choice(successes)
        free=next(i for i in range(5) if i not in piv)
        solutions=[]
        for t in K:
            x=[0]*5
            x[free]=t
            for j,p in enumerate(piv):
                x[p]=sub(rows[j][5],mul(rows[j][free],t))
            s=x[4]
            Y={i:plus(x[:4],scale(s,V[i])) for i in order}
            assert all(dot(F[i],Y[i])==k[i] for i in order)
            assert len(set(Y.values()))==(4 if s else 1)
            solutions.append((s,Y))
        assert len(set(s for s,_ in solutions))==(q if full else 1)
        for j,a in enumerate(order):
            b,c=order[(j+1)%4],order[(j+2)%4]
            P=solutions[0][1][b]
            D=minus(solutions[1][1][b],P)
            assert rank([D,A[a]])==2
            assert all(Y[b]==plus(P,scale(t,D)) for t,(_,Y) in enumerate(solutions))
            assert all(dot(F[b],Y[b])==k[b] and
                       sub(dot(F[c],Y[b]),k[c])==neg[mul(s,G[c][b])] for s,Y in solutions)
            if full:
                assert dot(F[c],D)
                point=next(Y[b] for s,Y in solutions if not s)
                assert all(dot(f,point)==r for f,r in zip(F,k))
            else:
                assert not dot(F[c],D) and dot(F[c],P)!=k[c]
                assert all(not dot(f,D) for f in F)
            tested+=1
    assert all(counts)
    print(f'q={q}: finite, infinite, all orders fail={counts}, recovered endpoints={tested}')


if __name__=='__main__':
    assert __debug__
    for size in (4,5,7,8,9,11):
        check(size)
