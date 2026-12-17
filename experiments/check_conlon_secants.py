"""Test the two parent labels using sets of actual affine points, including char 2."""
from itertools import combinations, product
from collections import Counter
from random import Random


def test(q):
    # E = F_q[i], i^2 = m + n i, for prime q.
    m,n=next((m,n) for m,n in product(range(q),repeat=2)
             if all((x*x-n*x-m)%q for x in range(q)))
    E=range(q*q)
    def sub(u,v):
        return (u%q-v%q)%q+q*((u//q-v//q)%q)
    def add(u,v):
        return sub(u,sub(0,v))
    def mul(u,v):
        a,b,c,d=u%q,u//q,v%q,v//q
        return (a*c+b*d*m)%q+q*((a*d+b*c+n*b*d)%q)
    inv=[0]+[next(y for y in E if mul(x,y)==1) for x in list(E)[1:]]
    bar=[(x%q+n*(x//q))%q+q*((-(x//q))%q) for x in E]
    def div(u,v):
        assert v
        return mul(u,inv[v])
    def norm(u):
        return mul(u,bar[u])
    def affine(a,b,x):
        return add(mul(a,x),b)
    def make(x,y,l,h):
        a=div(h,l)
        c=div(h,bar[l])
        b=sub(y,mul(a,x))
        d=sub(y,mul(c,bar[x]))
        P=(bar[a],bar[b])
        F=(c,d)
        L=frozenset((affine(l,x,t),affine(h,y,t)) for t in range(q))
        actual=frozenset((z,affine(a,b,z)) for z in E if affine(a,b,z)==affine(c,d,bar[z]))
        assert L==actual
        return P,F,L,div(c,a),div(c,bar[a])
    lines={}
    for l,h in product([1]+[i+q for i in range(q)],range(1,q*q)):
        seen=set()
        for x,y in product(E,repeat=2):
            if (x,y) in seen:
                continue
            row=make(x,y,l,h)
            seen.update(row[2])
            lines[row[:2]]=row
    assert len(lines)==(q+1)*(q*q-1)*q**3
    def edge(R,S):
        (p,b),(c,d),L,u,r=R
        (w,f),(g,h),M,v,t=S
        if R[0]==S[0] or R[1]==S[1]:
            return None
        good=False
        if p!=w:
            s=div(sub(c,g),sub(p,w))
            assert (norm(s)!=1)==(u!=v and r!=t)
            good=norm(s)!=1 and sub(d,h)==mul(s,sub(b,f))
        assert good==bool((u!=v and r!=t) and L&M)
        if good:
            x=bar[div(sub(f,b),sub(p,w))]
            assert next(iter(L&M))[0]==x
            return x
        return None
    rows=list(lines.values())
    Random(q).shuffle(rows)
    sample=rows if q<=3 else rows[:1150]
    edges=sum(edge(R,S) is not None for R,S in combinations(sample,2))
    kept=[]
    A,B=set(),set()
    for R in rows:
        if R[0] in A or R[1] in B: continue
        A.add(R[0])
        B.add(R[1])
        kept.append(R)
    graph=[{} for _ in kept]
    for i,j in combinations(range(len(kept)),2):
        x=edge(kept[i],kept[j])
        if x is not None:
            graph[i][j]=graph[j][i]=x
    counts=Counter()
    for i,j in combinations(range(len(kept)),2):
        for k,l in combinations(graph[i].keys() & graph[j].keys(),2):
            xs=(graph[i][k],graph[j][k],graph[j][l],graph[i][l])
            good=all(xs[m]!=xs[m-1] for m in range(4))
            verts=[next(iter(kept[u][2]&kept[v][2])) for u,v in ((i,k),(k,j),(j,l),(l,i))]
            assert good==(len(set(verts))==4)
            counts[good]+=1
    assert all(c%2==0 for c in counts.values())
    print(f'q={q} transverse={len(rows)} pairs={len(sample)*(len(sample)-1)//2} '
          f'good_edges={edges} matching={len(kept)} '
          f'proper_cycles={counts[True]//2} degenerate_cycles={counts[False]//2}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for q in (2,3,5,7):
        test(q)
