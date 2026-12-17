"""Check exact endpoint loss, without assuming a formula for path multiplicities."""
from itertools import product, combinations, permutations
from collections import defaultdict, Counter
from random import Random


def line(a,b,p):
    return frozenset(tuple((x+t*(y-x))%p for x,y in zip(a,b)) for t in range(p))


def check(p,n,family):
    deg=Counter()
    link=defaultdict(dict)
    paths=defaultdict(list)
    hits=defaultdict(set)
    for i,L in enumerate(family):
        deg.update(L)
        for x,y in permutations(L,2):
            assert y not in link[x]
            link[x][y]=i
    for z,D in link.items():
        for x,y in permutations(D,2):
            i,j=D[x],D[y]
            if i!=j:
                paths[x,y].append((i,j))
                hits[x,j].add(z)
    if any(i!=a and j!=b for records in paths.values()
           for (i,j),(a,b) in combinations(records,2)):
        return False
    excess=sum(len(r)-1 for r in paths.values())
    assert excess==2*sum(p*(len(Z)-1)-len(Z) for Z in hits.values() if len(Z)>1)
    tri6=sum(len(r) for (x,y),r in paths.items() if y in link[x])
    assert tri6==sum(len(Z)*(len(Z)-1) for Z in hits.values())
    adjacent=sum(y in link[x] for x,y in paths)
    planes=defaultdict(set)
    for i,j in combinations(range(len(family)),2):
        L,M=family[i],family[j]
        if not L&M:
            continue
        z=next(iter(L&M))
        a,b=next(iter(L-{z})),next(iter(M-{z}))
        H=frozenset(tuple((x+s*(y-x)+t*(w-x))%p for x,y,w in zip(z,a,b))
                    for s,t in product(range(p),repeat=2))
        planes[H].add((i,j))
    penalty=0
    paircost=2*p*p-3*p+1
    # Scaled by p+1
    for H,pairs in planes.items():
        indices=[i for i,L in enumerate(family) if L<=H]
        val=max(Counter(x for i in indices for x in family[i]).values())
        if val==len(indices) or len(pairs)==len(indices)-1:
            penalty+=paircost*len(pairs)
        else:
            m=len(pairs)-val*(val-1)//2
            if m<2:
                penalty+=paircost*len(pairs)
            else:
                penalty+=paircost*len(pairs)-(p+1)*((2*p-3)*m*m+3*m-2*p)//2
    P=sum(d*(d-1) for d in deg.values())
    assert 2*penalty==paircost*P-(p+1)*(excess+adjacent)
    N=p**n
    zfree=N*(N-1)-len(family)*p*(p-1)-sum(y not in link[x] for x,y in paths)
    assert ((p-1)**2*(p+1)-paircost)*P+(p+1)*(len(family)*p*(p-1)+zfree)+2*penalty==(p+1)*N*(N-1)
    return True


def run():
    for p in [2,3,5,7,11]:
        count=0
        for k in range(2,p+2):
            star=[line((0,0),(1,j),p) for j in range(p)]+[line((0,0),(0,1),p)]
            for extra in (line((1,0),(1,1),p),line((0,1),(1,1),p)):
                assert check(p,2,star[:k]+[extra])
                count+=1
        print(f'GF({p}) pencil plus transversal cases={count}')
    p=3
    pts=list(product(range(p),repeat=2))
    lines=sorted({line(a,b,p) for a,b in combinations(pts,2)},key=lambda L:sorted(L))
    k=sum(check(p,2,F) for size in range(len(lines)+1) for F in combinations(lines,size))
    print(f'AG(2,3) all subsets={2**len(lines)} admissible={k}')
    rng=Random(1237)
    for p in [2,3,5,7]:
        pts=list(product(range(p),repeat=4))
        k=0
        for trial in range(12):
            F=[]
            for i in range(24):
                L=line(*rng.sample(pts,2),p)
                if L not in F and check(p,4,F+[L]):
                    F.append(L)
                    k+=1
        print(f'AG(4,{p}) greedy admissible prefixes={k}')


if __name__=='__main__':
    run()
