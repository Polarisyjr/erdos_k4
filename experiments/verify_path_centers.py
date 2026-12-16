"""Check the local secant count in the path center dichotomy."""
from itertools import product,combinations
from random import Random
from verify_b3_local import field

def check(q):
    add,mul=field(q)
    K=range(q)
    pg=[x for x in product(K,repeat=4) if next((a for a in x if a),0)==1]
    def perp(a,b):
        z=0
        for x,y in zip(a,b):
            z=add(z,mul(x,y))
        return z==0
    planes=[frozenset(x for x in pg if perp(x,y)) for y in pg]
    lines=list({x&y for x,y in combinations(planes,2)})
    stars={j:[p for p in planes if j<=p] for j in lines}
    rng=Random(318+q)
    trials=[set(rng.sample(pg,2*q)) for _ in range(5)]+[set(planes[0]),set(lines[0])]
    for D in trials:
        d=len(D)
        h=max(len(D&p) for p in planes)
        r={j:len(D&j) for j in lines if len(D&j)>=2}
        k={v:0 for v in pg}
        for j,n in r.items():
            for v in j:
                t=n-int(v in D)
                k[v]+=t*(t-1)
            total=sum(t*(t-1) for i,t in r.items() if i!=j and i&j)
            assert total==sum(s*(s-1)+2*n*s for s in [len((D&p)-j) for p in stars[j]])
            assert total<=2*h*d
        assert sum(k.values())==(q-1)*d*(d-1)
        for T in range(1,h+1):
            b=sum(sum((n-int(v in D))*(n-int(v in D)-1) for j,n in r.items() if n<=T and v in j)**2 for v in pg)
            assert b<=(q+1)*T*T*d*d+2*h*d**3
    print('q',q,'directions',len(pg),'secants',len(lines),'sets',len(trials),'ok')

if __name__=='__main__':
    assert __debug__
    for q in (3,4,5):
        check(q)
