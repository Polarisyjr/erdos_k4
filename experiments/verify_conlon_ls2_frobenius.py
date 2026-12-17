"""Independent check by direct enumeration of actual lifted points. q=p^2."""
from itertools import product
from collections import Counter


def verify(p):
    q=p*p
    nonsquare=next(i for i in range(2,p) if pow(i,(p-1)//2,p)!=1)
    def add(a,b):
        return (a%p+b%p)%p+p*((a//p+b//p)%p)
    def mul(a,b):
        x,y=a%p,a//p
        z,w=b%p,b//p
        return (x*z+nonsquare*y*w)%p+p*((x*w+y*z)%p)
    K=range(q)
    neg=[next(b for b in K if add(a,b)==0) for a in K]
    inv=[0]+[next(b for b in K if mul(a,b)==1) for a in range(1,q)]
    def sub(a,b):
        return add(a,neg[b])
    def frob(a):
        return (a%p)+p*((-(a//p))%p)
    for a in K:
        z=1
        for _ in range(p):
            z=mul(z,a)
        assert z==frob(a)
    def alpha(a,b,e):
        if not b or not e:
            return frob(a)
        s=sub(a,mul(mul(b,b),inv[e]))
        return add(mul(sub(1,mul(c,b)),frob(s)),mul(b,inv[frob(e)]))
    def max_collinear(values):
        return max(max(Counter(sub(values[a],mul(j,a)) for a in K).values()) for j in K)
    bad={sub(h,frob(mul(h,h))) for h in K}
    c=min(set(K)-bad)
    root=max_collinear([alpha(s,0,0) for s in K])
    assert root==p
    # For nonzero r the values differ by an affine map and a nonzero
    # scalar from r^(1-p); we also explicitly check every turn for q<=25.
    turn=max_collinear([0]+[mul(i,inv[frob(i)]) for i in range(1,q)])
    assert turn<=p
    seen=bytearray(q**4)
    count=0
    for s,u in product(K,range(1,q)):
        star=alpha(s,0,0)
        values=[None]*q
        values[s]=star
        for m in K:
            if m==s: continue
            b=mul(sub(s,m),u)
            e=neg[mul(b,u)]
            slope=alpha(m,b,e)
            values[m]=slope
            # Secondary line (x,mx+b,slope*x+d,bx+e) through the turn.
            d=mul(sub(star,slope),u)
            for x in K:
                if x==u: continue
                y=add(mul(m,x),b)
                z=add(mul(slope,x),d)
                w=add(mul(b,x),e)
                key=((x*q+y)*q+z)*q+w
                assert not seen[key],(q,x,y,z,w)
                seen[key]=1
                count+=1
        if q<=25:
            assert max_collinear(values)==turn
    assert count==q*(q-1)**3==sum(seen)
    print(f"GF({q}) i^2={nonsquare}; c={c%p}+{c//p}i; missing constants={q-len(bad)}; "
          f"max root/turn={root}/{turn}; independent={q*(q-1)**2}; distinct far points={count}; collisions=0")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("assertions required")
    for prime in (3,5,7):
        verify(prime)
