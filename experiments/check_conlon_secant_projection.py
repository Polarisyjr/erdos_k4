"""Exact symbolic checks and small kernel enumeration for the random projection lemma."""
from itertools import product, combinations_with_replacement
from collections import Counter
from math import prod
import sympy as sp


def symbolic():
    A,B,l,m,u,w=sp.symbols('A B l m u w')
    p=(1+u*l)/A
    c=(1+w*l)/A
    b=u*m-p*B
    d=w*m-c*B
    det=w*p-u*c
    inv=[(w-u)/det,(u*d-w*b)/det,(c-p)/det,(p*d-c*b)/det]
    assert all(sp.cancel(x-y)==0 for x,y in zip(inv,(A,B,l,m)))
    print('symbolic inverse A,B,l,m OK')
    # All Pluecker monomials on the affine chart, evaluated at the generic line.
    x,y,z,t=sp.symbols('x y z t')
    pl=[1,x,z,y,t,t*x-y*z]
    for k in range(1,5):
        basis=[]
        for idx in combinations_with_replacement(range(6),k):
            v=sp.Poly(prod(pl[i] for i in idx),x,y,z,t)
            assert v.total_degree()<=2*k
            basis.append(v.as_dict())
        keys=sorted(set().union(*basis))
        mat=sp.polys.matrices.DomainMatrix.from_list_sympy(len(basis),len(keys),
                    [[row.get(j,0) for j in keys] for row in basis])
        rank=mat.rank()
        assert rank==sp.binomial(k+5,5)-sp.binomial(k+3,5)
        print('Pluecker degree',k,'restriction rank',rank,'max affine degree',max(map(sum,keys)))


def kernels(q):
    # Count GL4(K) action on one nonrational point by its first two columns.
    m,n=next((m,n) for m,n in product(range(q),repeat=2)
             if all((x*x-n*x-m)%q for x in range(q)))
    def mul(z,t):
        a,b=z%q,z//q
        c,d=t%q,t//q
        return (a*c+m*b*d)%q+q*((b*c+a*d+n*b*d)%q)
    inv={a:next(b for b in range(q*q) if mul(a,b)==1) for a in range(1,q*q)}
    count=Counter()
    for v in product(range(q*q),repeat=4):
        r=next((x for x in v if x),0)
        if not r: continue
        pv=tuple(mul(x,inv[r]) for x in v)
        if all(x<q for x in pv): continue
        count[pv]+=1
    assert len(count)==sum(q**(2*i)-q**i for i in range(4))
    assert set(count.values())=={q*q-1}
    print('q',q,'nonrational kernels',len(count),'ordered column pairs per kernel',q*q-1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    symbolic()
    for p in (2,3,5):
        kernels(p)
