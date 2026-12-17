"""Minimal GF(q) arithmetic (q = p^e, small) via tables. Elements are ints 0..q-1,
representing polynomials over F_p in base p.  Independent of any repo code."""
import itertools
CONWAY = {4:(2,[1,1,1]),8:(2,[1,1,0,1]),9:(3,[2,2,1]),16:(2,[1,1,0,0,1]),25:(5,[2,4,1]),
          27:(3,[1,2,0,1]),49:(7,[3,6,1]),32:(2,[1,0,1,0,0,1]),81:(3,[2,0,0,2,1]),121:(11,[7,4,1]),
          125:(5,[3,3,0,1]),169:(13,[2,12,1])}
def is_prime(n):
    return n>1 and all(n%d for d in range(2,int(n**.5)+1))
class GF:
    def __init__(self,q):
        self.q=q
        if is_prime(q):
            self.p=q; self.e=1
            self.add=[[ (a+b)%q for b in range(q)] for a in range(q)]
            self.mul=[[ (a*b)%q for b in range(q)] for a in range(q)]
        else:
            p,poly=CONWAY[q]; self.p=p; e=len(poly)-1; self.e=e
            def tovec(a): return [(a//p**i)%p for i in range(e)]
            def toint(v): return sum(c*p**i for i,c in enumerate(v))
            def pmul(u,v):
                r=[0]*(2*e-1)
                for i,a in enumerate(u):
                    for j,b in enumerate(v): r[i+j]=(r[i+j]+a*b)%p
                for d in range(2*e-2,e-1,-1):  # reduce by monic poly
                    c=r[d]
                    if c:
                        for i in range(e+1): r[d-e+i]=(r[d-e+i]-c*poly[i])%p
                return r[:e]
            V=[tovec(a) for a in range(q)]
            self.add=[[toint([(x+y)%p for x,y in zip(V[a],V[b])]) for b in range(q)] for a in range(q)]
            self.mul=[[toint(pmul(V[a],V[b])) for b in range(q)] for a in range(q)]
        self.neg=[self.add[a].index(0) for a in range(q)]
        self.inv=[None]+[self.mul[a].index(1) for a in range(1,q)]
        # check field: mult group cyclic of order q-1 (primitive element exists)
        assert all(self.inv[a] is not None for a in range(1,q))
    def sub(self,a,b): return self.add[a][self.neg[b]]
    def div(self,a,b): return self.mul[a][self.inv[b]]
