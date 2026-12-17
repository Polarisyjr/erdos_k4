"""Symbolic and finite-field checks for the generic walk and route C notes."""
from collections import defaultdict
from itertools import combinations, product
import sympy as sp
from verify_conlon_ab_review import (u,r,s,v,t,A,B,C,D,E,F,H,rule,psi,check)


def zero_mod_two(expr):
    a = sp.cancel(expr).as_numer_denom()[0].expand()
    assert all(int(c)%2 == 0 for c in sp.Poly(a, *a.free_symbols).coeffs()) if a else True


def symbolic():
    T, h, p, l, n, m, M, g, sig, tau, s1, s2 = sp.symbols("T h p l n m M g sig tau s1 s2")
    G = sp.cancel(u*v*(r*u-t*v)*rule(u,r,s,v,t))
    G0 = sp.cancel(G.subs(t,r*T)/r**2)
    check(G0.subs(T,u/v)+(u/v)*(u-v)**2*(A/u+A/v-B+D*v))
    P = lambda x: psi(x).subs({E:0,D:0})
    zero_mod_two(G0.subs({E:0,D:0,H:0})-u*P(v)*T**2-v*P(u)
                 -(u+v)*(A+C*u*v+F*u**2*v**2)*T)
    zero_mod_two((sp.diff(h*P(u)*P(h/u),u)
                  - h*B*(1+h/u**2)*F*h*(u+h/u)**2).subs(A,C*h+F*h**2))
    eq = sp.Matrix([m*h-l,M-m,M*p*h-n*g,sig-s1-m,tau-sig-m,tau-s2-M])
    solution = {m:s2-s1,M:s2-s1,h:l/(s2-s1),g:p*l/n,sig:s2,tau:2*s2-s1}
    for f in eq:
        check(f.subs(solution))
    print("Quadratic identities OK. Reduced five-walk determinant:",
          sp.factor(eq.jacobian([m,M,h,g,sig,tau]).det()))
    assert sp.factor(eq.jacobian([m,M,h,g,sig,tau]).det()) in [m*n,-m*n]


def high_degree():
    z,k,L,d,H0,g0,ell = sp.symbols("z k L d H0 g0 ell")
    delta=L*d*(1-k)**2/(k*(1-d*k))
    m=s-L
    m1=s+delta-d*L/k
    check(m1-(s-L+L*(1-d)**2/(1-d*k)))
    def divided(a,b,j):
        return sum(a**i*b**(j-1-i) for i in range(j))
    for j in range(1,8):
        e=(divided(s,m,j)-divided(s+delta,m1,j)/k
           -(1-1/k)*divided(s,s+delta,j))
        check(e.subs(L,0))
        check(sp.diff(e,L).subs(L,0)+sp.binomial(j,2)*s**(j-2)*(k-d)*(1-d)/(k*(1-d*k)))
        check(e.subs(d,0)-divided(s,m,j)+j*s**(j-1))
        if j==2:
            check(k*(1-d*k)*e+L*(k-d)*(1-d))
    # First-order jet of the branch d = k*ell/L, with P_x independent
    # of k and P_y tending to g(s).
    px = sp.Symbol("px")
    boundary = -A*L*(1-ell/L)+z*(g0-px)
    check(boundary.subs(ell,L+z*(px-g0)/A))
    print("Degree 1-7 divided differences, two specializations and boundary slope OK")


def binary(q):
    poly={4:7,8:11,16:19}[q]
    def multiply(a,b):
        z=0
        while b:
            if b&1: z ^= a
            b >>= 1
            a <<= 1
            if a&q: a ^= poly
        return z
    table=[[multiply(i,j) for j in range(q)] for i in range(q)]
    inv=[0]+[row.index(1) for row in table[1:]]
    def mul(*factors):
        z=1
        for a in factors: z=table[z][a]
        return z
    nonzero=range(1,q)
    for A0,B0,C0,D0,E0,F0,H0 in [(1,0,1,1,0,0,0),(1,1,0,0,0,1,0),
                                (1,1,1,0,0,0,1),(0,0,1,1,0,0,0),(2,3,1,2,3,1,2)]:
        def field(a,b,e):
            return (mul(A0,a,a)^mul(B0,a,b)^mul(C0,b,b)^mul(D0,a,e)
                    ^mul(E0,b,e)^mul(F0,e,e)^mul(H0,e))
        def psi0(u):
            return field(1,u,mul(u,u)) ^ mul(H0,u,u)
        points=defaultdict(list)
        for u,r,s in product(nonzero,nonzero,range(q)):
            m=s^mul(r,inv[u])
            for w in range(q):
                if w==u: continue
                y=mul(m,w)^r
                z=mul(u,field(s,0,0))^mul(w^u,field(m,r,mul(r,u)))
                points[w,y,z,mul(r,w^u)].append((u,r,s))
        real={tuple(sorted((a,b))) for group in points.values() for a,b in combinations(group,2) if a[0]!=b[0]}
        predicted=set()
        for u,v in combinations(nonzero,2):
            for r,t in product(nonzero,repeat=2):
                den=mul(r,u)^mul(t,v)
                if not den or r==t: continue
                delta=mul(r,t,u^v,u^v,inv[u],inv[v],inv[den])
                const=(mul(H0,u^v)^mul(delta,mul(A0,inv[u]^inv[v])^B0^mul(D0,v))
                       ^mul(r,psi0(u),inv[u],inv[u])^mul(t,psi0(v),inv[v],inv[v]))
                for s in range(q):
                    if const==mul(D0,s,u^v):
                        predicted.add(((u,r,s),(v,t,s^delta)))
        assert real==predicted
        print(f"GF({q}), coefficients {A0,B0,C0,D0,E0,F0,H0}: {len(real)} edges, difference 0")


def c_check(q):
    from round8_common import GF
    K=GF(q)
    half=[u for u in range(1,q) if u<K.neg[u]]
    assert len(half)*2==q-1
    # Compute actual far points for all retained paths, including w=0.
    points=set()
    for u,r,s in product(half,range(1,q),range(q)):
        b=K.div(r,u)
        m=K.sub(s,b)
        c=K.sub(K.mul(m,m),K.mul(b,b))
        for w in range(q):
            if w==u: continue
            P=(w,K.add(K.mul(m,w),r),K.add(K.mul(u,K.mul(s,s)),K.mul(K.sub(w,u),c)),K.mul(r,K.sub(w,u)))
            assert P not in points
            points.add(P)
    print(f"GF({q}), C half-set: {len(points)} distinct far points, no collisions")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    symbolic()
    high_degree()
    for q in (4,8,16): binary(q)
    for q in (3,5,7,9,11,13,17,19): c_check(q)
