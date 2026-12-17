"""Independent algebraic checks and direct four-dimensional cubic collisions."""
from itertools import combinations, product
from collections import defaultdict
import sympy as sp

s,L,k,d,u,M,B,C,D,H,I = sp.symbols("s L k d u M B C D H I")
m = s-L
S = s + L*d*(1-k)**2/(k*(1-d*k))
n = S-d*L/k
r, t = u*L, d*u*L
U = -d**3*k-3*d**2*k**2+5*d**2*k-d**2+2*d*k**3-d*k**2-k**2
N = L*U+3*s*k*(d-k)*(d*k-1)


def check(a):
    assert not sp.cancel(a), a


def symbolic():
    check(n-m-L*(1-d)**2/(1-d*k))
    W = (r*u-t*k*u)/(r-t)
    # Height at the projected far point along each of the two paths.
    def Eof(G):
        height = u*G(s,0,0)+(W-u)*G(m,r,-r*u)
        other = k*u*G(S,0,0)+(W-k*u)*G(n,t,-t*k*u)
        return sp.cancel((height-other)*(r-t)/(r*t*(k-1)))

    E = Eof(lambda a,b,e: a**3)
    check(E-L*(d-1)*N/(k**2*(d*k-1)**2))
    check(N.subs(d,k)+2*L*k**2*(k-1)**2)
    check(N.subs(d,1)+(k-1)**2*(-2*L*k+L+3*k*s))
    check(E.subs(d,0)-L**2+3*s*L)
    check(sp.cancel(E.subs(d,k*M/L)).subs(k,0)-L**2+3*s*L-M**2-3*M*s)
    for i,j,h in [(0,0,1),(1,0,1),(0,2,0),(1,1,1),(2,0,1),(0,0,3)]:
        P = lambda a,b,z: (-1)**h*a**i*b**(j+h-1)*z**h
        check(Eof(lambda a,b,e: a**i*b**j*e**h)-u*(P(n,t,k*u)-P(m,r,u)))
    print("Projected coordinates, height equations and boundary jets OK")

    a,delta,w = sp.symbols("a delta w")
    L0 = delta*(1-d*k)/(1-d)**2
    middle = E.subs(s,a+L).subs(L,L0)
    R = (delta*(d**3*k-5*d**2*k+d**2+d*k**3+d*k**2+3*d*k-2*k**2)
         +3*a*(d**3*k-d**2*k**2-2*d**2*k+2*d*k**2+d*k-k**2))
    check(middle+delta*R/(k**2*(d-1)**3))
    pol = sp.cancel(w**3*R.subs(k,1/w))
    check(pol.subs(w,0)-delta*d)
    check(sp.diff(pol,w).subs({d:0,w:0})+2*delta+3*a)
    print("Five-walk central elimination, simple root at infinity OK")

    P = lambda x,b: B*x**2+C*x*b+D*b**2+H*x+I*b
    Z = sp.cancel(N+u*(P(n,t)-P(m,r))*k**2*(d*k-1)**2/(L*(d-1)))
    J = lambda x: 3-2*B*x+C*x**2
    T = 1-B*u+C*u**2-D*u**3
    check(sp.diff(Z,s)-k*(d*k-1)*(d*J(k*u)-k*J(u)))
    check(Z.subs(d,1/k)-L*(k-1)**3*(2+k*(1-B*u))/k**2)
    check(Z.subs(k,1)-(d-1)**2*(-L*T*(d+1)+s*J(u)+I*u**2-H*u))
    check(Z.subs(k,0)+L*d**2)
    check(Z.subs(u,0)-N)
    J0 = L**2*T-s*L*J(u)-I*L*u**2+H*L*u
    check(sp.cancel(Z.subs(d,k*M/L)/k**2).subs(k,0)+(M**2+3*s*M+J0)/L)
    # Expansion with s = 1/w and d*k = 1+w*a.
    lin = sp.cancel(Z.subs({s:1/w,d:(1+w*a)/k})).subs(w,0)
    a0 = -lin.subs(a,0)/sp.diff(lin,a)
    check(sp.cancel(w*S.subs({s:1/w,d:(1+w*a0)/k})).subs(w,0)
          -(-1-2*k+B*k*u)/(2+k-B*k*u))
    print("Binary cubic Z, the two pole charts, final norm and equation (6) OK")


def enumerate_graph(q):
    inv = [0]+[pow(i,-1,q) for i in range(1,q)]
    nz = range(1,q)
    cases = {
        "a^3": lambda a,b,e:a**3,
        "a^3+e":lambda a,b,e:a**3+e,
        "a^3+Q":lambda a,b,e:a**3+b*b-a*e,
        "binary":lambda a,b,e:a**3+2*a*a*b+3*a*b*b+4*b**3+2*a*b+b*b,
        "ternary":lambda a,b,e:a**3+a**2*e+2*a*b*e+3*e**3+b*b+e,
    }
    for name,G in cases.items():
        pts = defaultdict(list)
        for u,L,s in product(nz,nz,range(q)):
            r=u*L%q
            for w in range(q):
                if w==u: continue
                P = (w, (s*u+(s-L)*(w-u))%q,
                     (u*G(s,0,0)+(w-u)*G(s-L,r,-r*u))%q, r*(w-u)%q)
                pts[P].append((u,L,s))
        actual = {tuple(sorted([x,y])) for chunk in pts.values()
                  for x,y in combinations(chunk,2) if x[0]!=y[0]}
        pred=set()
        for u,v in combinations(nz,2):
            k=v*inv[u]%q
            for L,d in product(nz,nz):
                if d==1 or d*k%q==1: continue
                r=u*L%q
                t=d*r%q
                M=d*L*inv[k]%q
                delta = L*d*(1-k)**2*inv[k]*inv[(1-d*k)%q]%q
                U = -d**3*k-3*d**2*k**2+5*d**2*k-d**2+2*d*k**3-d*k**2-k**2
                for s in range(q):
                    S=(s+delta)%q
                    N=L*U+3*s*k*(d-k)*(d*k-1)
                    P=(G(s-L,r,-r*u)-(s-L)**3)*inv[r]
                    P1=(G(S-M,t,-t*v)-(S-M)**3)*inv[t]
                    if (L*(d-1)*N+u*(P1-P)*k**2*(d*k-1)**2)%q==0:
                        pred.add(((u,L,s),(v,M,S)))
        assert actual==pred, (name,q,len(actual^pred))
        print(f"GF({q}) {name}: {len(actual)} four-time edges, difference 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    symbolic()
    for q in (5,7,11,13):
        enumerate_graph(q)
