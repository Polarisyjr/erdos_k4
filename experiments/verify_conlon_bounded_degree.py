"""Checks for the large characteristic proof. No imports from prior checks."""
from collections import defaultdict
from itertools import combinations, product
from math import comb
import sympy as sp


def check(value):
    assert sp.cancel(value) == 0, value


def critical_values():
    r = sp.Symbol("r")
    q3 = (r*(r-1)*(r-2) - (r-1)*(r-2)*(r-3)*(r/(r-1))**3)/6
    check(q3-r*(r-2)*(3*r-1)/(6*(r-1)**2))
    a = sp.Rational(1,3)
    check(sp.binomial(a,5)-sp.binomial(a-1,5)*(a/(a-1))**5-sp.Rational(11,648))
    exceptions = []
    for r in range(4,41):
        for p in sp.primerange(r+1,151):
            if all((comb(r,i)*pow(r-1,i,p)-comb(r-1,i)*pow(r,i,p))%p==0
                   for i in range(3,r+1,2)):
                exceptions.append((r,p))
    assert exceptions == [(4,11)]
    print("Critical-value parity test, r <= 40, r < p <= 150:",exceptions)


def divided(r,x,y):
    return sum(x**i*y**(r-1-i) for i in range(r))


def E0(r,s,L,k,d):
    S = s+L*d*(1-k)**2/(k*(1-d*k))
    return divided(r,s,s-L)-divided(r,S,S-d*L/k)/k-(1-1/k)*divided(r,s,S)


def exception():
    L,d,x,y=sp.symbols("L d x y")
    k=sp.Integer(3)
    pol=sp.cancel(k**3*(d*k-1)**3*E0(4,1,L,k,d)/(L*(d-1)))
    assert sp.Poly(pol,L,d,modulus=11).degree(L)==2
    target=-288*(d-4)**3*(d**5+d**4-4*d**3+d**2-d-5)
    assert sp.Poly(sp.discriminant(pol,L)-target,d,modulus=11).is_zero
    assert sp.Poly(target/(d-4)**3,d,modulus=11).eval(4)!=0
    Q=lambda X:X**3+4*X**2+6*X
    X=x+sp.Rational(4,3)
    Y=-y+sp.Rational(4,3)
    num=sp.cancel(Q(x)+Q(-y)-(X+Y)*(X**2-X*Y+Y**2+sp.Rational(2,3))).as_numer_denom()[0]
    assert sp.Poly(num,x,y,modulus=11).is_zero
    print("F11 quartic: specialization and odd discriminant multiplicity OK")


def jets():
    s,L,M,k,d,u,B,C,c,z=sp.symbols("s L M k d u B C c z")
    S = s+L*d*(1-k)**2/(k*(1-d*k))
    m = s-L
    m1 = S-d*L/k
    check(m1-m-L*(1-d)**2/(1-d*k))
    for r in range(4,13):
        n=r-1
        # First two nonzero orders of the difference quotient at k=0.
        f=divided(r,s,s-L)
        q=divided(r,s,s+M)-r*s**n
        S0=s+M*(1-k)**2/(1-M*k*k/L)
        m0=S0-M
        deriv=sp.diff(divided(r,s,S0)-divided(r,S0,m0),k).subs(k,0)
        check(f-divided(r,s,s+M)+deriv-(f-r*s**n+q))

        # Leading coefficient in s, computed by binomial expansion in the
        # shifts (rather than expanding the full cleared height polynomial).
        ds=S-s
        dm=m1-s
        a=comb(r,2)
        lead=a*(-L-(ds+dm)/k-(1-1/k)*ds)
        lead+=u*(B*n*(dm+L)+C*L*u*(d-1))
        J=lambda t:a-n*B*t+C*t*t
        check(lead*k*(d*k-1)/(L*(d-1))-(d*J(k*u)-k*J(u)))

        # Type II after scaling all first and second slopes by 1/s.
        A=divided(r,1,c)
        raw=k*divided(r,1,1)-divided(r,c,c)-(k-1)*A+k*u*B*(c**n-1)
        chi=lambda t:1/t-B/r
        check(raw+k*u*(r*c**n-A)*(chi(k*u)-chi(u)*(r-A)/(r*c**n-A)))
        dd=k*(c-1)/(k**2*(c-1)+z*L*(1-k)**2)
        check(z*S.subs({s:1/z,d:dd})-c)
        check(sp.diff(1-k*dd,z).subs(z,0)-L*(1-k)**2/(k**2*(c-1)))
        R=sp.cancel((r-A)/(r*c**n-A))
        num,den=R.as_numer_denom()
        assert sp.degree(num,c)==sp.degree(den,c)==n-1
        assert sp.gcd(num,sp.diff(num,c))==sp.gcd(den,sp.diff(den,c))==1

        # Check the k=1 coefficient when H(X) has leading term T(u).
        X=sp.Symbol("X")
        for i in range(1,r+1):
            term=-u*(s-X)**(r-i)*(u*X)**(i-1)
            check(sp.expand(term).coeff(X,n)-(-1)**n*(-u)**i)
    print("r=4..12: k=0, k=1, leading coefficient, both time ratios and pole jets OK")


def small_odd():
    count = 0
    X = sp.Symbol("X")
    for p in sp.primerange(3,51):
        for r in range(p+2,151):
            if r%p in (0,1):
                continue
            a = r%p
            b = r//p
            j = 1
            while b%p==0:
                j *= p
                b //= p
            assert comb(r,p*j)%p
            c = a*pow(a-1,-1,p)%p
            assert any((comb(r,i)-comb(r-1,i)*pow(c,i,p))%p for i in (p*j,p*j+2))
            # Check the zero and pole polynomials after canceling X-1.
            P=sp.Poly.from_list([1]*(r-1)+[1-r],gens=X,modulus=p)
            assert P.is_sqf
            count+=1
    print(f"Small odd characteristic, {count} admissible (p,r): parity and simple zeros OK")


def local_graph(q,r):
    inv=[0]+[pow(i,-1,q) for i in range(1,q)]
    nz=range(1,q)
    f=lambda a: (pow(a,r,q)+3*pow(a,r-2,q)+2*a*a)%q
    def dd(x,y):
        if (x-y)%q==0:
            return (r*pow(x,r-1,q)+3*(r-2)*pow(x,r-3,q)+4*x)%q
        return (f(x)-f(y))*inv[(x-y)%q]%q

    for typ in ("binary","transverse"):
        def G(a,b,e):
            val=f(a)+2*pow(a,r-1,q)*b+3*pow(a,r-2,q)*b*b+pow(b,r,q)+a*b
            if typ=="transverse":
                val+=e*(1+a)+pow(e,r,q)+2*pow(a,r-2,q)*e*b
            return val%q

        pts=defaultdict(list)
        for u,L,s in product(nz,nz,range(q)):
            b=u*L%q
            m=s-L
            Z=G(m,b,-b*u)
            for w in range(q):
                if u==w: continue
                point=(w,(s*u+m*(w-u))%q,(u*f(s)+(w-u)*Z)%q,b*(w-u)%q)
                pts[point].append((u,L,s))
        actual={tuple(sorted([x,y])) for group in pts.values() for x,y in combinations(group,2) if x[0]!=y[0]}
        pred=set()
        for u,v in combinations(nz,2):
            k=v*inv[u]%q
            for L,d in product(nz,nz):
                if d==1 or d*k%q==1:continue
                b=L*u%q
                t=d*b%q
                M=d*L*inv[k]%q
                delta=L*d*(1-k)**2*inv[k]*inv[(1-d*k)%q]%q
                for s in range(q):
                    S=(s+delta)%q
                    P=(G(s-L,b,-b*u)-f(s-L))*inv[b]
                    P1=(G(S-M,t,-t*v)-f(S-M))*inv[t]
                    E=dd(s,s-L)-dd(S,S-M)*inv[k]-(1-inv[k])*dd(s,S)+u*(P1-P)
                    if E%q==0:
                        pred.add(((u,L,s),(v,M,S)))
        assert actual==pred,(r,q,typ,len(actual^pred))
        print(f"GF({q}) r={r} {typ}: {len(actual)} four-time edges, difference 0")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("assertions required")
    critical_values()
    exception()
    jets()
    small_odd()
    for q,r in ((5,4),(7,4),(7,5),(7,6),(11,4),(11,7),(11,10),(13,12),(5,7),(7,9)):
        local_graph(q,r)
