"""Evaluate the full six-equation residue system and the three final
matching equations at exact rational specializations. No old scripts imported.
The generic simple-root assertions still require the proofs in the notes.
"""
import sympy as sp

H,G,L,d,sig,tau=sp.symbols("H G L d sig tau")
s1,s2,l,n,k,D=map(sp.Integer,(2,5,7,11,3,2))
unknowns=(H,G,L,d,sig,tau)
delta=s2-s1
L0=delta*(1-D*k)/(1-D)**2
H0=l/L0
G0=D*L0*H0/n
p=dict(zip(unknowns,(H0,G0,L0,D,s1+L0,s2+D*L0/k)))


def dd(r,x,y):
    return sum(x**i*y**(r-1-i) for i in range(r))


def system(r):
    eq=[]
    def edge(s,A,t,B,h):
        ratio=h*B/A
        eq.append(t-s-A*ratio*(1-h)**2/(h*(1-ratio*h)))
        eq.append(dd(r,s,s-A)-dd(r,t,t-B)/h-(1-1/h)*dd(r,s,t))
    edge(s1+l,l,sig,L,H)
    edge(sig,L,tau,d*L/k,k)
    edge(tau,d*L/k,s2+n,n,G/(k*H))
    return sp.Matrix(eq)


def run(r):
    # Force the middle equation by solving for the a^2 coefficient.
    mat=system(r)
    sq=system(2)
    coef=-mat[3].subs(p)/sq[3].subs(p)
    for j in (1,3,5):
        mat[j]+=coef*sq[j]
    assert mat.subs(p)==sp.zeros(6,1)
    jac=mat.jacobian(unknowns).subs(p)
    assert jac.rank()==6

    t,c,w=sp.symbols("t c w")
    a=sp.Integer(r*(r-1)//2)
    J=lambda h:a-2*(r-1)*h+3*h*h
    chi=lambda h:1/h-sp.Rational(2,r)
    R=lambda h:(r-dd(r,1,h))/(r*h**(r-1)-dd(r,1,h))
    c1=sp.Integer(2)
    pars={t:sp.Integer(7),c:sp.Integer(3),w:sp.Rational(1,6)}
    terms=sp.Matrix([chi(t)*R(c1)*R(c), t*t/J(t), c1*c-1/w])
    assert terms[2].subs(pars)==0
    assert terms.jacobian((t,c,w)).subs(pars).rank()==3
    print(f"degree {r}: residue equations zero, ranks 6 and 3")



def check_frobenius_equations():
    s,T,Z,x,B,t=sp.symbols("s T Z x B t")
    for p,n in ((3,3),(3,9),(5,5),(5,25),(7,7)):
        def zero(f,*vars):
            assert sp.Poly(sp.cancel(f).as_numer_denom()[0],*vars,modulus=p).is_zero
        zero(((s+x)**(n+1)-s**(n+1))/x-s**n-(x**n+s*x**(n-1)),x,s)
        zero((T*(Z+B)**n-s*(Z+B)-1)-(T*Z**n-s*Z-1)-(T*B**n-s*B),T,Z,B,s)
        delta=t-s
        var=(delta/x-1)
        zero((var**(n-1)-s/t)*t*x**(n-1)*(delta-x)-
             delta*(t*delta**(n-1)-(x+s)*x**(n-1)),x,t,s)
        print(f"p={p}, n={n}: difference quotient, root coset and central equation OK")


if __name__=="__main__":
    if not __debug__: raise RuntimeError("assertions required")
    for r in range(4,13):
        run(r)
    check_frobenius_equations()
