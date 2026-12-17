"""S4: general quadratic local graph -- neighbourhood polynomial, boundary tangent, r=t restriction."""
import sympy as sp
A,B,C,D,E,F,H = sp.symbols('A B C D E F H')
u,r,s,v,t = sp.symbols('u r s v t')
def phi(x): return A/x**2 - B/x + C + D - E*x + F*x**2
def delta(u,r,v,t): return r*t*(u-v)**2/(u*v*(r*u-t*v))
def Rcond(u,r,s,v,t):
    sp_ = s + delta(u,r,v,t)
    return H*(u-v) + D*(s*u - sp_*v) - delta(u,r,v,t)*(A*(1/u+1/v) - B) - r*phi(u) + t*phi(v)
G = sp.factor(sp.numer(sp.together(Rcond(u,r,s,v,t))))
print('cleared retention G(v,t) =', G, flush=True)
g = sp.expand(G)
k = 0
while sp.expand(g.subs(v, 0)) == 0:
    g = sp.expand(sp.cancel(g / v)); k += 1
print('removed v^%d; constant term at (0,0) =' % k, sp.factor(g.subs({v:0, t:0})))
P = sp.Poly(g, v, t)
cv = sp.factor(P.coeff_monomial(v)); ct = sp.factor(P.coeff_monomial(t))
print('linear coeff v:', cv); print('linear coeff t:', ct)
print('boundary slope kappa(x) = t/v at (0,0):', sp.factor(-cv/ct))
Pt = sp.Poly(g, t)
print('deg_t =', Pt.degree(), '; leading coeff in t =', sp.factor(Pt.LC()))
print('retention at t=r:', sp.factor(sp.together(Rcond(u,r,s,v,r))))
print('g =', sp.factor(g))
