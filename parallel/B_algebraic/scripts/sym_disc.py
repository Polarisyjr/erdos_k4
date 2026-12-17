"""S5: discriminant (in t) of the neighbourhood curve for a general local quadratic."""
import sympy as sp, random
A,B,C,D,E,F,H = sp.symbols('A B C D E F H')
u,r,s,v,t = sp.symbols('u r s v t')
exec(open('sym_general.py').read().split("G = sp.factor")[0].split("u,r,s,v,t = sp.symbols('u r s v t')")[1])
G = sp.numer(sp.together(Rcond(u,r,s,v,t)))
g = sp.expand(sp.cancel(sp.expand(G) / (u*v)))
P = sp.Poly(g, t)
a2, a1, a0 = [sp.expand(P.coeff_monomial(t**k)) for k in (2,1,0)]
disc = sp.expand(a1**2 - 4*a2*a0)
fd = sp.factor(disc)
print('disc factored (head):', str(fd)[:3000], flush=True)
# content of g in K(x)[v]
print('gcd(a2,a1,a0) =', sp.factor(sp.gcd(sp.gcd(a2, a1), a0)))
