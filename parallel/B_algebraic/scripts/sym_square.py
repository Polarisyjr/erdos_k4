"""S7: when is the neighbourhood curve reducible?  Q(v) = disc_t/(u-v)^2 is a square in Kbar(x)[v]
iff residuals R3, R4 vanish identically in (u,r,s).  Solve for the local coefficients (A != 0)."""
import sympy as sp
A,B,C,D,E,F,H = sp.symbols('A B C D E F H')
u,r,s,v = sp.symbols('u r s v')
def phi(x): return A/x**2 - B/x + C + D - E*x + F*x**2
def delta(u,r,v,t): return r*t*(u-v)**2/(u*v*(r*u-t*v))
t = sp.Symbol('t')
def Rcond(u,r,s,v,t):
    s2 = s + delta(u,r,v,t)
    return H*(u-v) + D*(s*u - s2*v) - delta(u,r,v,t)*(A*(1/u+1/v) - B) - r*phi(u) + t*phi(v)
G = sp.numer(sp.together(Rcond(u,r,s,v,t)))
g = sp.expand(sp.cancel(sp.expand(G)/(u*v)))
P_ = sp.Poly(g, t)
a2, a1, a0 = [sp.expand(P_.coeff_monomial(t**k)) for k in (2,1,0)]
disc = sp.expand(a1**2 - 4*a2*a0)
Q = sp.expand(sp.cancel(disc/(u-v)**2))
lc = sp.Poly(Q, v).LC()
print('Q leading coeff (v^4) factor:', sp.factor(lc))
Q = sp.expand(sp.cancel(Q/u**2)) if sp.expand(Q.subs(u,0)) == 0 else Q
qs = [sp.expand(Q.coeff(v, k)) for k in range(5)]
assert sp.expand(sum(qs[k]*v**k for k in range(5)) - Q) == 0
print('q0 =', sp.factor(qs[0]))
beta = qs[1]/(2*A*r)
gam = (qs[2] - beta**2)/(2*A*r)
R3 = sp.numer(sp.together(qs[3] - 2*beta*gam))
R4 = sp.numer(sp.together(qs[4] - gam**2))
eqs = set()
for Rk in (R3, R4):
    P = sp.Poly(sp.expand(Rk), u, r, s)
    for c in P.coeffs():
        eqs.add(sp.factor(c))
print('number of coefficient equations:', len(eqs))
sols = sp.solve(list(eqs), [B, C, D, E, F, H], dict=True)
print('solutions (A != 0 assumed):')
for so in sols:
    print('  ', so)

print('check T1 (D=E=F=H=0):', all(sp.simplify(e.subs({D:0,E:0,F:0,H:0})) == 0 for e in eqs))
eqs_l = sorted(eqs, key=lambda e: len(str(e)))
for e in eqs_l[:12]:
    print('   eq:', e)
G = sp.groebner([sp.numer(sp.together(e)) for e in eqs_l], H, F, E, D, C, B, A, order='lex')
print('Groebner basis (lex H>F>E>D>C>B>A):')
for gg in G.exprs:
    print('   ', sp.factor(gg))
