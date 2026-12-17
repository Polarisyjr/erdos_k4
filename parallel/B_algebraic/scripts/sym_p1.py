"""S2: P1 neighbourhood curves (symbolic)."""
import sympy as sp
u,r,s,v,t,c = sp.symbols('u r s v t c')
delta = r*t*(u-v)**2/(u*v*(r*u-t*v))
# retention: s(v-u) = delta[c(1/u+1/v) - v] + c(r/u^2 - t/v^2)
G = sp.factor(sp.numer(sp.together(s*(v-u) - delta*(c*(1/u+1/v) - v) - c*(r/u**2 - t/v**2))))
print('G factored =', G)
G1 = sp.factor(G / v) if sp.rem(sp.Poly(G, v), sp.Poly(v, v)).is_zero else G
print('G1 =', G1)
P = sp.Poly(sp.expand(G1), t)
print('deg in t:', P.degree(), ' leading coeff:', sp.factor(P.LC()))
disc = sp.factor(sp.discriminant(sp.expand(G1), t))
print('disc_t =', disc)
# tangent at boundary (v,t)->(0,0)
lin = sp.Poly(sp.expand(G1), v, t)
print('constant term:', lin.coeff_monomial(1), ' v-coeff:', sp.factor(lin.coeff_monomial(v)), ' t-coeff:', sp.factor(lin.coeff_monomial(t)))
