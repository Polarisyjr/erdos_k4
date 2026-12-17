"""S3: P1 -- (a) discriminant of the neighbourhood curve is not a square;
(b) boundary branch of the base 3-walk fibre (leading order, rational simple root, Jacobian)."""
import sympy as sp
u,r,s,v,t,c,z,h,k = sp.symbols('u r s v t c z h k')
u1,s1,u2,s2 = sp.symbols('u1 s1 u2 s2')

def G1(u,r,s,v,t):
    return (c*r**2*v - c*r*t*u - c*r*t*v + c*t**2*u + r*s*u**3*v - r*s*u**2*v**2 - r*t*u**2*v
            + 2*r*t*u*v**2 - r*t*v**3 - s*t*u**2*v**2 + s*t*u*v**3)
def delta(u,r,v,t):
    return r*t*(u-v)**2/(u*v*(r*u-t*v))

# (a) discriminant quartic Delta(v) = disc_t / (u^2 (u-v)^2 c^0 ...)
D = sp.discriminant(sp.expand(G1(u,r,s,v,t)), t)
Delta = sp.factor(D / (u**2*(u-v)**2))
print('Delta =', sp.expand(Delta))
gD = sp.gcd(sp.Poly(Delta, v), sp.Poly(sp.diff(Delta, v), v))
print('gcd(Delta, dDelta/dv) degree in v (generic):', gD.degree())
resD = sp.factor(sp.discriminant(sp.expand(Delta), v))
print('disc_v(Delta) =', resD)
print('Delta(v=0) =', sp.factor(Delta.subs(v,0)), ' leading coeff v^4:', sp.factor(sp.Poly(sp.expand(Delta), v).LC()))

# (b) branch
def curve_series(U,R,S,var,order):
    """t(var) on N((U,R,S)) through the boundary point (0,0): power series to given order."""
    coeffs = sp.symbols('q1:%d' % (order+1))
    T = sum(coeffs[i]*var**(i+1) for i in range(order))
    expr = sp.expand(G1(U,R,S,var,T))
    sol = {}
    for i in range(1, order+1):
        e = sp.expand(expr.coeff(var, i)).subs(sol)
        ci = coeffs[i-1]
        si = sp.solve(e, ci)
        assert len(si) == 1, (i, si)
        sol[ci] = sp.simplify(si[0])
    return sp.expand(T.subs(sol)), sol

ORD = 3
Ta, sola = curve_series(u1, 1, s1, z, ORD)
kx = sp.simplify(sola[sp.Symbol('q1')])
print('kappa_x =', sp.factor(kx), '  (expected r/u + s u^2/c with r=1)')
w = h*z
Tb, solb = curve_series(u2, k, k*s2, w, ORD)
ky = sp.simplify(solb[sp.Symbol('q1')] / k)
print('kappa_y (per unit k) =', sp.factor(ky))
sa = s1 + delta(u1, 1, z, Ta)
sb = k*s2 + delta(u2, k, w, Tb)
Eb = G1(z, Ta, sa, w, Tb)               # retention a~b
Ea = sb - sa - delta(z, Ta, w, Tb)      # translation a~b
Eb0 = sp.factor(sp.limit(sp.simplify(Eb / z**3), z, 0))
print('lead(Eb)/z^3 =', Eb0)
Ea0 = sp.factor(sp.limit(sp.simplify(Ea), z, 0))
print('lead(Ea) =', Ea0)
Sx = s1 + kx; Sy = s2 + ky
k0 = kx/ky
Lam = k0*Sy - Sx
h0 = (kx - Lam)/(kx + Lam)
print('check root: Eb0 =', sp.simplify(Eb0.subs({k:k0, h:h0})), ' Ea0 =', sp.simplify(Ea0.subs({k:k0, h:h0})))
J = sp.Matrix([[sp.diff(Eb0,h), sp.diff(Eb0,k)],[sp.diff(Ea0,h), sp.diff(Ea0,k)]]).subs({k:k0, h:h0})
detJ = sp.factor(sp.simplify(J.det()))
print('Jacobian det at (h0,k0) =', detJ)
print('h0 =', sp.factor(h0), ' k0 =', sp.factor(k0))
# numeric spot check that detJ, h0-1, kx, ky, Lam nonzero generically
vals = {u1: sp.Rational(3,7), s1: sp.Rational(5,11), u2: sp.Rational(-2,9), s2: sp.Rational(13,5), c: sp.Rational(7,3)}
print('spot values: detJ=', detJ.subs(vals), ' h0=', h0.subs(vals), ' k0=', k0.subs(vals), ' Lam=', sp.simplify(Lam.subs(vals)))
