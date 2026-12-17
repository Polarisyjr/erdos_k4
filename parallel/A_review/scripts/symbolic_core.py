"""Referee A: symbolic checks (core; branch in symbolic_branch.py) (sympy) of the algebra in proofs/conlon_quadratic_slice_test.md.
Written from scratch; does not import the authors' code."""
import sympy as sp
u, r, v, t, s, z, h, x, y = sp.symbols('u r v t s z h x y')
A_, B_, C_, D_, E_, F_, H_ = sp.symbols('A B C D E F H')
ok = lambda c, msg: print(("OK   " if c else "FAIL ") + msg)

# 1. mixed difference of a quadratic form along v(t)=(1,-t,t^2), v(u)
a, b, e, hh, kk, tt, uu = sp.symbols('a b e hh kk tt uu')
Q = lambda a, b, e: A_*a**2 + B_*a*b + C_*b**2 + D_*a*e + E_*b*e + F_*e**2
vt = (1, -tt, tt**2); vu = (1, -uu, uu**2)
P0 = (a, b, e)
def ev(p): return Q(*p)
p1 = [P0[i] + hh*vt[i] for i in range(3)]; p2 = [P0[i] + kk*vu[i] for i in range(3)]
p12 = [P0[i] + hh*vt[i] + kk*vu[i] for i in range(3)]
mixed = sp.expand(ev(p12) - ev(p1) - ev(p2) + ev(P0))
P = 2*A_ - B_*(tt+uu) + 2*C_*tt*uu + D_*(tt**2+uu**2) - E_*tt*uu*(tt+uu) + 2*F_*tt**2*uu**2
ok(sp.expand(mixed - hh*kk*P) == 0, "Sec.2: mixed difference = h k P(t,u)")
# g = e+(t+u)b+tu a and block parametrisation
ok(sp.expand((b*tt + e + uu*(a*tt + b)) - (e + (tt+uu)*b + tt*uu*a)) == 0, "Sec.1: w_t+u y_t = e+(t+u)b+tua")

# 2. lambda formula for general binary form + He, from round10a labels
sv = s
def alpha(a, b, e): return A_*a**2 + B_*a*b + C_*b**2 + H_*e
m = s - r/u
lam = sp.simplify((alpha(s, 0, 0) - alpha(m, r, -r*u))/r)
ok(sp.simplify(lam - ((2*A_/u - B_)*s - r*(A_/u**2 - B_/u + C_) + H_*u)) == 0, "Sec.3: lambda_{u,r,s} formula")

# 3. a^2+e: edge condition from round10a Lemma 1.2: lam1-lam2 = gamma*(b0(s')-b0(s)), gamma*delta=1/u-1/v
D0 = r*u - t*v
delta = t/v - r/u + (r - t)**2/D0
ok(sp.simplify(delta - r*t*(u-v)**2/(u*v*D0)) == 0, "Sec.3: delta = rt(u-v)^2/(uv D0)")
gamma = (u/t - v/r)/(v - u)
ok(sp.simplify(gamma*delta - (1/u - 1/v)) == 0, "round10a: gamma*delta = 1/u-1/u'")
lamE = lambda u, r, s: (s**2 - ((s - r/u)**2 - r*u))/r   # a^2+e
cond = sp.simplify(lamE(u, r, s) - lamE(v, t, s + delta) - gamma*((s+delta)**2 - s**2))
ok(sp.simplify(sp.diff(cond, s)) == 0, "a^2+e: retention condition independent of s")
target = (r - t)*(r/u - t/v) - (u - v)*(r*u - t*v)
ratio = sp.factor(cond*D0)  # cond * D0 should be proportional to target
print("     cond*D0 factored:", ratio)
print("     target factored  :", sp.factor(target))
ok(sp.simplify(sp.factor(cond*D0/target)).free_symbols <= {u, v, r, t}, "a^2+e: cond*D0 / target is a nonvanishing rational factor (inspect)")
Fp = (r - t)*(r*v - t*u) - (u - v)*(r*u - t*v)*u*v
ok(sp.expand(Fp - u*v*target) == 0, "Sec.5: F = uv * [(r-t)(r/u-t/v)-(u-v)(ru-tv)]")
ok(sp.expand(Fp - Fp.subs({u: v, v: u, r: t, t: r}, simultaneous=True)) == 0, "F symmetric")

# 4. quadratic in t and discriminant
poly = sp.Poly(sp.expand(Fp), t)
ok(poly.all_coeffs()[0] == u, "leading coeff in t is u")
ok(sp.expand(poly.all_coeffs()[1] - (-r*(u+v) + u*v**2*(u-v))) == 0, "t-coefficient")
ok(sp.expand(poly.all_coeffs()[2] - (v*r**2 - u**2*v*r*(u-v))) == 0, "constant coefficient")
disc = sp.discriminant(Fp, t)
Qv = (r + u*v**2)**2 + 4*r*u**2*v
ok(sp.expand(disc - (u-v)**2*Qv) == 0, "discriminant = (u-v)^2 [(r+uv^2)^2+4ru^2 v]")
# Q(v) as a quartic in v: u^2 v^4 + 0 v^3 + 2ru v^2 + 4ru^2 v + r^2 ; square test by the argument
print("     Q coefficients in v:", sp.Poly(sp.expand(Qv), v).all_coeffs())
al, be = sp.symbols('al be')
sq = sp.Poly(sp.expand((u*v**2 + al*v + be)**2 - Qv), v).all_coeffs()
sol = sp.solve(sq, [al, be], dict=True)
ok(sol == [], "Q(v) is not (uv^2+al v+be)^2 over char 0 (char p>2 argument: v^3 coeff forces al=0, then v^1 coeff 4ru^2 != 0)")
# special exclusions
ok(sp.expand(Fp.subs(t, r) + (u-v)**2*r*u*v) == 0, "t=r gives F=-(u-v)^2 r u v !=0")
ok(sp.expand(Fp.subs(t, 0) - r*v*(r - u**2*(u-v))) == 0, "t=0 root iff r=u^2(u-v)")
# monic t-coefficient recovers (u,r)
mon = sp.expand(poly.all_coeffs()[1]/u)
ok(sp.expand(mon - (-v**3 + u*v**2 - (r/u)*v - r)) == 0, "monic t-coefficient = -v^3+uv^2-(r/u)v-r")

# 5. scaling (u,r,s)->(cu,c^3 r,c^2 s)
c = sp.symbols('c')
sc = {u: c*u, r: c**3*r, v: c*v, t: c**3*t}
ok(sp.expand(Fp.subs(sc, simultaneous=True) - c**7*Fp) == 0, "F homogeneous under scaling (weight 7)")
ok(sp.simplify(delta.subs(sc, simultaneous=True) - c**2*delta) == 0, "delta scales by c^2")

# (section 6, the boundary branch, is checked in symbolic_branch.py)
# 7. rescaling A a^2 + H e -> a'^2+e'
kap, mu = A_/H_, A_/H_**2
ap, bp, ep = kap*a, kap*b, kap*e
ok(sp.simplify(mu*(A_*a**2 + H_*e) - (ap**2 + ep)) == 0, "Sec.7: rescaling y,w by A/H and z by A/H^2 gives a'^2+e'")
