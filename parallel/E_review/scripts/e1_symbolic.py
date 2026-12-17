"""Referee E: independent symbolic checks for conlon_generic_walk_quadratics.md §§2-3
and conlon_one_slice_high_degree.md §§2-4.  Written from scratch: the edge condition is
re-derived from the actual K^4 geometry of the two second lines, not imported.
Run with the 'owl' python (sympy 1.14)."""
import sympy as sp
import random

u, r, s, v, t, w = sp.symbols('u r s v t w')
A, B, C, D, E, F, H = sp.symbols('A B C D E F H')
a_, b_, e_ = sp.symbols('a b e')

def ok(name, expr):
    z = sp.expand(sp.numer(sp.together(expr)))
    print(('OK   ' if z == 0 else 'FAIL ') + name + ('' if z == 0 else f'  residual={str(sp.factor(z))[:300]}'), flush=True)
    return z == 0

alpha_loc = A*a_**2 + B*a_*b_ + C*b_**2 + D*a_*e_ + E*b_*e_ + F*e_**2 + H*e_

def lead0(expr, w):
    nm, dn = sp.fraction(sp.together(expr))
    nm = sp.Poly(sp.expand(nm), w); dn = sp.Poly(sp.expand(dn), w)
    ln = min(m[0] for m in nm.monoms()); ld = min(m[0] for m in dn.monoms())
    assert ln >= ld, 'pole'
    if ln > ld: return sp.Integer(0)
    return sp.cancel(nm.coeff_monomial(w**ln) / dn.coeff_monomial(w**ld))

def height_gap(alpha):
    """Geometry: base point origin, star line slope s, lifted star height b0(s)=alpha(s,0,0).
    Vertex (u,r,s): second line Wenger params (m,r,-r u), m=s-r/u, height slope c=alpha(m,r,-ru),
    z(x)=c(x-u)+b0(s)u.  Second vertex (v,t,s') with s'=s+delta.  Wenger lines meet at time
    xi=(ru-tv)/(r-t).  Return z1(xi)-z2(xi) and delta."""
    al = lambda a, b, e: alpha.subs({a_: a, b_: b, e_: e}, simultaneous=True)
    m = s - r/u
    xi = (r*u - t*v)/(r - t)
    # meeting in Wenger projection: (m-m')xi = t - r  -> m' = m + (r-t)/xi
    mp = m + (r - t)/xi
    sp_ = mp + t/v                       # s' = m' + t/v
    delta = sp.together(sp_ - s)
    z1 = al(m, r, -r*u)*(xi - u) + al(s, 0, 0)*u
    z2 = al(mp, t, -t*v)*(xi - v) + al(sp_, 0, 0)*v
    return sp.together(z1 - z2), delta

gap, delta = height_gap(alpha_loc)
ok('delta = rt(u-v)^2/(uv(ru-tv))', delta - r*t*(u-v)**2/(u*v*(r*u-t*v)))
ok('delta alt form', delta - (t/v - r/u + (r-t)**2/(r*u-t*v)))
Psi = lambda x: A - B*x + (C+D)*x**2 - E*x**3 + F*x**4
R = ((D*s + H)*(u - v) - delta*(A/u + A/v - B + D*v)
     - r*Psi(u)/u**2 + t*Psi(v)/v**2)
ratio = sp.cancel(sp.together(gap/R))
print('height gap / R =', ratio)
G = sp.factor(sp.together(u*v*(r*u - t*v)*R))
Gp = sp.Poly(sp.numer(sp.together(G)) , t)
print('G is polynomial:', sp.denom(sp.together(G)) == 1)
G = sp.expand(sp.numer(sp.together(G))*1)  # denominator is 1
ok('[t^2]G = -u Psi(v)', sp.Poly(G, t).coeff_monomial(t**2) + u*Psi(v))
ok('G(0,t) = A u t (r-t)', G.subs(v, 0) - A*u*t*(r - t))
ok('G(v,0) formula', G.subs(t, 0) + r*v*(r*Psi(u) - (D*s + H)*u**2*(u - v)))
# identity (2)
R_tr = sp.together(R.subs(t, r))
ok('(2) R|_{t=r}', R_tr + (u - v)*(D*r - D*s*u - E*r*u + F*r*u*(u + v) - H*u)/u)

# Case I: t = rT, G/r^2 linear in J=(Ds+H)/r
T, J = sp.symbols('T J')
G0 = sp.expand(sp.together(G.subs(t, r*T)/r**2))
G0J = sp.expand(G0.subs(s, (r*J - H)/D))  # D != 0 case
print('Case I (D!=0): G/r^2 free of r after s->J:', sp.expand(sp.diff(G0J, r)) == 0, flush=True)
ok('Case I coefficient of J', sp.diff(G0J, J) - u*v*(u - T*v)*(u - v))
const = sp.expand(G0J - J*sp.diff(G0J, J))
ok('Case I const at T=u/v', const.subs(T, u/v) + (u/v)*(u - v)**2*(A/u + A/v - B + D*v))
G0H = sp.expand(G0.subs(D, 0).subs(H, r*J))  # D=0 case: J=H/r
print('Case I (D=0): G/r^2 free of r,s after H->rJ:', sp.expand(sp.diff(G0H, r)) == 0 and sp.diff(G0H, s) == 0)

# Case II (char 2): D=E=H=0.  Check G/r^2 = u Psi(v) T^2 + (u+v)(A+Cuv+Fu^2v^2) T + v Psi(u) mod 2
G2 = sp.expand(G0.subs({D: 0, E: 0, H: 0}))
target = u*Psi(v).subs({D: 0, E: 0})*T**2 + (u + v)*(A + C*u*v + F*u**2*v**2)*T + v*Psi(u).subs({D: 0, E: 0})
diff2 = sp.Poly(sp.expand(G2 - target), u, v, T, A, B, C, F)
print('Case II form mod 2:', all(int(c) % 2 == 0 for c in diff2.coeffs()))
# derivative identity in char 2: d/du [h Psi(u) Psi(h/u)] with A = Ch+Fh^2 (char 2)
h = sp.symbols('h')
P2 = lambda x: A + B*x + C*x**2 + F*x**4
lhs = sp.diff(h*P2(u)*P2(h/u), u)
rhs = h*B*(1 + h/u**2)*F*h*(u + h/u)**2
num = sp.numer(sp.together((lhs - rhs).subs(A, C*h + F*h**2)))
print('Case II derivative identity mod 2:', all(int(c) % 2 == 0 for c in sp.Poly(sp.expand(num), u, h, B, C, F).coeffs()))
# Also sanity: (Psi(v)+(v/u)Psi(u)) = (1+v/u)Fh(u+v)^2 at uv=h mod 2  (paper's bracket); note paper writes
# hB[Psi(v)+(v/u)Psi(u)] for the derivative of h Psi(u)Psi(h/u) -- check that too, it is with an extra 1/u?
vv = h/u
br = sp.numer(sp.together((P2(vv) + (vv/u)*P2(u) - (1 + vv/u)*F*h*(u + vv)**2).subs(A, C*h + F*h**2)))
print('bracket identity mod 2:', all(int(c) % 2 == 0 for c in sp.Poly(sp.expand(br), u, h, B, C, F).coeffs()))
dd = sp.numer(sp.together(sp.diff(h*P2(u)*P2(h/u), u) - h*B*(P2(vv) + (vv/u)*P2(u))))
print('d/du[h Psi(u)Psi(h/u)] == hB[Psi(v)+(v/u)Psi(u)] mod 2 ?:',
      all(int(c) % 2 == 0 for c in sp.Poly(sp.expand(dd), u, h, A, B, C, F).coeffs()))

# Leading order between two small points: u=w, v=kw, r=Lw, t=Mkw
k, L, M = sp.symbols('k L M')
small = {u: w, v: k*w, r: L*w, t: M*k*w}
dsm = sp.simplify(delta.subs(small, simultaneous=True))
ok('small delta', dsm - L*M*(1 - k)**2/(L - M*k**2))
wR = sp.together((w*R).subs(small, simultaneous=True))
lead = lead0(wR, w)
ok('wR leading order', lead + A*(L - M)*(L - M*k)/(L - M*k**2))

# Boundary branch slope l
l_claim = r*Psi(u)/(A*u) - u**2*(D*s + H)/A
c1 = sp.Poly(G, v, t)
slope = -c1.coeff_monomial(v)/c1.coeff_monomial(t)
ok('boundary slope l', slope - l_claim)

# Odd char 4-walk: leading-order system, actual (not reduced) equations, Jacobian at solution
l, n, s1, s2, hh, m, sig, g = sp.symbols('l n s1 s2 hh m sig g')
dl = lambda L_, M_, k_: L_*M_*(1 - k_)**2/(L_ - M_*k_**2)
Rl = lambda L_, M_, k_: -A*(L_ - M_)*(L_ - M_*k_)/(L_ - M_*k_**2)
eqs = [sig - (s1 + l) - dl(l, m, hh),          # edge a->b translation  (a=(z,lz,s1+l))
       Rl(l, m, hh),                           # edge a->b height
       (s2 + n) - sig - dl(m, n, g/hh),        # edge b->c translation (c=(gz,ngz,s2+n))
       Rl(m, n, g/hh)]                         # edge b->c height
h0 = (l - s2 + s1)/(l + s2 - s1)
sol = {m: l, hh: h0, g: l*h0/n, sig: s2 + l}
print('odd 4-walk: equations at solution:', [sp.cancel(e.subs(sol)) for e in eqs], flush=True)
Jm = sp.Matrix(eqs).jacobian([m, hh, sig, g])
detJ = sp.factor(sp.cancel(sp.together(Jm.subs(sol).det(method='berkowitz'))))
print('odd 4-walk Jacobian det at solution =', detJ)
# unchosen factors and legality at solution
print('  ab: L-Mk^2 =', sp.factor((l - m*hh**2).subs(sol)), ' unchosen L-Mk =', sp.factor((l - m*hh).subs(sol)))
print('  bc: k=g/h =', sp.factor((g/hh).subs(sol)), ' L-M =', sp.factor((m - n).subs(sol)),
      ' L-Mk^2 =', sp.factor((m - n*(g/hh)**2).subs(sol)))

# Char-2 5-walk: points a=(z,lz,s1+l), b=(hz,mhz,sig), c=(phz,Mphz,tau), d=(gz,ngz,s2+n)
p, MM, tau = sp.symbols('p MM tau')
eqs2 = [sig - (s1 + l) - dl(l, m, hh), Rl(l, m, hh),
        tau - sig - dl(m, MM, p), Rl(m, MM, p),
        (s2 + n) - tau - dl(MM, n, g/(p*hh)), Rl(MM, n, g/(p*hh))]
mval = s2 - s1   # char 2 solution
sol2 = {m: mval, MM: mval, hh: l/mval, g: p*l/n, sig: s1 + mval, tau: s2 + mval}
J2 = sp.Matrix(eqs2).jacobian([m, MM, hh, g, sig, tau]).subs(sol2)
J2 = J2.applyfunc(lambda x: sp.cancel(x)); det2 = sp.together(J2.det(method='berkowitz'))
nm, dn = sp.fraction(det2)
nm2 = sp.Poly(sp.expand(nm), l, n, s1, s2, p, A, modulus=2)
dn2 = sp.Poly(sp.expand(dn), l, n, s1, s2, p, A, modulus=2)
print('char2 5-walk: eqs at sol (numerators mod 2):',
      [sp.Poly(sp.expand(sp.numer(sp.together(e.subs(sol2)))), l, n, s1, s2, p, A, modulus=2).is_zero for e in eqs2])
print('char2 5-walk Jacobian numerator mod 2 nonzero:', not nm2.is_zero, ' denominator mod 2 nonzero:', not dn2.is_zero)
print('   numerator mod 2 =', nm2.as_expr() if len(nm2.terms()) < 12 else '(long)')

# ---------------- high degree (one-slice) ----------------
z = sp.symbols('z')
dd_ = sp.symbols('d')
random.seed(1)
def rand_poly(deg):
    mons = [(i, j, kk) for i in range(deg + 1) for j in range(deg + 1) for kk in range(deg + 1) if 0 < j + kk and i + j + kk <= deg]
    return sum(random.randint(-3, 3)*a_**i*b_**j*e_**kk for (i, j, kk) in mons)
for trial in range(2):
    Fpoly = 2*a_**2 + rand_poly(4)   # A=2, star f(s)=2 s^2, other terms in ideal (b,e)
    Aq = 2
    al = lambda a, b, e: Fpoly.subs({a_: a, b_: b, e_: e}, simultaneous=True)
    gapF, deltaF = height_gap(Fpoly)
    P = lambda m_, r_, u_: sp.expand(sp.cancel((al(m_, r_, -r_*u_) - Aq*m_**2)/r_))
    mm = s - r/u
    mp = s + delta - t/v
    Rh = -Aq*delta*(1/u + 1/v) - Aq*r/u**2 + Aq*t/v**2 - P(mm, r, u) + P(mp, t, v)
    print(f'HD trial {trial}: gap/R =', sp.cancel(sp.together(gapF/Rh)), flush=True)
    sub = {u: z, v: k*z, r: L*z, t: dd_*L*z}
    Eh = sp.together((k*(1 - dd_*k)*z*Rh).subs(sub, simultaneous=True))
    gs = sp.diff(Fpoly, b_).subs({a_: s, b_: 0, e_: 0}); hs = sp.diff(Fpoly, e_).subs({a_: s, b_: 0, e_: 0})
    ok(f'HD (*) E|z=0', lead0(Eh, z) + Aq*L*(k - dd_)*(1 - dd_))
    ok(f'HD (*) E|L=0', Eh.subs(L, 0) - k*(1 - dd_*k)*(1 - k)*hs*z**2)
    ok('HD P(m,0,u)=g-uh', P(s, r, u).subs(r, 0) - (gs - u*hs))
