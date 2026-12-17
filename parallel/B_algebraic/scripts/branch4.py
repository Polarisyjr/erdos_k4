"""S6: formal boundary branch of the 4-walk fibre x -> a -> b -> c -> y (general local quadratic),
and of the P1 base 3-walk fibre x -> a -> b -> k*y.  Exact rational arithmetic at random endpoints.

Branch (report section 3.3):  a = (z, T_a(z), s_a(z)) on N(x) through the boundary point (0,0);
c = (w, T_c(w), s_c(w)) on N(y), w = g z;  b = (h z, m h z, sigma);
a~b on the 'equal slope' leading branch (m -> kappa_x), b~c on the 'equal r' leading branch
(m h -> kappa_y g).  Unknown series h, g, m, sigma in z are solved order by order; at order 0 the
closed form h0 = (kx - (sy - sx))/(kx + (sy - sx)), g0 = kx h0 / ky, m0 = kx, sigma0 = sy + kx is checked;
at orders >= 1 the linear system is solved (its matrix = the leading Jacobian, checked invertible).
Finally r_b - r_c is shown to be a nonzero series (legality r != t)."""
import sys, random
import sympy as sp

z = sp.Symbol('z')

def make(coef):
    A, B, C, D, E, F, H = [sp.Rational(x) for x in coef]
    def phi(x): return A/x**2 - B/x + C + D - E*x + F*x**2
    def delta(u, r, v, t): return r*t*(u - v)**2/(u*v*(r*u - t*v))
    def R(u, r, s, v, t):
        s2 = s + delta(u, r, v, t)
        return H*(u - v) + D*(s*u - s2*v) - delta(u, r, v, t)*(A*(1/u + 1/v) - B) - r*phi(u) + t*phi(v)
    def kappa(u, r, s):
        Psi = A - B*u + (C + D)*u**2 - E*u**3 + F*u**4
        return r*Psi/(A*u) - u**2*(D*s + H)/A
    return A, R, delta, kappa

def bracket(coef):
    A, B, C, D, E, F, H = [sp.Rational(x) for x in coef]
    def Gb(u, r, s, v, t):
        return (A*r**2*v - A*r*t*u - A*r*t*v + A*t**2*u - B*r**2*u*v + 2*B*r*t*u*v - B*t**2*u*v + C*r**2*u**2*v
                - C*r*t*u**2*v - C*r*t*u*v**2 + C*t**2*u*v**2 + D*r**2*u**2*v - D*r*s*u**3*v + D*r*s*u**2*v**2
                - 3*D*r*t*u*v**2 + D*r*t*v**3 + D*s*t*u**2*v**2 - D*s*t*u*v**3 + D*t**2*u*v**2 - E*r**2*u**3*v
                + 2*E*r*t*u**2*v**2 - E*t**2*u*v**3 + F*r**2*u**4*v - F*r*t*u**3*v**2 - F*r*t*u**2*v**3
                + F*t**2*u*v**4 - H*r*u**3*v + H*r*u**2*v**2 + H*t*u**2*v**2 - H*t*u*v**3)
    return Gb

def curve_series(Gb, delta, x, var, N, kap):
    """Power series t(var) on N(x) through (0,0) by Newton iteration on the cleared polynomial Gb."""
    u, r, s = x
    t = sp.Symbol('tt')
    g = sp.expand(Gb(u, r, s, var, t))
    gt = sp.diff(g, t)
    T = kap*var
    for _ in range(N + 1):
        T = sp.expand(T - sp.series(g.subs(t, T)/gt.subs(t, T), var, 0, N + 1).removeO())
        T = sum(sp.expand(T).coeff(var, k)*var**k for k in range(N + 1))
    assert sp.simplify(sp.expand(T).coeff(var, 1) - kap) == 0, 'tangent mismatch'
    res = sp.series(g.subs(t, T), var, 0, N + 1).removeO()
    assert sp.expand(res) == 0, 'series does not solve the curve'
    sprime = sp.series(s + delta(u, r, var, T), var, 0, N).removeO()
    return T, sp.expand(sprime)

def run(coef, seed, N=3, verbose=True):
    rnd = random.Random(seed)
    A, R, delta, kappa = make(coef)
    q = lambda: sp.Rational(rnd.randint(-40, 40) or 7, rnd.randint(1, 13))
    x = (q(), q(), q()); y = (q(), q(), q())
    kx, ky = kappa(*x), kappa(*y)
    Gb = bracket(coef)
    Ta, sa = curve_series(Gb, delta, x, z, N + 1, kx)
    hs = sp.symbols('h0:%d' % (N + 1)); gs = sp.symbols('g0:%d' % (N + 1))
    ms = sp.symbols('m0:%d' % (N + 1)); ss = sp.symbols('S0:%d' % (N + 1))
    h = sum(hs[i]*z**i for i in range(N + 1)); g = sum(gs[i]*z**i for i in range(N + 1))
    m = sum(ms[i]*z**i for i in range(N + 1)); sig = sum(ss[i]*z**i for i in range(N + 1))
    w = sp.Symbol('w')
    Tc_w, sc_w = curve_series(Gb, delta, y, w, N + 1, ky)
    Tc = sp.expand(Tc_w.subs(w, g*z)); sc = sp.expand(sc_w.subs(w, g*z))
    ua, ra = z, Ta
    ub, rb = h*z, m*h*z
    uc, rc = g*z, Tc
    eqs = [z*R(ua, ra, sa, ub, rb),                 # retention a~b (scaled)
           sig - sa - delta(ua, ra, ub, rb),          # translation a~b
           z*R(ub, rb, sig, uc, rc),                  # retention b~c (scaled)
           sc - sig - delta(ub, rb, uc, rc)]          # translation b~c
    # closed-form order-0 solution
    dS = y[2] - x[2]
    h0 = (kx - dS)/(kx + dS); g0 = kx*h0/ky; m0 = kx; s0 = y[2] + kx
    sol = {hs[0]: h0, gs[0]: g0, ms[0]: m0, ss[0]: s0}
    unknowns = [hs, gs, ms, ss]
    ser = [sp.series(sp.together(e), z, 0, N + 1).removeO() for e in eqs]
    lead = [sp.simplify(sp.expand(e).coeff(z, 0).subs(sol)) for e in ser]
    ok0 = all(l == 0 for l in lead)
    J = sp.Matrix([[sp.diff(sp.expand(e).coeff(z, 0), U[0]) for U in unknowns] for e in ser]).subs(sol)
    detJ = sp.simplify(J.det())
    for k in range(1, N + 1):
        lin = [sp.expand(sp.expand(e).coeff(z, k).subs(sol)) for e in ser]
        vars_k = [U[k] for U in unknowns]
        sk = sp.solve(lin, vars_k, dict=True)
        assert len(sk) == 1, ('order', k, sk)
        sol.update(sk[0])
    diff_r = sp.expand((rb - rc).subs(sol))
    diff_r = sp.series(diff_r, z, 0, N + 1).removeO()
    first_nz = next((k for k in range(N + 1) if sp.simplify(diff_r.coeff(z, k)) != 0), None)
    res = dict(kx=kx, ky=ky, h0=h0, g0=g0, ok0=ok0, detJ=detJ, rdiff_order=first_nz,
               legal=(h0 not in (0, 1, -1)) and g0 != h0 and kx != ky and kx != 0 and ky != 0)
    if verbose:
        print(f"coef={coef} seed={seed}: kappa_x={kx}, kappa_y={ky}, h0={h0}, g0={g0}; order0 closed form ok={ok0}; "
              f"det J0={detJ}; first nonzero order of r_b-r_c: {first_nz}; leading legality={res['legal']}", flush=True)
    return res

if __name__ == '__main__':
    cases = {
        'P1 (c=3): b2-ae+3a2':        (3, 0, 1, -1, 0, 0, 0),
        'a2+e':                       (1, 0, 0, 0, 0, 0, 1),
        'e2-5a2 at x0=1 (local)':     None,
        'random quadratic':           (2, -3, 5, 7, -1, 4, 6),
        'b2-ae+(1/2)a2':              (sp.Rational(1, 2), 0, 1, -1, 0, 0, 0),
        'T1 -ab+a2 (expected FAIL)':  (1, -1, 0, 0, 0, 0, 0),
        'alphaQ+a2 with H':           (1, 0, 1, -1, 0, 0, 2),
    }
    # local coefficients of e^2 - 5 a^2 at x0 = 1, y0 = w0 = 0 (formulas of S1)
    Ac, Bc, Cc, Dc, Ec, Fc, Hc = -5, 0, 0, 0, 0, 1, 0; x0 = 1
    cases['e2-5a2 at x0=1 (local)'] = (Ac - Bc*x0 + (Cc+Dc)*x0**2 - Ec*x0**3 + Fc*x0**4, Bc - 2*(Cc+Dc)*x0 + 3*Ec*x0**2 - 4*Fc*x0**3,
                                       Cc - 2*Ec*x0 + 4*Fc*x0**2, Dc - Ec*x0 + 2*Fc*x0**2, Ec - 4*Fc*x0, Fc, Hc)
    for name, coef in cases.items():
        print('==', name)
        for seed in (1, 2):
            try:
                run(coef, seed, N=2)
            except AssertionError as ex:
                print('   branch construction failed:', ex)
