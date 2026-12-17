"""Round 12: exact generalized-pentagon parameters of order (q-1,q-1) vs. the AG(4,q) count.

Checks (sympy, exact):
  * SRG parameters of the collinearity graph of a hypothetical GP(s,s), s=q-1.
  * eigenvalues r,s' = (q-1)phi-1, -(q-1)/phi-1 ; real multiplicities f,g; f-g irrational
    unless q=2  (Feit-Higman for n=5 via the SRG route).
  * Krein conditions and absolute bound hold for the real (non-integral) parameters.
  * Moore count v_pent = q^4-3q^3+4q^2-2q+1 and the excess delta = q^4 - v_pent.
  * leading constants of the trivial bound: u_max(q) from the quadratic in conlon_path_bounds.md,
    split into Moore-excess and triangle contributions.
"""
import sympy as sp

q = sp.symbols('q', positive=True)
s = q - 1
k = (s + 1) * s            # point-graph degree, t+1 = q lines per point
lam = s - 1
mu = 1
v = 1 + k + k * (k - lam - 1) / mu
v = sp.expand(v)
print("v_pent =", sp.factor(v), "=", sp.expand(v))
print("q^4 - v_pent =", sp.expand(q**4 - v))
disc = sp.expand((lam - mu)**2 + 4 * (k - mu))
print("discriminant =", sp.factor(disc))
r1 = ((lam - mu) + sp.sqrt(5) * (q - 1)) / 2
r2 = ((lam - mu) - sp.sqrt(5) * (q - 1)) / 2
phi = (1 + sp.sqrt(5)) / 2
assert sp.simplify(r1 - ((q - 1) * phi - 1)) == 0
assert sp.simplify(r2 - (-(q - 1) / phi - 1)) == 0
# check roots
for r in (r1, r2):
    assert sp.simplify(r**2 - (lam - mu) * r - (k - mu)) == 0
f = sp.simplify(((v - 1) * (-r2) - k) / (r1 - r2))
g = sp.simplify(v - 1 - f)
print("f =", sp.simplify(f))
print("g =", sp.simplify(g))
fg = sp.simplify(f - g)
print("f-g =", sp.factor(sp.simplify(fg)), "   (irrational unless numerator vanishes)")
num = sp.expand(2 * k + (v - 1) * (lam - mu))
print("2k+(v-1)(lam-mu) =", sp.factor(num), "; zero only at q=2:", sp.solve(num, q))
print("asymptotic f/v ->", sp.limit(f / v, q, sp.oo), "=", sp.nsimplify(sp.limit(f / v, q, sp.oo)),
      "numeric", sp.N(sp.limit(f / v, q, sp.oo)))

print("\nKrein / absolute bound for real parameters, q=3..2000 (sampled):")
bad = []
for qq in list(range(3, 60)) + [101, 257, 1009, 2003]:
    sub = {q: qq}
    K, R, S, V, F, G = [sp.N(x.subs(sub), 50) for x in (k, r1, r2, v, f, g)]
    k1 = (R + 1) * (K + R + 2 * R * S) - (K + R) * (S + 1)**2      # must be <= 0
    k2 = (S + 1) * (K + S + 2 * R * S) - (K + S) * (R + 1)**2      # must be <= 0
    ab1 = V - F * (F + 3) / 2
    ab2 = V - G * (G + 3) / 2
    if not (k1 <= 0 and k2 <= 0 and ab1 <= 0 and ab2 <= 0 and F > 0 and G > 0):
        bad.append(qq)
    if qq in (3, 5, 11, 101, 2003):
        print(f"  q={qq}: v={int(V)} f={float(F):.3f} g={float(G):.3f} Krein1={float(k1):.3e} Krein2={float(k2):.3e} "
              f"abs: v-f(f+3)/2={float(ab1):.3e}")
print("  failures:", bad)

# trivial bound constants
print("\nTrivial bound: u^2 - u/q <= (1-q^-4)/(1-5/q+7/q^2); expansion of u_max:")
u = sp.symbols('u')
eps = sp.symbols('eps', positive=True)
# substitute q = 1/eps and expand
expr = (1 - eps**4) / (1 - 5 * eps + 7 * eps**2)
umax = (eps + sp.sqrt(eps**2 + 4 * expr)) / 2
print("  u_max =", sp.series(umax, eps, 0, 3))
# triangle-free version: coefficient (q-1)^2 instead of q^2-5q+7
expr0 = (1 - eps**4) / (1 - eps)**2
umax0 = (eps + sp.sqrt(eps**2 + 4 * expr0)) / 2
print("  triangle-free u_max =", sp.series(umax0, eps, 0, 3))
# regular triangle-free Moore-type: d(d-1)(q-1)^2 + d(q-1) + 1 <= q^4
d = sp.symbols('d')
sol = sp.solve(sp.Eq(d * (d - 1) * (q - 1)**2 + d * (q - 1) + 1, q**4), d)
for so in sol:
    ser = sp.series(so.subs(q, 1 / eps), eps, 0, 2)
    print("  regular girth-10 Moore degree d_max ~", ser)
for qq in (2, 3, 4, 5, 7, 8, 9, 11, 13):
    um = float(umax.subs(eps, sp.Rational(1, qq)))
    print(f"  q={qq}: trivial bound M <= {um:.4f} q^4 = {um*qq**4:.1f}")
