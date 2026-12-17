"""Referee A: fast truncated-power-series check of the boundary branch (Sec.5.1-5.2), using the
true F (not an ansatz). Arithmetic in Q(u,r,v,t)[[z]] truncated at z^ORD."""
import sympy as sp
u, r, v, t, z = sp.symbols('u r v t z')
ORD = 4
def trunc(e, n=ORD):
    e = sp.expand(e)
    return sum(sp.simplify(e.coeff(z, k)) * z**k for k in range(n))
def inv_unit(e, n=ORD):
    e = trunc(e, n); c0 = e.coeff(z, 0); assert c0 != 0
    w = sp.expand(1 - e / c0); res = 1; p = 1
    for _ in range(1, n):
        p = trunc(p * w, n); res += p
    return trunc(res / c0, n)
def F(U, R, V, T): return (R - T)*(R*V - T*U) - (U - V)*(R*U - T*V)*U*V
# branch x(z) on C_i: solve F(u,r,z,x)=0 order by order
xs = sp.symbols('x1:6')
X = sum(xs[k]*z**(k+1) for k in range(ORD+1)); sol = {}
ser = sp.expand(F(u, r, z, X))
for k in range(1, ORD+2):
    co = sp.expand(ser.coeff(z, k).subs(sol)); sol[xs[k-1]] = sp.solve(co, xs[k-1])[0]
X = sp.expand(X.subs(sol)); c = sp.simplify(sol[xs[0]])
ys = sp.symbols('y1:6'); w = sp.symbols('w')
Y = sum(ys[k]*w**(k+1) for k in range(ORD+1)); sol = {}
ser = sp.expand(F(v, t, w, Y))
for k in range(1, ORD+2):
    co = sp.expand(ser.coeff(w, k).subs(sol)); sol[ys[k-1]] = sp.solve(co, ys[k-1])[0]
Y = sp.expand(Y.subs(sol)); d = sp.simplify(sol[ys[0]])
print("c =", c, "  d =", d)
assert sp.simplify(c - (r/u - u**2)) == 0 and sp.simplify(d - (t/v - v**2)) == 0
print("OK   linear coefficients c=r/u-u^2, d=t/v-v^2 (sign consistent with paper)")
hs = sp.symbols('h0:4')
H = hs[0] + hs[1]*z + hs[2]*z**2
Yb = sp.expand(Y.subs(w, H*z))
Fab = sp.expand(F(z, X, H*z, Yb))
co3 = sp.factor(Fab.coeff(z, 3))
print("z^3 coeff:", co3)
assert sp.simplify(co3 - hs[0]*(c - d)*(c - d*hs[0])) == 0
print("OK   z^3 coefficient = h(c-d)(c-dh)")
assert all(sp.simplify(Fab.coeff(z, k)) == 0 for k in range(3))
h0 = c/d
co4 = sp.expand(Fab.coeff(z, 4).subs(hs[0], h0)); h1 = sp.solve(co4, hs[1]); assert len(h1) == 1
co5 = sp.expand(Fab.coeff(z, 5).subs({hs[0]: h0, hs[1]: h1[0]})); h2 = sp.solve(co5, hs[2]); assert len(h2) == 1
sub = {hs[0]: h0, hs[1]: sp.simplify(h1[0]), hs[2]: sp.simplify(h2[0])}
Hz = H.subs(sub); Ybz = trunc(Y.subs(w, Hz*z), ORD+2)
Xt = trunc(X, ORD+2)
chk = trunc(F(z, Xt, Hz*z, Ybz), 6)
print("OK   F(a,b)=O(z^6) on branch:", all(sp.simplify(chk.coeff(z, k)) == 0 for k in range(6)))
# Phi pieces
# g(i,a)
num = trunc((r - Xt)**2); den = trunc(r*u - Xt*z)
g1 = trunc(num*inv_unit(den), 2)
# g(b,j): b=(Hz z, Ybz)
num = trunc((Ybz - t)**2); den = trunc(Ybz*Hz*z - t*v)
g3 = trunc(num*inv_unit(den), 2)
# g(a,b): numerator (x-y)^2, denominator x z - y H z ; both start at known orders
diff = trunc(Xt - Ybz, 4)
print("x-y low coefficients:", [sp.simplify(diff.coeff(z, k)) for k in range(3)])
den2 = trunc(Xt*z - Ybz*Hz*z, 5)
print("middle ru-tv coefficients:", [sp.simplify(den2.coeff(z, k)) for k in range(3)],
      " expected c(1-h0) =", sp.simplify(c*(1 - h0)))
# g(a,b) = diff^2/den2 : diff=O(z^2), den2 = z^2*(unit) -> O(z^2)
Phi_low = sp.simplify(t/v - r/u + g1 + g3)  # g(a,b)=O(z^2)
print("Phi through z^1 (g(a,b)=O(z^2) omitted):", sp.factor(Phi_low))
assert sp.simplify(Phi_low - 2*c*(1/v - 1/u)*z) == 0
print("OK   Phi = 2c(1/v-1/u) z + O(z^2)")
