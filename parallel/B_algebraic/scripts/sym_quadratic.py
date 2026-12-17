"""S1: symbolic label lambda for a general quadratic alpha at a general base point."""
import sympy as sp
A,B,C,D,E,F,H,L1,L2,N0 = sp.symbols('A B C D E F H L1 L2 N0')
x0,y0,w0,u,r,s = sp.symbols('x0 y0 w0 u r s')
def alpha(a,b,e):
    return A*a**2+B*a*b+C*b**2+D*a*e+E*b*e+F*e**2+H*e+L1*a+L2*b+N0
bst = y0 - s*x0; est = w0 - bst*x0
b0 = alpha(s,bst,est)
m = s - r/u
xP = x0+u; yP = y0+s*u; wP = w0+bst*u
b2 = yP-m*xP; e2 = wP-b2*xP
lam = sp.together((b0-alpha(m,b2,e2))/r)
lam = sp.expand(sp.simplify(lam))
# local coefficients predicted: quadratic part Q o g_t with t=x0; H_loc affine
t = x0
At = A - B*t + C*t**2 + D*t**2 - E*t**3 + F*t**4   # placeholder, recomputed below
a_,b_,e_ = sp.symbols('a_ b_ e_')
Qloc = sp.expand(alpha(a_, b_ + t*a_ - y0, e_ + t*(2*b_ + t*a_ - y0) - w0))  # alpha o tau^{-1}?
# try both directions and read local coefficients
def coeffs(expr):
    P = sp.Poly(expr, a_, b_, e_)
    g = lambda i,j,k: P.coeff_monomial(a_**i*b_**j*e_**k)
    return dict(A=g(2,0,0),B=g(1,1,0),C=g(0,2,0),D=g(1,0,1),E=g(0,1,1),F=g(0,0,2),H=g(0,0,1))
for sign in [1,-1]:
    tt = sign*t
    Ql = sp.expand(alpha(a_, b_ + tt*a_ - sign*y0, e_ + tt*(2*b_ + tt*a_ - 2*sign*y0) - sign*w0))
    c = coeffs(Ql)
    zeta = 2*c['A']/u - c['B'] + c['D']*u
    phi = c['A']/u**2 - c['B']/u + c['C'] + c['D'] - c['E']*u + c['F']*u**2
    pred = s*zeta - r*phi + c['H']*u
    diff = sp.simplify(lam - pred)
    print('sign', sign, ' lambda - predicted =', sp.factor(diff))

# local coefficients (sign -1 convention), with corrected H
sign=-1; tt=-t
Ql = sp.expand(alpha(a_, b_ + tt*a_ + y0, e_ + tt*(2*b_ + tt*a_ + 2*y0) + w0))
c = coeffs(Ql)
Hloc = sp.expand(c['H'] + 2*F*x0*y0)
zeta = 2*c['A']/u - c['B'] + c['D']*u
phi = c['A']/u**2 - c['B']/u + c['C'] + c['D'] - c['E']*u + c['F']*u**2
pred = s*zeta - r*phi + Hloc*u
diff = sp.factor(sp.simplify(lam - pred))
num = sp.numer(sp.together(diff))
print('remaining diff =', diff)
print('deg of remainder numerator in u:', sp.Poly(sp.expand(num), u).degree(), ' (<=1 over u means coboundary+const)')
for k in ['A','B','C','D','E','F']:
    print(f'  {k}_loc =', sp.factor(c[k]))
print('  H_loc =', sp.factor(Hloc))
