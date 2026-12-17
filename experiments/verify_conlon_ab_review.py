"""Exact identities for the odd-characteristic A/B review. No agent code imports."""
import sympy as sp

u, r, s, v, t, z, L, M, k = sp.symbols("u r s v t z L M k")
A, B, C, D, E, F, H = sp.symbols("A B C D E F H")


def check(expr):
    assert sp.cancel(expr) == 0, expr


def field(a, b, e):
    return A*a**2+B*a*b+C*b**2+D*a*e+E*b*e+F*e**2+H*e


def psi(a):
    return field(1, -a, a**2)-H*a**2


def shift(u, r, v, t):
    return t/v-r/u+(r-t)**2/(r*u-t*v)


def rule(u, r, s, v, t):
    delta = shift(u, r, v, t)
    return ((H+D*s)*(u-v)-delta*(A/u+A/v-B+D*v)
            - r*psi(u)/u**2+t*psi(v)/v**2)


def main():
    # Compare R with the two actual heights at the purported intersection.
    w = (r*u-t*v)/(r-t)
    def height(u, r, s):
        return u*field(s, 0, 0)+(w-u)*field(s-r/u,r,-r*u)
    diff = height(u,r,s)-height(v,t,s+shift(u,r,v,t))
    R = rule(u,r,s,v,t)
    check(diff-r*t*(v-u)/(r-t)*R)
    check(R.subs(t,r)+(u-v)*(D*r-D*s*u-E*r*u+F*r*u*(u+v)-H*u)/u)
    G = sp.cancel(R*u*v*(r*u-t*v))
    check(G.coeff(t,2)+u*psi(v))
    check(G.subs(v,0)-A*u*t*(r-t))
    check(G.subs(t,0)+r*v*(r*psi(u)-(D*s+H)*u**2*(u-v)))
    print("Heights, legality test, leading and boundary coefficients OK")

    Q = sp.cancel(sp.discriminant(G,t)/(u-v)**2)
    assert sp.degree(Q,v) <= 4 and sp.degree(Q,s) <= 2
    check(Q.subs(v,0)-A**2*r**2)
    check(Q.coeff(s,2)-D**2*u**2*v**4)
    check(Q.coeff(v,1).coeff(s,1)-4*A*D*r*u**2)
    check(Q.coeff(v,1).coeff(H,1)-4*A*r*u**2)
    beta = Q.coeff(v,1)/(2*A*r)
    gamma = (Q.coeff(v,2)-beta**2)/(2*A*r)
    check(sp.expand(gamma).coeff(s,2)+2*D**2*u**4/(A*r))
    check(sp.expand(gamma).coeff(H,2)+2*u**4/(A*r))
    print("Discriminant obstruction for D != 0 and for H/r OK")

    delta = sp.cancel(shift(z,L*z,k*z,M*k*z))
    lead = sp.cancel(z*rule(z,L*z,s,k*z,M*k*z)).subs(z,0)
    check(delta-L*M*(1-k)**2/(L-M*k**2))
    check(lead+A*(L-M)*(L-M*k)/(L-M*k**2))
    check(delta.subs(M,L)-L*(1-k)/(1+k))
    check(delta.subs(M,L/k)-L*(1-k)/k)
    # Substitution h=g/(m/n) gives triangular branch equations.
    ell, n, h, m, g, sigma, a, b = sp.symbols("ell n h m g sigma a b")
    eqs = sp.Matrix([m-ell, m*h-n*g, sigma-b-ell,
                     b-a-ell*(1-h)/(1+h)])
    h0 = (ell-b+a)/(ell+b-a)
    sol = {h:h0, m:ell, g:ell*h0/n, sigma:b+ell}
    for e in eqs:
        check(e.subs(sol))
    check(eqs.jacobian([m,g,sigma,h]).det()+2*ell*n/(1+h)**2)
    print("Both small-edge branches, solution, reduced Jacobian OK")

    x, y, w0, a, b, e = sp.symbols("x y w0 a b e")
    moved = field(a,b-x*a+y,e-2*x*b+x**2*a+w0-x*y).expand()
    check(moved.coeff(a,2)-psi(x))
    check(moved.coeff(a,1).coeff(e,1)-(D-E*x+2*F*x**2))
    print("Time-dependent coefficients OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
