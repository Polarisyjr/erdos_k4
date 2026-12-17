"""V2: (a) edges(alpha, X0) == edges(alpha_loc, origin) with local coefficients of S1;
(b) closed-form quadratic retention rule (report eq. (Q)) == formula graph."""
import random
import numpy as np
from lg import *

def loc(c, X0, p):
    A,B,C,D,E,F,H = c; x0,y0,w0 = X0
    return [(A - B*x0 + (C+D)*x0**2 - E*x0**3 + F*x0**4) % p, (B - 2*(C+D)*x0 + 3*E*x0**2 - 4*F*x0**3) % p,
            (C - 2*E*x0 + 4*F*x0**2) % p, (D - E*x0 + 2*F*x0**2) % p, (E - 4*F*x0) % p, F % p,
            (H + E*y0 + 2*F*w0 - 2*F*x0*y0) % p]

def field(c):
    A,B,C,D,E,F,H = c
    return poly({(2,0,0):A,(1,1,0):B,(0,2,0):C,(1,0,1):D,(0,1,1):E,(0,0,2):F,(0,0,1):H})

def rule_edges(c, p):
    A,B,C,D,E,F,H = c
    inv = inv_table(p)
    zeta = lambda u: (2*A*inv[u] - B + D*u) % p
    phi = lambda u: (A*inv[u]**2 - B*inv[u] + C + D - E*u + F*u*u) % p
    Es = set()
    for u in range(1,p):
        for r in range(1,p):
            if zeta(u) == 0:
                for s1 in range(p):
                    for s2 in range(s1+1,p):
                        Es.add((vidx(p,u,r,s1), vidx(p,u,r,s2)))
            for v in range(1,p):
                for t in range(1,p):
                    D0 = (r*u - t*v) % p
                    if v == u or t == r or D0 == 0: continue
                    dl = (t*inv[v] - r*inv[u] + (r-t)**2*inv[D0]) % p
                    for s in range(p):
                        s2 = (s+dl) % p
                        lhs = (H*(u-v) + D*(s*u - s2*v)) % p
                        rhs = (dl*(A*(inv[u]+inv[v]) - B) + r*phi(u) - t*phi(v)) % p
                        if lhs == rhs:
                            i, j = vidx(p,u,r,s), vidx(p,v,t,s2)
                            Es.add((min(i,j), max(i,j)))
    return Es

rng = random.Random(7); ok = 0; tot = 0
for p in [5,7,11]:
    for trial in range(4 if p < 11 else 2):
        c = [rng.randrange(p) for _ in range(7)]
        if trial == 0: c[3] = 0  # include a D=0 case
        X0 = tuple(rng.randrange(p) for _ in range(3))
        I,J,_ = formula_edges_fast(field(c), p, X0)
        E1 = set(zip(np.minimum(I,J).tolist(), np.maximum(I,J).tolist()))
        I,J,_ = formula_edges_fast(field(loc(c,X0,p)), p, (0,0,0))
        E2 = set(zip(np.minimum(I,J).tolist(), np.maximum(I,J).tolist()))
        E3 = rule_edges(loc(c,X0,p), p)
        tot += 1; ok += (E1 == E2 == E3)
        print(p, c, X0, len(E1), len(E2), len(E3), E1 == E2 == E3)
print(f'V2 summary {ok}/{tot}')
