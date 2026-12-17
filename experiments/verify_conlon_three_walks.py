"""Check the boundary expansion and sixth traces using direct endpoint collisions."""
from collections import Counter, defaultdict
from itertools import product, combinations

import numpy as np
import sympy as sp

from round11c_common import GF


def formal():
    u, r, v, t, z, h, c, d, p, b, m = sp.symbols("u r v t z h c d p b m")
    def F(u, r, v, t):
        return (r-t)*(r*v-t*u)-(u-v)*(r*u-t*v)*u*v
    def g(u, r, v, t):
        return (r-t)**2/(r*u-t*v)
    x = c*z+p*z**2
    y = d*h*z+b*(h*z)**2
    assert sp.expand(F(u,r,z,x)).coeff(z,1) == r**2-r*u*c-r*u**3
    assert sp.factor(F(z,x,h*z,y).expand().coeff(z,3)-h*(c-d)*(c-d*h)) == 0
    assert sp.factor(sp.diff(h*(c-d)*(c-d*h),h).subs(h,c/d)) != 0
    w = (c/d+m*z)*z
    y = d*w+b*w**2
    phi = t/v-r/u+g(u,r,z,x)+g(z,x,w,y)+g(w,y,v,t)
    assert sp.simplify(sp.series(phi,z,0,2).removeO()-2*c*(1/v-1/u)*z) == 0
    assert sp.factor(sp.discriminant(F(u,r,v,t),t) -
                     (u-v)**2*((r+u*v**2)**2+4*r*u**2*v)) == 0
    print("Boundary Taylor coefficients and discriminant OK")


def verify(q):
    K = GF(q)
    A, M, S, div = K.add, K.mul, K.sub, K.div
    U = list(product(range(1,q), repeat=2))
    # Build the lift via its points at each time, independently of F.
    hits = defaultdict(list)
    for i,(u,r) in enumerate(U):
        for s in range(q):
            a = S(s,div(r,u))
            e = K.neg[M[r][u]]
            slope = A[M[a][a]][e]
            intercept = M[S(M[s][s],slope)][u]
            for x in range(q):
                if x != u:
                    hits[x,A[M[x][a]][r],A[M[x][slope]][intercept],A[M[x][r]][e]].append((i,s))
    nbr = defaultdict(list)
    for group in hits.values():
        for (i,s),(j,t) in combinations(group,2):
            assert i != j
            if s == 0:
                nbr[i].append((j,t))
            if t == 0:
                nbr[j].append((i,s))
    n = len(U)
    walks = Counter()
    for i in range(n):
        for a, s in nbr[i]:
            assert (i,K.neg[s]) in nbr[a]
            for b, t in nbr[a]:
                for j, w in nbr[b]:
                    walks[i,j,A[A[s][t]][w]] += 1
    counts = Counter()
    for (i,j,_), number in walks.items():
        counts[i,j] += number
    z = sum(number**2 for number in counts.values())
    equal = sum(number**2 for number in walks.values())
    # Field coordinates are base-p digits. The low digit defines a
    # nontrivial additive character, including on GF(9).
    traces = []
    for xi in range(q):
        mat = np.zeros((n,n), dtype=complex)
        for i, row in nbr.items():
            for j, shift in row:
                mat[i,j] += np.exp(2j*np.pi*(M[xi][shift] % K.p)/K.p)
        assert np.allclose(mat.conj().T,mat)
        traces.append(np.linalg.norm(mat @ mat @ mat)**2)
    assert np.isclose(z,traces[0],rtol=1e-11)
    assert np.isclose(q*equal,sum(traces),rtol=1e-11)
    for k,xi in product(range(1,q),repeat=2):
        assert np.isclose(traces[xi],traces[M[M[k][k]][xi]],rtol=1e-11)
    print(f'q={q} Z={z} equal={equal} tr0={traces[0]:.0f} sum_traces={sum(traces):.0f} OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    formal()
    for q in (5,7,9,11,13,17,19):
        verify(q)
