"""N4: exceptional base points (sanity check, small q).  For each x0 (graph depends on x0 and H_loc),
sample base points, build the local graph without clique edges, report spectral statistics.
N5: off-diagonal 2-walk and 4-walk counts (hypotheses (DN), (SP) of the report), one base point."""
import sys, random
import numpy as np
import scipy.sparse as sps
from lg import *

def nonsq(p): return next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)

def graph(al, p, X0):
    I, J, n = formula_edges_fast(al, p, X0)
    keep = (I // p) != (J // p)
    I, J = I[keep], J[keep]
    A = sps.coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n)).tocsr()
    return (A + A.T).toarray()

def fields(p):
    n = nonsq(p); rng = random.Random(5)
    rq = {k: rng.randrange(1, p) for k in [(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2),(0,0,1)]}
    return {'e2-n a2': poly({(0,0,2):1,(2,0,0):-n}), 'rand quad': poly(rq), 'rq coeffs': rq,
            '-ab': poly({(1,1,0):-1}), 'alpha0': alpha0}

mode = sys.argv[1]
p = int(sys.argv[2])
F = fields(p)
if mode == 'census':
    rng = random.Random(3)
    print('random quadratic coefficients (a^i b^j e^k):', F['rq coeffs'])
    for name in ['e2-n a2', 'rand quad', '-ab', 'alpha0']:
        print('==', name)
        for x0 in range(p):
            stats = []
            for _ in range(2):
                X0 = (x0, rng.randrange(p), rng.randrange(p))
                M = graph(F[name], p, X0)
                w = np.linalg.eigvalsh(M)
                deg = M.sum(1)
                stats.append(f"e={int(M.sum()//2)} l1={w[-1]:.2f} l2={w[-2]:.2f} lmin={w[0]:.2f} m8={np.sum(w[:-1]**8)/p**8:.3f}")
            print(f"  x0={x0}: " + ' | '.join(stats), flush=True)
elif mode == 'walks':
    for name in ['e2-n a2', 'rand quad', '-ab']:
        X0 = (2, 3, 4)
        M = graph(F[name], p, X0)
        M2 = M @ M; M4 = M2 @ M2
        n = M.shape[0]
        off = ~np.eye(n, dtype=bool)
        print(f"{name} q={p} X0={X0}: max offdiag N2={M2[off].max():.0f}; max offdiag N4={M4[off].max():.0f} (q^2={p*p}); "
              f"#offdiag pairs N4>=3q: {int((M4[off] >= 3*p).sum())} of {n*(n-1)}; mean offdiag N4={M4[off].mean():.3f}; "
              f"sum N4^2 / q^8 = {np.sum(M4**2)/p**8:.3f}", flush=True)
