"""N7: exploratory scan (heuristic indicators only) of degree-3 fields: does the local graph at a generic
base point look 'nondegenerate' (no repeated top eigenvalue, m8 = sum_{i>=2} l_i^8/q^8 small)?"""
import sys, random
import numpy as np, scipy.sparse as sps
from lg import *
def G(al, p, X0):
    I, J, n = formula_edges_fast(al, p, X0)
    k = (I // p) != (J // p); I, J = I[k], J[k]
    A = sps.coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n)).tocsr(); return (A + A.T).toarray()
for p in [int(a) for a in sys.argv[1].split(',')]:
    rng = random.Random(11)
    X0 = (3, 5, 2)
    rc_ab = {(i,j,0): rng.randrange(1,p) for i in range(4) for j in range(4) if i+j == 3}
    rc_e = {(i,j,k): rng.randrange(1,p) for i in range(4) for j in range(4) for k in range(4) if i+j+k == 3}
    F = {'a3 (III)': poly({(3,0,0):1}), 'a3+e (II)': poly({(3,0,0):1,(0,0,1):1}), 'b2-ae+a3 (I)': poly({(0,2,0):1,(1,0,1):-1,(3,0,0):1}),
         'a2b': poly({(2,1,0):1}), 'b3': poly({(0,3,0):1}), 'rand cubic in (a,b)': poly(rc_ab), 'rand cubic in (a,b)+e': poly({**rc_ab, (0,0,1):1}),
         'rand cubic (a,b,e)': poly(rc_e), 'b2e (e-quadratic)': poly({(0,2,1):1}), 'ae^2': poly({(1,0,2):1})}
    for name, al in F.items():
        M = G(al, p, X0); w = np.linalg.eigvalsh(M)
        print(f"q={p} {name:24s} e={int(M.sum()//2)} l1={w[-1]:.2f} l2={w[-2]:.2f} l3={w[-3]:.2f} lmin={w[0]:.2f} m8={np.sum(w[:-1]**8)/p**8:.3f}", flush=True)
