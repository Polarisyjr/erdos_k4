"""Referee E: exact/bounded independence numbers of K^4-built local graphs (scipy milp / HiGHS).
usage: python e4_mis.py q timelimit name1,name2,...  (names as in e2_walks.families)"""
import sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from gf import GF
from local_k4 import build_local, local_poly, local_coeffs, Psi
from e2_walks import families

def mis(nv, edges, tl):
    if not edges:
        return nv, nv, 'trivial'
    Acon = lil_matrix((len(edges), nv))
    for k, (i, j) in enumerate(edges):
        Acon[k, i] = 1; Acon[k, j] = 1
    res = milp(c=-np.ones(nv), constraints=LinearConstraint(Acon.tocsr(), -np.inf, 1),
               integrality=np.ones(nv), bounds=Bounds(0, 1), options={'time_limit': tl, 'disp': False})
    lb = int(round(-res.fun)) if res.x is not None else 0
    ub = -res.mip_dual_bound if getattr(res, 'mip_dual_bound', None) is not None else float('nan')
    return lb, ub, res.status

def main():
    q = int(sys.argv[1]); tl = float(sys.argv[2]); names = sys.argv[3].split(',')
    K = GF(q)
    fam = families(K)
    for name in names:
        al = fam[name]
        for X in [(0, 0, 0, 0), (1, 2 % q, 3 % q, 1)]:
            verts, idx, edges, badq = build_local(al, X, check_quads=False)
            c = local_coeffs(local_poly(al, X[0], X[1], X[3]))
            nv = len(verts)
            full = [(i, j) for (i, j, two) in edges]
            t0 = time.time()
            lb, ub, st = mis(nv, full, tl)
            keep = [i for i, (u, r, s) in enumerate(verts) if Psi(K, c, u) != 0]
            pos = {i: k for k, i in enumerate(keep)}
            four = [(pos[i], pos[j]) for (i, j, two) in edges if not two and i in pos and j in pos]
            lb2, ub2, st2 = mis(len(keep), four, tl)
            print(f'q={q} [{name}] X={X} |V|={nv}=q(q-1)^2  alpha(G_X full) in [{lb},{ub:.1f}] (status {st}); '
                  f'lemma graph n={len(keep)} alpha in [{lb2},{ub2:.1f}] (status {st2}); '
                  f'ratio full/|V|={lb/nv:.3f}, 3(q-1)^2={3*(q-1)**2}, (q-1)^2={(q-1)**2}  [{time.time()-t0:.0f}s]', flush=True)

if __name__ == '__main__':
    main()
