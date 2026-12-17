# Closed form: alpha_kappa(a,b,e) = a^2 - (1+kappa) (b^2/e)^2 (be != 0), a^2 elsewhere.
# Prediction (report section 4.4): its origin star is s^2 (non-flat), its labels are lambda = 2s/u + kappa r/u^2,
# so the origin is EMPTY iff t = kappa r/u^2 satisfies the clique-level condition. Check directly in K^4.
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import EXP
sys.path.insert(0, EXP)
from round11a_core import Geometry
for q, kappas in [(7, range(1, 7)), (11, range(1, 11)), (13, range(1, 13))]:
    G = Geometry(q)
    res = []
    for k in kappas:
        T = np.zeros((q, q, q), dtype=np.int64)
        for a in range(q):
            for b in range(q):
                for e in range(q):
                    v = a * a
                    if b and e:
                        v -= (1 + k) * pow(b * b * pow(e, q - 2, q), 2, q)
                    T[a, b, e] = v % q
        (groups, types), = G.collision_data(T, which=[0])
        res.append((k, len(groups)))
    print(f"q={q}: (kappa, #quadrilateral far-point collisions at origin): {res}", flush=True)
