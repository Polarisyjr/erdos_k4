# Round 10a: are the star classes {s = const} the only maximum independent sets of the Wenger
# closure graph Gbar (two-time cliques + four-time matchings)?  If yes, the proper q-colourings of
# Gbar are exactly lambda = pi(s), i.e. the full labellings for b0 = 0 are exactly the "pencil"
# labellings of Theorem 1 (up to the coboundary beta/u for affine b0).  Relevant for the stability
# step (next step 1 of the round 10a note).
# ILP (HiGHS): maximise |I| over independent sets of Gbar (clique rows for the two-time cliques,
# edge rows for four-time edges) with |I cap {s = s0}| <= (q-1)^2 - 1 for every s0.
# Usage: /tmp/r10a_venv/bin/python round10a_colorings.py q1,q2 timelimit
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round9b_local_graph import build  # noqa: E402


def run(q, tl):
    F, V, E = build(q)
    A, M, neg = F.A, F.M, F.neg
    n = len(V)
    s, x, m = V.T
    r = M[A[s, neg[m]], x]
    clique = x * q + r
    four = E[E[:, 4] != E[:, 5]]
    rows, cols = [], []
    k = 0
    for a, b in four[:, :2]:
        rows += [k, k]
        cols += [a, b]
        k += 1
    for c in np.unique(clique):
        mem = np.nonzero(clique == c)[0]
        rows += [k] * len(mem)
        cols += mem.tolist()
        k += 1
    Ag = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, n))
    St = sp.csr_matrix((np.ones(n), (s, np.arange(n))), shape=(q, n))
    out = []
    for extra in [False, True]:
        cons = [LinearConstraint(Ag, -np.inf, 1)]
        if extra:
            cons.append(LinearConstraint(St, -np.inf, (q - 1) ** 2 - 1))
        t0 = time.time()
        res = milp(c=-np.ones(n), constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1),
                   options={"time_limit": tl})
        val = -res.fun if res.x is not None else None
        out.append((val, res.status, time.time() - t0))
    print(f"q={q}: alpha(Gbar) = {out[0][0]:.0f} (status {out[0][1]}, (q-1)^2 = {(q - 1) ** 2}); "
          f"max independent set NOT equal to a star class: {out[1][0]:.0f} (status {out[1][1]}: 0 = optimal "
          f"proven, 1 = time limit)  [{out[0][2]:.0f}s + {out[1][2]:.0f}s]", flush=True)


if __name__ == "__main__":
    tl = float(sys.argv[2])
    for q in [int(t) for t in sys.argv[1].split(",")]:
        run(q, tl)
