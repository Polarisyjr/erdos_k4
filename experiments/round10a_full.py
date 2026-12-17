# Round 10a: does a FULL labelling (U = V, every edge killed) exist for a fixed non-affine star b0?
# Integer feasibility in lambda form: x_{v,lam} in {0,1}, sum_lam x_{v,lam} = 1 for every v,
# x_{v,lam} + x_{v',lam'} <= 1 for every surviving pair (clique edges: lam = lam'; four-time edges:
# lam - lam' = phi_e).  Also the maximum labelled independent set (sum_lam x <= 1) with a time limit,
# reporting the incumbent and HiGHS's dual bound.
# Usage: /tmp/r10a_venv/bin/python round10a_full.py q b0kind[,b0kind...] timelimit
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round10a_theta import lifted_data, b0_of  # noqa: E402


def model(q, b0):
    F, V, E, two, phi, clique = lifted_data(q, b0)
    A, neg = F.A, F.neg
    n = len(V)
    N = n * q
    rows, cols = [], []
    r = 0
    lam = np.arange(q)
    for (v1, v2), ph in zip(E[:, :2], phi):
        # (v1, l1) conflicts with (v2, l2) iff l1 - l2 = ph  <=>  l2 = l1 - ph
        l2 = A[lam, neg[ph]]
        for l1 in range(q):
            rows += [r, r]
            cols += [v1 * q + l1, v2 * q + l2[l1]]
            r += 1
    C = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
    fib = sp.csr_matrix((np.ones(N), (np.repeat(np.arange(n), q), np.arange(N))), shape=(n, N))
    return n, N, C, fib


def full_feasible(q, b0, tl):
    n, N, C, fib = model(q, b0)
    cons = [LinearConstraint(C, -np.inf, 1), LinearConstraint(fib, 1, 1)]
    res = milp(c=np.zeros(N), constraints=cons, integrality=np.ones(N), bounds=Bounds(0, 1),
               options={"time_limit": tl})
    return res.status, res.message


def max_lis(q, b0, tl):
    n, N, C, fib = model(q, b0)
    cons = [LinearConstraint(C, -np.inf, 1), LinearConstraint(fib, -np.inf, 1)]
    res = milp(c=-np.ones(N), constraints=cons, integrality=np.ones(N), bounds=Bounds(0, 1),
               options={"time_limit": tl})
    inc = -res.fun if res.x is not None else None
    ub = -getattr(res, "mip_dual_bound", np.nan) if getattr(res, "mip_dual_bound", None) is not None else None
    return inc, ub, res.status, n


if __name__ == "__main__":
    q = int(sys.argv[1])
    tl = float(sys.argv[3])
    for kind in sys.argv[2].split(","):
        b0 = b0_of(q, kind, 1)
        t0 = time.time()
        st, msg = full_feasible(q, b0, tl)
        print(f"q={q} b0={kind}: full labelling (U=V) ILP status={st} ({msg})  [{time.time() - t0:.0f}s]", flush=True)
        t0 = time.time()
        inc, ub, st2, n = max_lis(q, b0, tl)
        print(f"q={q} b0={kind}: max labelled independent set: incumbent={inc} dual bound={ub} status={st2} "
              f"|V|={n}  [{time.time() - t0:.0f}s]", flush=True)
