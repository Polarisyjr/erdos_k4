# Round 10a: exact independence numbers of the surviving graph G_O for FIXED global alpha at the
# origin (labels b0(s) = alpha(s,0,0), B(v) = alpha(L(v))), by integer programming per connected
# component (scipy.optimize.milp / HiGHS, edge constraints plus the two-time clique constraints).
# Used for the homogeneous slope fields
#   alpha_Q = b^2 - a e   (every star planar; every base point equivalent to O; Theorem 1 does not apply)
#   v5 alpha = a^2         (sanity check against round 6 table: 40, 96, 216, 390 for q = 5,...,11)
# For alpha_Q the graph splits by sigma = s*u into q components of (q-1)^2 vertices (round 10a Prop. 6).
# Usage: /tmp/r10a_venv/bin/python round10a_fixed.py kind q1,q2,... [timelimit_per_component]
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_local_graph import build  # noqa: E402
from round10a_graph import H_of  # noqa: E402
from round10a_global import alpha_kind  # noqa: E402


def components(n, I, J):
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in zip(I, J):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    roots = np.array([find(a) for a in range(n)])
    return roots


def mis_exact(nodes, edges, cliques, tl):
    k = len(nodes)
    if k == 0:
        return 0, True
    pos = {v: i for i, v in enumerate(nodes)}
    rows, cols, data = [], [], []
    r = 0
    for a, b in edges:
        rows += [r, r]
        cols += [pos[a], pos[b]]
        data += [1, 1]
        r += 1
    for C in cliques:
        Cn = [pos[v] for v in C if v in pos]
        if len(Cn) >= 2:
            rows += [r] * len(Cn)
            cols += Cn
            data += [1] * len(Cn)
            r += 1
    if r == 0:
        return k, True
    Amat = sp.csr_matrix((data, (rows, cols)), shape=(r, k))
    res = milp(c=-np.ones(k), constraints=LinearConstraint(Amat, -np.inf, 1), integrality=np.ones(k),
               bounds=Bounds(0, 1), options={"time_limit": tl, "disp": False})
    val = int(round(-res.fun)) if res.x is not None else -1
    ub = -res.mip_dual_bound if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None else None
    return (val, res.status == 0) if ub is None else (val, res.status == 0)


def run(kind, q, tl):
    F, V, E = build(q)
    A, M, neg = F.A, F.M, F.neg
    T = alpha_kind(q, kind)
    s, x, m = V.T
    b0 = np.array([T[t, 0, 0] for t in range(q)])
    bb = M[A[s, neg[m]], x]
    ee = neg[M[bb, x]]
    B = T[m, bb, ee]
    kept = H_of(F, E, b0, B) == 0
    Ek = E[kept]
    n = len(V)
    two = Ek[:, 4] == Ek[:, 5]
    roots = components(n, Ek[:, 0], Ek[:, 1])
    comps = {}
    for v in range(n):
        comps.setdefault(roots[v], []).append(v)
    clique = x * q + bb
    total, allopt = 0, True
    sizes = []
    t0 = time.time()
    for root, nodes in comps.items():
        ns = set(nodes)
        ed = [(int(a), int(b)) for a, b in Ek[:, :2] if a in ns]
        cl = {}
        for v in nodes:
            cl.setdefault(int(clique[v]), []).append(v)
        # only cliques that are fully kept (labels constant on the clique's kappa) are true cliques;
        # use edges for the rest (clique rows are added only when all pairs are kept edges)
        good_cl = []
        for C in cl.values():
            if len(C) >= 3:
                Cs = set(C)
                cnt = sum(1 for a, b in ed if a in Cs and b in Cs)
                if cnt == len(C) * (len(C) - 1) // 2:
                    good_cl.append(C)
        val, opt = mis_exact(nodes, ed, good_cl, tl)
        total += val
        allopt &= opt
        sizes.append(len(nodes))
    print(f"   alpha={kind} q={q}: |V|={n}, surviving edges={len(Ek)} (two-time {int(two.sum())}), "
          f"components={len(comps)} (sizes {sorted(set(sizes))}), alpha(G_O)={total} "
          f"{'(exact)' if allopt else '(time limit hit: lower bound)'} = {total / (q - 1) ** 2:.3f}(q-1)^2 "
          f"= {total / n:.3f}|V|  [{time.time() - t0:.0f}s]", flush=True)


if __name__ == "__main__":
    kind = sys.argv[1]
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60
    print(f"=== round10a_fixed.py {kind} ===")
    for q in [int(t) for t in sys.argv[2].split(",")]:
        run(kind, q, tl)
