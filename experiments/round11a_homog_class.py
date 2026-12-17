# Round 11a: (H1) dimension of the space of Heisenberg-homogeneous slope fields
#   Hom = { alpha : alpha o tau - alpha in span{1, a, b}  for every Heisenberg translation tau },
#   tau(t,c,d): W(a,b,e) -> W(a, b + c - a t, e - 2 t b - t c + t^2 a + d)     (round10a section 4.1),
# computed by linear algebra over F_p (generators (t,c,d) = (1,0,0), (0,1,0), (0,0,1)); expected
#   Hom = { f(a) + c1 (b^2 - a e) + c2 e + c3 b },  dim = q + 3.
# (H2) exhaustive CL over alpha = f(a) + e  (the c1 = 0, c2 = 1 part of Hom), q = 5, 7.
# Usage: python round11a_homog_class.py H1 q1,q2 | H2 q nproc
import itertools
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round11a_identity import rank_gf  # noqa: E402
from round11a_core import Geometry, mis_exact, check_independent  # noqa: E402


def hom_dim(q):
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    n = q ** 3
    gens = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    ncol = n + 3 * len(gens)
    rows = []
    idx = lambda a, b, e: (a * q + b) * q + e
    for gi, (t, c, d) in enumerate(gens):
        for a in range(q):
            for b in range(q):
                for e in range(q):
                    b2 = A[A[b, c], neg[M[a, t]]]
                    e2 = A[A[A[e, neg[M[2 % q, M[t, b]]]], neg[M[t, c]]], A[M[M[t, t], a], d]]
                    r = np.zeros(ncol, dtype=np.int64)
                    r[idx(a, b2, e2)] = A[r[idx(a, b2, e2)], 1]
                    r[idx(a, b, e)] = A[r[idx(a, b, e)], neg[1]]
                    # minus (k0 + k1 a + k2 b)
                    r[n + 3 * gi + 0] = neg[1]
                    r[n + 3 * gi + 1] = neg[a]
                    r[n + 3 * gi + 2] = neg[b]
                    rows.append(r)
    R = rank_gf(np.array(rows), F)
    # nullspace dimension in alpha-coordinates: total nullity minus contributions of free k's is subtle;
    # project: dim Hom = nullity of full system restricted ... compute nullity, then subtract nullity of
    # the k-part alone (k's with alpha = 0 must vanish since 1, a, b are independent) -> 0.
    return ncol - R


_G = None


def _init(q):
    global _G
    _G = Geometry(q)


def _solve(f):
    q, F = _G.q, _G.F
    a, b, e = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
    T = F.A[np.asarray(f)[a], e]
    (g, t), = _G.collision_data(T, which=[0])
    val, opt, ch = mis_exact(_G.nV, g, time_limit=600, workers=2)
    # homogeneity check at two other base points (edge counts)
    es = [sum(len(x) * (len(x) - 1) // 2 for x in _G.collision_data(T, which=[k])[0][0]) for k in (0, 7, q ** 3 - 1)]
    return f, val, opt and check_independent(g, ch), len(set(es)) == 1


if __name__ == "__main__":
    if sys.argv[1] == "H1":
        for q in [int(x) for x in sys.argv[2].split(",")]:
            print(f"  q={q}: dim Hom = {hom_dim(q)} (q + 3 = {q + 3})", flush=True)
    else:
        q, nproc = int(sys.argv[2]), int(sys.argv[3])
        t0 = time.time()
        fs = [(0, 0) + r for r in itertools.product(range(q), repeat=q - 2)]
        with Pool(nproc, initializer=_init, initargs=(q,)) as P:
            res = P.map(_solve, fs, chunksize=4)
        vals = np.array([r[1] for r in res])
        best = max(res, key=lambda r: r[1])
        nV = q * (q - 1) ** 2
        print(f"  q={q} alpha=f(a)+e: {len(fs)} f; exact+checked={all(r[2] for r in res)}, homogeneous edge counts "
              f"equal={all(r[3] for r in res)}; max alpha(G_O)={best[1]} = {best[1] / (q - 1) ** 2:.3f}(q-1)^2 = "
              f"{best[1] / nV:.3f}|V| at f={list(best[0])}; histogram {dict(zip(*np.unique(vals, return_counts=True)))} "
              f"[{time.time() - t0:.0f}s]", flush=True)
