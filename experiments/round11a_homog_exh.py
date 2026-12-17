# Round 11a: EXHAUSTIVE maximisation of CL over the homogeneous class alpha_{f,c} = f(a) + c (b^2 - a e)
# at q = 5, 7 (q prime).  CL(alpha_{f,c}) = alpha(G_O) (round11a_homog.py).  Normalisation: adding an affine
# function beta a + beta0 to f is a coboundary (round10a Lemma 1.2 / Phi_beta and z -> z + beta0 x), so
# f(0) = f(1) = 0.  For c = 0 also scale z (f -> k f): f(2) in {0, 1}, and if f(2) = 0 the first nonzero
# value is 1.  c != 0 scales to c = 1 together with f.
# Usage: python round11a_homog_exh.py q c nproc
import itertools
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, mis_exact, check_independent  # noqa: E402
from round11a_homog import table  # noqa: E402

_G = None


def _init(q):
    global _G
    _G = Geometry(q)


def _solve(args):
    f, c = args
    T = table(_G, np.array(f), c)
    (g, t), = _G.collision_data(T, which=[0])
    val, opt, ch = mis_exact(_G.nV, g, time_limit=600, workers=2)
    return f, val, opt, check_independent(g, ch), sum(len(x) * (len(x) - 1) // 2 for x in g)


def reps(q, c):
    for rest in itertools.product(range(q), repeat=q - 2):
        f = (0, 0) + rest
        if c == 0:
            nz = [v for v in rest if v]
            if nz and nz[0] != 1:
                continue
        yield f


if __name__ == "__main__":
    q, c, nproc = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    fs = list(reps(q, c))
    with Pool(nproc, initializer=_init, initargs=(q,)) as P:
        res = P.map(_solve, [(f, c) for f in fs], chunksize=4)
    vals = np.array([r[1] for r in res])
    nV = q * (q - 1) ** 2
    best = max(res, key=lambda r: r[1])
    hist = dict(zip(*np.unique(vals, return_counts=True)))
    print(f"  q={q} c={c}: {len(fs)} normalised f; all optimal={all(r[2] for r in res)}, all indep-checked="
          f"{all(r[3] for r in res)}; max alpha(G_O) = {best[1]} = {best[1] / (q - 1) ** 2:.3f}(q-1)^2 = "
          f"{best[1] / nV:.3f}|V| at f={list(best[0])} (e={best[4]}); min = {vals.min()}; histogram {hist} "
          f"[{time.time() - t0:.0f}s]", flush=True)
