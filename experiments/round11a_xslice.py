# Round 11a: for alpha whose base-point graphs depend only on x0 (e.g. alpha_1 = -ab: tau with t = 0 changes
# -ab by -ac, a coboundary), compute alpha(G) exactly at one base point (x0, 0, 0) per time x0, plus
# 2 random other base points per time as a check that the value depends only on x0.
# Usage: python round11a_xslice.py q kind workers timelimit [x0list]
import os
import sys
import time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, alpha_table, mis_exact, check_independent, count_edges  # noqa: E402

q, kind, wk, tl = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
xs = [int(v) for v in sys.argv[5].split(",")] if len(sys.argv) > 5 else list(range(q))
G = Geometry(q)
T = alpha_table(q, kind, F=G.F)
rng = np.random.default_rng(5)
vals = {}
for x0 in xs:
    t0 = time.time()
    k = x0 * q * q
    (g, t), = G.collision_data(T, which=[k])
    v, opt, ch = mis_exact(G.nV, g, time_limit=tl, workers=wk)
    others = [int(x0 * q * q + rng.integers(q * q)) for _ in range(2)]
    eo = [sum(count_edges(*G.collision_data(T, which=[kk])[0])) for kk in [k] + others]
    vals[x0] = v
    print(f"  q={q} {kind} x0={x0}: alpha(G)={v} ({v / G.nV:.3f}|V|, optimal={opt}, indep={check_independent(g, ch)}); "
          f"e(G) at (x0,0,0) and 2 random same-time base points: {eo} [{time.time() - t0:.0f}s]", flush=True)
if len(xs) == q:
    CL = np.mean([vals[x] for x in range(q)])
    print(f"  q={q} {kind}: CL = {CL:.2f} = {CL / (q - 1) ** 2:.3f}(q-1)^2 = {CL / G.nV:.3f}|V|", flush=True)
