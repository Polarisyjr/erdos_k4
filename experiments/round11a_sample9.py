# Round 11a: exact alpha(G_X0) at a few random base points (q = 9), one solve at a time with many threads,
# printing each value as it is obtained.  Usage: python round11a_sample9.py q kind n workers tl seed
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, alpha_table, mis_exact, check_independent, count_edges  # noqa: E402
q, kind, n, wk, tl, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
G = Geometry(q)
T = alpha_table(q, kind, F=G.F)
rng = np.random.default_rng(seed)
ks = rng.choice(q ** 3, size=n, replace=False)
vals = []
for k in ks:
    t0 = time.time()
    (g, t), = G.collision_data(T, which=[int(k)])
    v, opt, ch = mis_exact(G.nV, g, time_limit=tl, workers=wk)
    vals.append((v, len(ch), opt))
    print(f"  q={q} {kind} bp={tuple(G.BP[k])}: alpha(G) {'=' if opt else '<='} {v} (found {len(ch)}, indep={check_independent(g, ch)}), "
          f"e/|V|={sum(count_edges(g, t)) / G.nV:.3f} [{time.time() - t0:.0f}s]", flush=True)
lo = np.mean([x[1] for x in vals]); hi = np.mean([x[0] for x in vals])
print(f"  q={q} {kind}: sample mean alpha(G) in [{lo:.1f}, {hi:.1f}] = [{lo / (q - 1) ** 2:.3f}, {hi / (q - 1) ** 2:.3f}](q-1)^2 "
      f"= [{lo / G.nV:.3f}, {hi / G.nV:.3f}]|V| over {n} base points", flush=True)
