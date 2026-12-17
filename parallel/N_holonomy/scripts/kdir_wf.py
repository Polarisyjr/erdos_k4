"""W_f sub-case alpha(a,b)=f(a), f random: does lam_min/deg of the type-collision graph decay with q?"""
import sys
import numpy as np
from kdir_collision_spectrum import build, block, extremes
for q in [int(s) for s in sys.argv[1].split(',')]:
    for seed in range(int(sys.argv[2])):
        rng = np.random.default_rng(100 + seed)
        a = np.repeat(np.arange(q), q)
        f = rng.integers(0, q, q)
        T, rows, cols, t1, t2 = build(q, f[a])
        deg = len(rows) / 2 / T
        out = []
        for xi in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            lo, hi, _ = extremes(block(q, T, rows, cols, t1, t2, xi))
            out.append(f'xi={xi}: {lo:8.2f}/{hi:8.2f}')
        print(f'q={q} seed={seed} deg={deg:.1f} (deg/q^2={deg/q/q:.2f}) lam_min/lam_max ' + ' | '.join(out), flush=True)
