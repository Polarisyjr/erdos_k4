"""Hoffman ratio of the crossing-collision graph for structured alpha(a,b); see kdir_collision_spectrum.py."""
import sys, time
import numpy as np
from kdir_collision_spectrum import build, block, extremes

def cands(q, rng):
    a = np.repeat(np.arange(q), q); b = np.tile(np.arange(q), q)
    ga = rng.integers(0, q, q); hb = rng.integers(0, q, q)
    inv = np.array([0] + [pow(t, q - 2, q) for t in range(1, q)])
    return {
        'g(a) random': ga[a], 'h(b) random': hb[b], 'g(a)+h(b)': (ga[a] + hb[b]) % q,
        'b^2': b * b % q, 'b^3': b ** 3 % q, 'a*b^2': a * b * b % q, 'a^2*b': a * a * b % q,
        'b/a': b * inv[a] % q, 'b^2/a': b * b * inv[a] % q,
        'a*h(b)': a * hb[b] % q, 'b*g(a)': b * ga[a] % q,
        'halfplane b<q/2': (b < q // 2).astype(np.int64), 'staircase b//3': b // 3,
    }

if __name__ == '__main__':
    rng = np.random.default_rng(7)
    for q in [int(s) for s in sys.argv[1].split(',')]:
        for name, al in cands(q, rng).items():
            T, rows, cols, t1, t2 = build(q, al)
            deg = len(rows) / 2 / T
            best = None
            for xi in [(0, 0), (1, 0), (0, 1), (1, 1), (1, 2), (3, 1)]:
                lo, hi, _ = extremes(block(q, T, rows, cols, t1, t2, xi))
                if best is None or lo < best[0]:
                    best = (lo, xi)
                if xi == (0, 0): top = hi
            lo, xi = best
            print(f'q={q:2d} {name:18s} deg/q^2={deg/q/q:5.2f}  worst lam_min={lo:8.2f} at xi={xi}  lam_min/q={lo/q:6.2f}  2sqrt(deg)={2*deg**.5:6.2f}  hoffman={-lo/(top-lo):.3f}', flush=True)
