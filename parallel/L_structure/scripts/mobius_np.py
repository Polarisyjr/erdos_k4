import sys, numpy as np, random
from mobius import search
def compat_np(p):
    K = np.arange(1, p); k, k2 = np.meshgrid(K, K, indexing='ij'); C = {}
    for x in range(p):
        for x2 in range(p):
            if x == x2: continue
            mm = ((x + x2) * (x2 - x) ** 2) % p
            ex = (x2 * pow(x, p - 2, p)) % p if x and x2 else -1
            bad = np.zeros_like(k, dtype=bool)
            for z in range(2, p):
                if z == ex: continue
                bad |= ((k * z * z - (k + k2 + mm) * z + k2) % p == 0)
            ok = ~bad
            for i in range(p - 1):
                for j in range(p - 1): C[(x, i + 1, x2, j + 1)] = bool(ok[i, j])
    return C
for p in [int(a) for a in sys.argv[1:]]:
    C = compat_np(p); b = search(p, C, iters=30000)
    print(f"p={p}: best #cols={len(b)} frac={len(b)/p:.2f} ratio to sqrt(p)={len(b)/p**0.5:.2f}", flush=True)
