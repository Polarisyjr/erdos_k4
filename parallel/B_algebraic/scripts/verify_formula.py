"""V1: formula-based local graph == direct K^4 construction, many alpha and base points."""
import sys, random
import numpy as np
from lg import *

def fields(p, rng):
    n = next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)  # nonsquare
    F = {
        'a2+e': poly({(2,0,0):1, (0,0,1):1}),
        'P1: b2-ae+c a2 (2c nonsq)': poly({(0,2,0):1, (1,0,1):-1, (2,0,0):n*pow(2,p-2,p)%p}),
        'alphaQ': poly({(0,2,0):1, (1,0,1):-1}),
        '-ab': poly({(1,1,0):-1}),
        'e2-n a2': poly({(0,0,2):1, (2,0,0):-n}),
        'alpha0': alpha0,
    }
    for t in range(2):
        F[f'rand quad {t}'] = poly({k: rng.randrange(p) for k in [(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2),(0,0,1)]})
    F['rand cubic'] = poly({(i,j,k): rng.randrange(p) for i in range(4) for j in range(4) for k in range(4) if i+j+k<=3})
    return F

rng = random.Random(1)
bad = 0; tot = 0
for p in [5, 7]:
    for name, al in fields(p, rng).items():
        for X0 in [(0,0,0)] + [tuple(rng.randrange(p) for _ in range(3)) for _ in range(2)]:
            Eb = brute_edges(al, p, X0, z0=rng.randrange(p))
            I, J, n = formula_edges_fast(al, p, X0)
            Ef = set(zip(np.minimum(I, J).tolist(), np.maximum(I, J).tolist()))
            tot += 1
            if Eb != Ef:
                bad += 1
                print('MISMATCH', p, name, X0, len(Eb), len(Ef))
            else:
                print(f'p={p} {name:28s} X0={X0} edges={len(Eb)} ok')
print(f'V1 summary: {tot-bad}/{tot} agree')
