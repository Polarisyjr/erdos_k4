"""Brute-force cross-check of kdir_collision_spectrum.build: count true quadrilaterals of F_alpha
(alpha=alpha(a,b)) directly from point sets and compare with (#flat ordered class tuples)/8 * q^2."""
import sys, itertools
import numpy as np
from kdir_collision_spectrum import build
q = int(sys.argv[1])
rng = np.random.default_rng(5)
for name, al in [('random', rng.integers(0, q, q * q)), ('a^2', (np.repeat(np.arange(q), q) ** 2) % q)]:
    lines = []
    for a in range(q):
        for b in range(q):
            c = int(al[a * q + b])
            for d in range(q):
                for e in range(q):
                    lines.append(frozenset((x, (a * x + b) % q, (c * x + d) % q, (b * x + e) % q) for x in range(q)))
    n = len(lines)
    on = {}
    for i, L in enumerate(lines):
        for P in L:
            on.setdefault(P, []).append(i)
    meet = [dict() for _ in range(n)]       # meet[i][j] = point
    for P, ls in on.items():
        for i in ls:
            for j in ls:
                if i != j:
                    meet[i][j] = P
    cnt = 0
    for i in range(n):
        for j, Pij in meet[i].items():
            for k, Pjk in meet[j].items():
                if k == i or Pjk == Pij:
                    continue
                for l, Pkl in meet[k].items():
                    if l == j or l == i or Pkl == Pjk:
                        continue
                    Pli = meet[l].get(i)
                    if Pli is None or Pli == Pkl or Pli == Pij:
                        continue
                    if Pkl == Pij or Pli == Pjk:
                        continue
                    cnt += 1
    T, rows, cols, t1, t2 = build(q, al)
    deg_pts = [len(v) for v in on.values()]
    print(f'q={q} alpha={name}: lines={n} points/line={q} lines/point min/max={min(deg_pts)}/{max(deg_pts)} '
          f'brute quadrilaterals={cnt//8}  formula={len(rows)//8 * q * q} (ordered tuples {len(rows)})')
