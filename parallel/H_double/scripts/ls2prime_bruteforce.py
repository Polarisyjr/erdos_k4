"""Independent check: count closed 4-cycles X-P-Z-P' in the host of ls2prime_counterexample (point-walk method)."""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from ls2prime_counterexample import build
import numpy as np
for p in [5, 7, 11]:
    AL, PH, _ = build(p)
    # all host lines as point lists
    lines = {}
    for a in range(p):
        for b in range(p):
            for d in range(p):
                for e in range(p):
                    c, f = int(AL[a,b,d,e]), int(PH[a,b,d,e])
                    lines[(a,b,d,e)] = [(x, (b+a*x)%p, (d+c*x)%p, (e+f*x)%p) for x in range(p)]
    ptlines = {}
    for k, pts in lines.items():
        for P in pts: ptlines.setdefault(P, []).append(k)
    X = (0,0,0,0)
    star = ptlines[X]
    reach = {}  # Z -> set of (star line, second line)
    for s in star:
        for P in lines[s]:
            if P == X: continue
            for L in ptlines[P]:
                if L == s: continue
                for Z in lines[L]:
                    if Z == P: continue
                    reach.setdefault(Z, set()).add((s, L))
    bad = 0
    for Z, S in reach.items():
        S = list(S)
        for i in range(len(S)):
            for j in range(i+1, len(S)):
                if S[i][0] != S[j][0] and S[i][1] != S[j][1] and Z not in lines[S[i][0]] and Z not in lines[S[j][0]]:
                    bad += 1
    print(f"p={p}: star lines through X = {len(star)}, quadrilaterals X-P-Z-P' in host = {bad}")
