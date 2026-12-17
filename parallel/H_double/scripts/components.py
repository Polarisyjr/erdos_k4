"""Connected components of the slice-0 local graph (BFS with walk_test.Local) for polynomial double slope fields."""
import sys, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
from collections import Counter
from hostlib import make_field, lines_through_index
from walk_test import Local, FAMS
for p in [int(s) for s in sys.argv[1:]]:
    for name, (fa, fp) in FAMS.items():
        t0 = time.time()
        AL, PH = make_field(p, lambda a,b,d,e,p: fa(a,b,d,e), lambda a,b,d,e,p: fp(a,b,d,e))
        X = (0, 1, 2, 3)
        par, al, ph, idx = lines_through_index(p, AL, PH)
        # vertex list
        loc = Local(p, fa, fp, X)
        V = []
        for a in range(p):
            for u in range(1, p):
                P = (u, (1 + a*u) % p, (2 + int(loc.sc[a])*u) % p, (3 + int(loc.sf[a])*u) % p)
                pid = ((P[0]*p + P[1])*p + P[2])*p + P[3]
                for li in idx[pid]:
                    t = tuple(int(x) for x in par[li])
                    if t != (a, 1, 2, 3): V.append((a, u, t))
        seen = {}; sizes = []
        for v in V:
            if v in seen: continue
            comp = [v]; seen[v] = len(sizes); k = 0
            while k < len(comp):
                for w in loc.neighbours(comp[k]):
                    if w not in seen: seen[w] = len(sizes); comp.append(w)
                k += 1
            sizes.append(len(comp))
        c = Counter(sizes)
        print(f"p={p} {name:30s} |V|={len(V)} #comps={len(sizes)} largest={max(sizes)} size-histogram={sorted(c.items())[:8]}{'...' if len(c)>8 else ''} [{time.time()-t0:.0f}s]", flush=True)
