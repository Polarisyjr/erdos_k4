"""Cross-check walk_test.Local.neighbours against hostlib.local_graph (full brute force) at small p."""
import sys, random
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
from hostlib import make_field, lines_through_index, local_graph
from walk_test import Local, FAMS
for p in [7, 11]:
    for name, (fa, fp) in FAMS.items():
        AL, PH = make_field(p, lambda a,b,d,e,p: fa(a,b,d,e), lambda a,b,d,e,p: fp(a,b,d,e))
        X = (0, 1, 2, 3)
        par, al, ph, idx = lines_through_index(p, AL, PH)
        verts, edges, Ls = local_graph(p, AL, PH, X, idx, par, al, ph)
        key = lambda v: (v[0], v[1], tuple(int(x) for x in par[v[2]]))
        K = [key(v) for v in verts]
        adj = {k: set() for k in K}
        for i, j in edges: adj[K[i]].add(K[j]); adj[K[j]].add(K[i])
        loc = Local(p, fa, fp, X)
        bad = 0
        for k in K:
            if set(loc.neighbours(k)) != adj[k]: bad += 1
        deg = np.mean([len(adj[k]) for k in K]) if K else 0
        print(f"p={p} {name:30s} |V|={len(K)} mismatched vertices={bad} mean degree/p={deg/p:.2f}")
