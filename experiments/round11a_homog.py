# Round 11a: adversarial search inside the Heisenberg-HOMOGENEOUS class
#   alpha_{f,c}(a,b,e) = f(a) + c (b^2 - a e) [+ c2 e],   f : K -> K arbitrary, c, c2 in K.
# For these, alpha o tau - alpha lies in span{1,a,b} for every Heisenberg translation tau (f(a) is
# invariant, b^2 - ae by round10a Prop 4.1), so every base point graph is isomorphic to G_O and
# CL(alpha) = alpha(G_O) exactly.  We search f (and c) by local search maximising a greedy lower bound,
# then compute alpha(G_O) exactly with CP-SAT and re-check, and confirm homogeneity on sampled base points
# (edge counts equal).
# Usage: python round11a_homog.py q iters seed [c] [c2]
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, mis_exact, check_independent, count_edges  # noqa: E402


def table(G, f, c, c2=0):
    q, F = G.q, G.F
    A, M, neg = F.A, F.M, F.neg
    a, b, e = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
    return A[A[np.asarray(f)[a], M[c, A[M[b, b], neg[M[a, e]]]]], M[c2, e]]


def greedy(nV, groups):
    adj = [set() for _ in range(nV)]
    for g in groups:
        for i in g:
            for j in g:
                if i != j:
                    adj[int(i)].add(int(j))
    alive = set(range(nV))
    deg = {v: len(adj[v]) for v in range(nV)}
    S = 0
    while alive:
        v = min(alive, key=lambda x: deg[x])
        S += 1
        rem = {v} | (adj[v] & alive)
        alive -= rem
        for w in rem:
            for x in adj[w]:
                if x in alive:
                    deg[x] -= 1
    return S


if __name__ == "__main__":
    q, iters, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    cs = [int(sys.argv[4])] if len(sys.argv) > 4 else [0, 1]
    c2 = int(sys.argv[5]) if len(sys.argv) > 5 else 0   # coefficient of e (alpha = f(a) + c(b^2-ae) + c2 e)
    G = Geometry(q)
    rng = np.random.default_rng(seed)
    nV = G.nV
    for c in cs:
        f = rng.integers(0, q, size=q)
        (g, t), = G.collision_data(table(G, f, c, c2), which=[0])
        cur = greedy(nV, g)
        best, bestf = cur, f.copy()
        t0 = time.time()
        for it in range(iters):
            f2 = f.copy()
            f2[rng.integers(q)] = rng.integers(q)
            (g, t), = G.collision_data(table(G, f2, c, c2), which=[0])
            val = greedy(nV, g)
            if val >= cur or rng.random() < np.exp((val - cur) / max(0.5, 3 * (1 - it / iters))):
                f, cur = f2, val
                if cur > best:
                    best, bestf = cur, f.copy()
        T = table(G, bestf, c, c2)
        (g, t), = G.collision_data(T, which=[0])
        val, opt, ch = mis_exact(nV, g, time_limit=1200, workers=32)
        ok = check_independent(g, ch)
        # homogeneity check on 5 random base points: identical edge counts
        ks = rng.choice(q ** 3, size=5, replace=False)
        es = [sum(count_edges(*G.collision_data(T, which=[int(k)])[0])) for k in [0] + list(ks)]
        print(f"  q={q} c={c} c2={c2} seed={seed}: best f={bestf.tolist()} greedy={best}; exact alpha(G_O)={val} "
              f"(optimal={opt}, indep check={ok}) = {val / (q - 1) ** 2:.3f}(q-1)^2 = {val / nV:.3f}|V|; "
              f"e(G) at O and 5 random base points: {es} [{time.time() - t0:.0f}s]", flush=True)
        np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "round11a_runs",
                             f"homog_{q}_c{c}_e{c2}_s{seed}.npy"), T)
