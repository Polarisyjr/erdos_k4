# Lower-bound constructions for K(Y): fix a value set T (|T|=K), find a large Y independent in
# G_T = {y~y' : m(y,y') in T}, m=(y+y')(y'-y)^2, by min-degree greedy (best of a few tie-break seeds).
import random, numpy as np
def mtab(p):
    y = np.arange(p); return ((y[:, None] + y[None, :]) * (y[None, :] - y[:, None]) ** 2) % p
def greedy_indep(adj, rng):
    alive = set(range(1, len(adj))); Y = []
    deg = {v: len(adj[v] & alive) for v in alive}
    while alive:
        md = min(deg[v] for v in alive)
        cand = [v for v in alive if deg[v] == md]; v = rng.choice(cand)
        Y.append(v); rem = (adj[v] & alive) | {v}
        alive -= rem
        for u in rem:
            for w in adj[u] & alive: deg[w] -= 1
    return Y
def best_density(p, T, m, tries=3):
    Tm = np.zeros(p, bool); Tm[list(T)] = True
    E = Tm[m]; np.fill_diagonal(E, False)
    adj = [set(np.nonzero(E[v])[0].tolist()) - {0} for v in range(p)]
    return max(len(greedy_indep(adj, random.Random(s))) for s in range(tries)) / (p - 1)
def subgroup_coset(p, K):
    # largest subgroup of order <= K dividing p-1, coset 1
    d = max(k for k in range(1, K + 1) if (p - 1) % k == 0)
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // f, p) != 1 for f in range(2, p) if (p - 1) % f == 0 and all(f % e for e in range(2, f))))
    h = pow(g, (p - 1) // d, p); return {pow(h, i, p) for i in range(d)}
for p in (211, 401, 809, 1601):
    m = mtab(p); rng = random.Random(p)
    for K in (2, 8, 32, int(p ** 0.5)):
        res = {}
        res['random'] = best_density(p, set(rng.sample(range(1, p), K)), m)
        res['interval'] = best_density(p, set(range(1, K + 1)), m)
        res['geom'] = best_density(p, {pow(2, i, p) for i in range(K)}, m)
        res['subgrp'] = best_density(p, subgroup_coset(p, K), m)
        print(f"p={p} K={K}: max-indep density " + ", ".join(f"{k}={v:.3f}" for k, v in res.items()), flush=True)
