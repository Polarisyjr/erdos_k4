# Round 11b, part 2b: adversarial search for a "bad" homogeneous slope field, i.e. f with
# alpha(G_O) of order q^3, in each class (III: f(a); II: e + f(a); I: b^2 - a e + f(a)).
# Hill climbing on f (one value changed per move, all moves evaluated in parallel); objective = a
# lower bound for alpha(G_O) from randomised min-degree greedy plus 1-for-2 swaps.  The best f found
# is then evaluated by MILP (time limit; we print the incumbent and the MILP upper bound).
# Usage: python round11b_search.py q steps restarts tl_final
import sys
import time
import numpy as np
from multiprocessing import Pool
from round11b_common import GF, alpha_table, local_graph_fast, mis

CLS = {"III": (0, 0), "II": (0, 1), "I": (1, 0)}


def greedy_mis(n, E, runs=6, seed=0):
    rng = np.random.default_rng(seed)
    adj = [[] for _ in range(n)]
    for i, j in E.tolist():
        adj[i].append(j)
        adj[j].append(i)
    deg0 = np.array([len(a) for a in adj])
    best = 0
    for r in range(runs):
        alive = np.ones(n, bool)
        deg = deg0.copy().astype(float) + rng.random(n) * 0.5
        chosen = np.zeros(n, bool)
        order_cnt = 0
        while alive.any():
            idx = np.flatnonzero(alive)
            v = idx[np.argmin(deg[idx])]
            chosen[v] = True
            alive[v] = False
            for w in adj[v]:
                if alive[w]:
                    alive[w] = False
                    for x in adj[w]:
                        deg[x] -= 1
            order_cnt += 1
        # 1-for-2 swaps: a chosen v whose removal frees two non-adjacent vertices
        improved = True
        while improved:
            improved = False
            tight = np.zeros(n, int)
            for v in np.flatnonzero(chosen):
                for w in adj[v]:
                    tight[w] += 1
            for v in np.flatnonzero(chosen):
                cand = [w for w in adj[v] if tight[w] == 1 and not chosen[w]]
                if len(cand) >= 2:
                    cs = set(cand)
                    for a in cand:
                        nb = set(adj[a])
                        others = [b for b in cand if b != a and b not in nb]
                        if others:
                            b = others[0]
                            chosen[v] = False
                            chosen[a] = chosen[b] = True
                            improved = True
                            break
                if improved:
                    break
        best = max(best, int(chosen.sum()))
    return best


def evalf(args):
    q, cls, f = args
    F = GF(q)
    kQ, mu = CLS[cls]
    T = alpha_table(F, f=np.array(f), kQ=kQ, mu=mu)
    k, E = local_graph_fast(F, T)
    return greedy_mis(len(k), E, runs=4, seed=hash(f) % 1000), len(E)


def climb(q, cls, f0, steps, pool):
    f = list(f0)
    cur, ecur = evalf((q, cls, tuple(f)))
    for st in range(steps):
        moves = [(i, v) for i in range(2, q) for v in range(q) if v != f[i]]
        cands = []
        for i, v in moves:
            g = list(f)
            g[i] = v
            cands.append(tuple(g))
        res = pool.map(evalf, [(q, cls, g) for g in cands])
        j = int(np.argmax([r[0] for r in res]))
        if res[j][0] <= cur:
            break
        cur, ecur = res[j]
        f = list(cands[j])
    return tuple(f), cur, ecur


if __name__ == "__main__":
    q, steps, restarts, tlf = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    print(f"=== round11b_search.py q={q} steps={steps} restarts={restarts} ===", flush=True)
    F = GF(q)
    rng = np.random.default_rng(77 + q)
    t0 = time.time()
    n2 = (q - 1) ** 2
    with Pool(90) as P:
        for cls in CLS:
            starts = [tuple([0, 0] + [F.pw(a, 2) for a in range(2, q)])]
            starts += [tuple([0, 0] + [int(t) for t in rng.integers(0, q, q - 2)]) for _ in range(restarts)]
            best = None
            for f0 in starts:
                f, val, e = climb(q, cls, f0, steps, P)
                print(f"  q={q} class {cls}: start {'a^2' if f0 == starts[0] else 'random'} -> greedy lower bound "
                      f"{val} = {val / n2:.3f}(q-1)^2 (edges {e}) f={f}  [{time.time() - t0:.0f}s]", flush=True)
                if best is None or val > best[1]:
                    best = (f, val)
            kQ, mu = CLS[cls]
            T = alpha_table(F, f=np.array(best[0]), kQ=kQ, mu=mu)
            k, E = local_graph_fast(F, T)
            v, opt, ub = mis(len(k), E, tl=tlf, want_ub=True)
            print(f"  q={q} class {cls}: BEST f={best[0]}: MILP alpha(G_O) = {v} ({'optimal' if opt else f'upper bound {ub}'}) "
                  f"= {v / n2:.3f}(q-1)^2;  |V|/(q-1)^2 = {q}  [{time.time() - t0:.0f}s]", flush=True)
