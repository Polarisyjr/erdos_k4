# J_rigidity check 2: how many nonzero values can M(Y)={(y+y')(y'-y)^2} miss for |Y|=eta*p ?
# K(Y)=|F_p^* \ M(Y)|.  Simulated annealing over Y (fixed size), objective K(Y).
import sys, random, math
import numpy as np

def mtab(p):
    y = np.arange(p)
    return ((y[:, None] + y[None, :]) * (y[None, :] - y[:, None]) ** 2) % p

def run(p, eta, iters, seed):
    rng = random.Random(seed)
    m = mtab(p)
    n = max(2, int(round(eta * (p - 1))))
    Y = rng.sample(range(1, p), n)
    inY = np.zeros(p, bool); inY[Y] = True
    cnt = np.zeros(p, np.int64)
    for a in Y:
        for b in Y:
            if a != b: cnt[m[a, b]] += 1
    def K(): return int(np.sum(cnt[1:] == 0))
    cur = K(); best = cur; bestY = list(Y)
    T0 = 2.0
    for it in range(iters):
        T = T0 * (1 - it / iters) + 0.05
        i = rng.randrange(n); a = Y[i]
        b = rng.randrange(1, p)
        if inY[b]: continue
        others = [y for y in Y if y != a]
        # remove a
        np.subtract.at(cnt, m[a, others], 1); np.subtract.at(cnt, m[others, a], 1)
        np.add.at(cnt, m[b, others], 1); np.add.at(cnt, m[others, b], 1)
        new = K()
        if new >= cur or rng.random() < math.exp((new - cur) / T):
            Y[i] = b; inY[a] = False; inY[b] = True; cur = new
            if cur > best: best = cur; bestY = list(Y)
        else:
            np.subtract.at(cnt, m[b, others], 1); np.subtract.at(cnt, m[others, b], 1)
            np.add.at(cnt, m[a, others], 1); np.add.at(cnt, m[others, a], 1)
    return best, sorted(bestY)

if __name__ == '__main__':
    out = []
    for p in (31, 61, 101, 151, 211):
        for eta in (0.25, 0.125):
            iters = 20000 if p <= 101 else 12000
            res = [run(p, eta, iters, s)[0] for s in range(2)]
            # random baseline
            rb = []
            for s in range(5):
                rng = random.Random(1000 + s); m = mtab(p); n = max(2, int(round(eta * (p - 1))))
                Y = rng.sample(range(1, p), n); M = {int(m[a, b]) for a in Y for b in Y if a != b}
                rb.append(len(set(range(1, p)) - M))
            line = f"p={p} eta={eta} |Y|={max(2,int(round(eta*(p-1))))}: annealed max K(Y)={max(res)} (runs {res}); random-Y K={rb}; sqrt(p)={p**0.5:.1f}"
            print(line, flush=True); out.append(line)
