# Heuristic search for large independent W (general labels t) in Problem Q' over F_p.
# Move: pick random point (x,R); choose t minimizing #conflicts with current W; accept if <= maxkick conflicts (remove them).
import sys, random, numpy as np
from qprime import m, conflicts_formula, affine_agreement
def run(p, iters, seed, maxkick=1, init=None):
    rng = random.Random(seed)
    inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]
    M = np.array([[m(x, y, p) for y in range(p)] for x in range(p)])
    W = {} if init is None else dict(init)
    best = dict(W)
    for it in range(iters):
        x, R = rng.randrange(p), rng.randrange(p)
        if (x, R) in W and rng.random() < 0.7: continue
        old = W.pop((x, R), None)
        forb = {}
        for (x2, R2), t2 in W.items():
            if x2 == x or R2 == R or (R * x2 - R2 * x) % p == 0: continue
            tf = (t2 + M[x][x2] * inv[(R2 - R) % p]) % p   # (t2-t)(R2-R) = -m  <=> t = t2 + m/(R2-R)
            forb.setdefault(tf, []).append((x2, R2))
        cand = [(len(forb.get(t, [])), rng.random(), t) for t in range(p)]
        cand.sort(); nb, _, t = cand[0]
        if nb <= maxkick and (nb == 0 or rng.random() < 0.3):
            for q in forb.get(t, []): del W[q]
            W[(x, R)] = t
        elif old is not None: W[(x, R)] = old
        if len(W) > len(best): best = dict(W)
    return best
def describe(p, W):
    cols = {}
    for (x, R), t in W.items(): cols.setdefault(x, {})[R] = t
    A = {x: affine_agreement(p, c) for x, c in cols.items()}
    return cols, A
if __name__ == "__main__":
    p = int(sys.argv[1]); iters = int(sys.argv[2]); seeds = int(sys.argv[3])
    for s in range(seeds):
        W = run(p, iters, s)
        assert len(conflicts_formula(p, W)) == 0
        cols, A = describe(p, W)
        sizes = sorted((len(c) for c in cols.values()), reverse=True)
        print(f"p={p} seed={s}: |W|={len(W)} dens={len(W)/p/p:.3f} #cols={len(cols)} colsizes={sizes} "
              f"sumA/|W|={sum(A.values())/len(W):.2f} A={sorted(A.values(), reverse=True)}", flush=True)
