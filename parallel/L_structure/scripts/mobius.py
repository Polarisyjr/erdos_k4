# Moebius-column family t(x,R)=kappa_x/R on D=F_p^*.  Pair (x,k),(x',k') compatible iff all roots z of
#   k z^2 - (k+k'+m) z + k' = 0 lie in {1, x'/x}  (z=R'/R).  A_x<=2 for every column.
import sys, random, itertools
from qprime import *
def compat_table(p):
    inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]
    C = {}
    for x in range(p):
        for x2 in range(p):
            if x == x2: continue
            mm = m(x, x2, p); ex = (x2 * inv[x]) % p if x != 0 and x2 != 0 else None
            for k in range(1, p):
                for k2 in range(1, p):
                    ok = True
                    for z in range(2, p):
                        if (k * z * z - (k + k2 + mm) * z + k2) % p == 0 and z != ex: ok = False; break
                    C[(x, k, x2, k2)] = ok
    return C
def verify(p, C, trials=300):
    random.seed(1); good = 0
    for _ in range(trials):
        x, x2 = random.sample(range(p), 2); k, k2 = random.randrange(1, p), random.randrange(1, p)
        tab = {(x, R): k * pow(R, p - 2, p) % p for R in range(1, p)}
        tab.update({(x2, R): k2 * pow(R, p - 2, p) % p for R in range(1, p)})
        good += ((len(conflicts_formula(p, tab)) == 0) == C[(x, k, x2, k2)])
    return good, trials
def search(p, C, iters=20000, seed=0):
    rng = random.Random(seed); best = {}
    for restart in range(30):
        cur = {}  # x -> k
        for it in range(iters // 30):
            x = rng.randrange(p)
            if x in cur: continue
            opts = []
            for k in range(1, p):
                bad = [y for y, ky in cur.items() if not C[(x, k, y, ky)]]
                opts.append((len(bad), rng.random(), k, bad))
            opts.sort(); nb, _, k, bad = opts[0]
            if nb <= 1:
                for y in bad: del cur[y]
                cur[x] = k
            if len(cur) > len(best): best = dict(cur)
    return best
if __name__ == "__main__":
    for p in [int(a) for a in sys.argv[1:]]:
        C = compat_table(p)
        if p <= 13: print(f"p={p} verify formula vs brute force: {verify(p, C)}")
        dens = sum(C.values()) / len(C)
        b = search(p, C)
        tab = {(x, R): k * pow(R, p - 2, p) % p for x, k in b.items() for R in range(1, p)}
        nc = len(conflicts_formula(p, tab)) if p <= 23 else 'skip'
        print(f"p={p}: pair-compat density={dens:.3f}  best #cols={len(b)} (frac {len(b)/p:.2f}) conflicts={nc} sol={sorted(b.items())}", flush=True)
