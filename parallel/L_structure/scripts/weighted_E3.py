# Soft annealing: minimise the sum of the L smallest r_Y(u) (u!=0), L=c*sqrt(p); report K_gamma for gamma in (0,1/4,1/2).
import sys, numpy as np, random, math
from weighted_E import rvec, contrib
def run(p, eta, L, steps, seed):
    rng = random.Random(seed); n = int(eta * p); Y = set(rng.sample(range(p), n)); r = rvec(p, Y)
    f = lambda rr: float(np.sum(np.partition(rr[1:], L)[:L]))
    cur = f(r); T = n * n / p
    for s in range(steps):
        yo = rng.choice(tuple(Y)); yi = rng.randrange(p)
        if yi in Y: continue
        Ya = np.array(list(Y)); r2 = r - contrib(p, yo, Ya)
        Yb = np.array([y for y in Y if y != yo] + [yi]); r2 = r2 + contrib(p, yi, Yb)
        new = f(r2)
        if new <= cur or rng.random() < math.exp(-(new - cur) / T):
            Y.discard(yo); Y.add(yi); r = r2; cur = new
        T = max(0.02, T * (1 - 5.0 / steps))
    mean = n * n / p
    return [int(np.sum(r[1:] < g * mean)) if g > 0 else int(np.sum(r[1:] == 0)) for g in (0, 0.25, 0.5)]
p = int(sys.argv[1]); eta = float(sys.argv[2]); steps = int(sys.argv[3]); c = float(sys.argv[4])
L = int(c * p ** 0.5)
for s in range(2):
    print(f"p={p} eta={eta} L={L} steps={steps} seed={s}: [K_0, K_1/4, K_1/2] = {run(p, eta, L, steps, s)}  sqrt(p)={p**0.5:.1f} mean r={int(eta*p)**2/p:.1f}", flush=True)
