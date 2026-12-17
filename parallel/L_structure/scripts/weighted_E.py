# Numerical sanity check of the weighted hypothesis E'_gamma used by the robust J1 (Theorem L1):
#   K_gamma(Y) = #{u in F_p^*: r_Y(u) < gamma*|Y|^2/p},  r_Y(u)=#{(y,y') in Y^2, y!=y', m(y,y')=u}.
# Annealing (swap moves) to MAXIMISE K_gamma at fixed |Y|=eta*p. Compare with K_0 (= J's K(Y)).
import sys, numpy as np, random, math
def rvec(p, Y):
    Y = np.array(sorted(Y)); a, b = np.meshgrid(Y, Y, indexing='ij'); mask = a != b
    v = ((a + b) * (b - a) % p * (b - a) % p)[mask] % p
    return np.bincount(v, minlength=p)
def contrib(p, y, Yarr):
    Yarr = Yarr[Yarr != y]; v = ((y + Yarr) * (Yarr - y) % p * (Yarr - y)) % p
    return 2 * np.bincount(v, minlength=p)   # ordered pairs both ways (m symmetric)
def K_of(r, thr): return int(np.sum(r[1:] < thr))
def anneal(p, eta, gamma, steps, seed):
    rng = random.Random(seed); n = int(eta * p)
    Y = set(rng.sample(range(p), n)); r = rvec(p, Y); thr = gamma * n * n / p
    cur = K_of(r, thr); best = cur; T = 2.0
    for s in range(steps):
        yo = rng.choice(tuple(Y)); yi = rng.randrange(p)
        if yi in Y: continue
        Ya = np.array(list(Y)); r2 = r - contrib(p, yo, Ya)
        Yb = np.array([y for y in Y if y != yo] + [yi]); r2 = r2 + contrib(p, yi, Yb)
        new = K_of(r2, thr)
        if new >= cur or rng.random() < math.exp((new - cur) / T):
            Y.discard(yo); Y.add(yi); r = r2; cur = new; best = max(best, cur)
        T = max(0.05, T * 0.9995)
    return best, K_of(r, 1e-9)
if __name__ == "__main__":
    gamma = float(sys.argv[1])
    for p in [int(a) for a in sys.argv[2:]]:
        for eta in (0.25, 0.5):
            res = [anneal(p, eta, gamma, 6000, s) for s in range(2)]
            rnd = K_of(rvec(p, random.Random(9).sample(range(p), int(eta * p))), gamma * int(eta * p) ** 2 / p)
            print(f"gamma={gamma} p={p} eta={eta}: random Y K_gamma={rnd}; annealed max K_gamma={[a for a,b in res]} (K_0 at end {[b for a,b in res]}) sqrt(p)={p**0.5:.1f}", flush=True)
