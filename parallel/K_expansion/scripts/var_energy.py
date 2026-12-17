# K route, check 1: second-moment (Chebyshev) picture for K(Y).
# N(v)=#{(y,y') in Y^2: m(y,y')=v}, m=(y+y')(y'-y)^2. Var=sum_{v!=0}(N(v)-mu)^2, mu=mean over v!=0.
# Chebyshev: K(Y) <= Var/mu^2. E' would follow from Var=o(p^2.5) (E from Var=O(p^2)).
import numpy as np, random, sys
def Nvec(p, Y):
    Y = np.array(sorted(Y), dtype=np.int64)
    M = ((Y[:, None] + Y[None, :]) * (Y[None, :] - Y[:, None]) ** 2) % p
    return np.bincount(M.ravel(), minlength=p)
def stats(p, Y):
    N = Nvec(p, Y); Nn = N[1:].astype(float); mu = Nn.mean()
    var = ((Nn - mu) ** 2).sum(); K = int((Nn == 0).sum())
    return K, mu, var
def prim_root(p):
    fac = [q for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, int(q**.5) + 1))]
    return next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in fac))
def greedy_avoid(p, C, rng):
    Cm = np.zeros(p, bool); Cm[list(C)] = True
    y = np.arange(p, dtype=np.int64); M = ((y[:, None] + y[None, :]) * (y[None, :] - y[:, None]) ** 2) % p
    A = Cm[M]; np.fill_diagonal(A, False); A[0, :] = True; A[:, 0] = True
    alive = np.ones(p, bool); alive[0] = False; Y = []
    deg = A[:, alive].sum(1)
    while alive.any():
        idx = np.nonzero(alive)[0]; d = deg[idx]; md = d.min()
        v = rng.choice(idx[d == md].tolist()); Y.append(v)
        rem = alive & (A[v] | (np.arange(p) == v)); alive &= ~rem
        deg -= A[:, rem].sum(1)
    return set(Y)
ps = [int(a) for a in sys.argv[1:]] or [1009, 2003, 4001]
rng = random.Random(7)
for p in ps:
    g = prim_root(p); ind = {pow(g, i, p): i for i in range(p - 1)}
    fam = {}
    fam['rand.3'] = set(rng.sample(range(1, p), int(.3 * p)))
    fam['rand.5'] = set(rng.sample(range(1, p), int(.5 * p)))
    fam['interval.3'] = set(range(1, int(.3 * p)))
    fam['QR'] = {x for x in range(1, p) if ind[x] % 2 == 0}
    for k in (3, 6, 12):
        if (p - 1) % k == 0:
            fam[f'cosets{k}'] = {x for x in range(1, p) if ind[x] % k in (0, 1) if True} if k > 3 else {x for x in range(1, p) if ind[x] % k == 0}
    fam['bohr.3'] = {x for x in range(1, p) if min((x * 37) % p, p - (x * 37) % p) < .15 * p}
    fam['geomblock'] = {x for x in range(1, p) if ind[x] < (p - 1) * 0.3}  # 'multiplicative interval'
    if p <= 2003:
        for K in (8, int(p ** .5)):
            C = set(rng.sample(range(1, p), K)); fam[f'greedyC{K}'] = greedy_avoid(p, C, rng)
    for name, Y in fam.items():
        K, mu, var = stats(p, Y); eta = len(Y) / p
        print(f"p={p} {name:12s} eta={eta:.3f} K={K:4d} mu={mu:8.1f} Var/p^2={var/p**2:9.3f} Var/(eta^2p^2)={var/(eta*p)**2:8.3f} Cheb={var/mu**2:9.2f} sqrtp={p**.5:.1f}", flush=True)
