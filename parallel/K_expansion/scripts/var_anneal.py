# K route, check 2: adversarial search for Y (|Y|=eta p) MAXIMIZING Var = sum_{v!=0}(N(v)-mu)^2
# (equivalently the energy sum N(v)^2, since sum N is fixed). Tests conjecture VarC: Var <= C(eta) p^2.
import numpy as np, random, sys, math
def run(p, eta, steps, seed):
    rng = np.random.default_rng(seed)
    allx = np.arange(1, p); Yl = rng.choice(allx, int(eta * p), replace=False)
    inY = np.zeros(p, bool); inY[Yl] = True
    y = np.arange(p, dtype=np.int64); M = ((y[:, None] + y[None, :]) * (y[None, :] - y[:, None]) ** 2) % p
    def Nfull():
        Ys = np.nonzero(inY)[0]; return np.bincount(M[np.ix_(Ys, Ys)].ravel(), minlength=p).astype(np.int64)
    N = Nfull(); E = int((N[1:] ** 2).sum()); best = E
    T0 = 2.0 * p
    for s in range(steps):
        T = T0 * (1 - s / steps) + 1e-9
        a = int(rng.choice(np.nonzero(inY)[0])); b = int(rng.choice(np.nonzero(~inY)[0][1:] if not inY[0] else np.nonzero(~inY)[0]))
        if b == 0: continue
        # remove a
        Ys = np.nonzero(inY)[0]
        va = M[a, Ys]; dN = np.bincount(va, minlength=p) * 2; dN[0] -= 1  # pairs (a,y),(y,a); (a,a) counted once
        inY2 = inY.copy(); inY2[a] = False; inY2[b] = True; Ys2 = np.nonzero(inY2)[0]
        vb = M[b, Ys2]; dP = np.bincount(vb, minlength=p) * 2; dP[0] -= 1
        N2 = N - dN + dP; E2 = int((N2[1:] ** 2).sum())
        if E2 >= E or rng.random() < math.exp((E2 - E) / T):
            N, E, inY = N2, E2, inY2; best = max(best, E)
    Ys = np.nonzero(inY)[0]; N = Nfull(); Nn = N[1:].astype(float); mu = Nn.mean(); var = ((Nn - mu) ** 2).sum()
    return var, mu, int((Nn == 0).sum())
for p in [int(a) for a in sys.argv[1:]] or (211, 401, 809):
    for eta in (0.2, 0.4):
        var, mu, K = run(p, eta, 6000 if p < 500 else 4000, p)
        print(f"p={p} eta={eta} maxVar/p^2={var/p**2:.3f} maxVar/(eta p)^2={var/(eta*p)**2:.3f} K={K} Cheb={var/mu**2:.1f}", flush=True)
