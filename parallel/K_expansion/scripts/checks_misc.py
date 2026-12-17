# K route, check 4: (i) identity E_m(Y) = sum_{v!=0} N(v)^2 = sum_{rho!=0} Lambda_rho(Z) (+ v=0 split), Z=2Y,
#   Lambda_rho(Z) = #{(a,b) in Z^2, a!=+-b : alpha a+beta b in Z, beta a+alpha b in Z}, alpha=(rho^3-1)/(2rho), beta=(rho^3+1)/(2rho).
# (ii) phi-side: D = multiplicative subgroup H (index k), phi = kappa/R  ->  |V\0| ~ |D|/2 ; anneal from it.
import numpy as np, random, sys
sys.path.insert(0, __import__('os').path.dirname(__file__))
from vphi_min import run as vrun
def Ninv(p, Y):
    Y = np.array(sorted(Y)); M = ((Y[:, None] + Y[None, :]) * (Y[None, :] - Y[:, None]) ** 2) % p
    return np.bincount(M.ravel(), minlength=p)
rng = random.Random(3)
for p in (31, 61, 101, 211):
    for trial in range(3):
        Y = set(rng.sample(range(1, p), rng.randint(p // 5, p // 2)))
        E = int((Ninv(p, Y)[1:].astype(np.int64) ** 2).sum())
        Z = np.zeros(p, bool); Z[[(2 * y) % p for y in Y]] = True; zs = np.nonzero(Z)[0]
        inv2 = pow(2, p - 2, p); L = 0
        for rho in range(1, p):
            ir = pow(rho, p - 2, p); al = (pow(rho, 3, p) - 1) * inv2 * ir % p; be = (pow(rho, 3, p) + 1) * inv2 * ir % p
            a = zs[:, None]; b = zs[None, :]
            ok = Z[(al * a + be * b) % p] & Z[(be * a + al * b) % p] & ((a - b) % p != 0) & ((a + b) % p != 0)
            L += int(ok.sum())
        print(f"identity p={p} |Y|={len(Y)}: E={E} sum_rho Lambda_rho={L} equal={E==L}", flush=True)
def prim_root(p):
    fac = [q for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, int(q**.5) + 1))]
    return next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in fac))
nrng = np.random.default_rng(5)
for p in (61, 101, 151, 211, 421):
    g = prim_root(p)
    for k in (2, 3, 4, 6):
        if (p - 1) % k: continue
        H = sorted({pow(g, k * i, p) for i in range((p - 1) // k)})
        V = {((pow(R2, p - 2, p) - pow(R, p - 2, p)) * (R2 - R)) % p for R in H for R2 in H if R != R2} - {0}
        b, ph = vrun(p, H, 2500, nrng, 'inv')
        print(f"subgroup p={p} k={k} |D|={len(H)}: |V(kappa/R)\\0|={len(V)} (=|D|/2? {len(H)/2}); annealed min from inv={b}", flush=True)
