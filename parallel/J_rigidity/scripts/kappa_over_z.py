# psi = kappa/z (C's closed form t = kappa x^3/R).  omega in B iff exists s=z/z' not in {0,1,omega} with
#   kappa (omega^2 s - 1)(omega - s) + s (omega-1)^2 (omega+1) = 0.
# Report min over kappa of |B|/(p-2) and the max density of Y with Y/Y avoiding B (greedy), to see the Weil p/2 regime.
import numpy as np, random
def Bk(p, k):
    s = np.arange(2, p)  # s != 0,1
    B = []
    for w in range(2, p):
        val = (k * (w * w * s - 1) * (w - s) + s * (w - 1) ** 2 * (w + 1)) % p
        ok = (val == 0) & (s != w)
        if ok.any(): B.append(w)
    return set(B)
def greedy_Y(p, B, seed):
    order = list(range(1, p)); random.Random(seed).shuffle(order); Y = []
    for y in order:
        if all((y * pow(z, p - 2, p)) % p not in B and (z * pow(y, p - 2, p)) % p not in B for z in Y): Y.append(y)
    return Y
for p in (13, 17, 19, 23, 29, 31, 37, 41, 53, 61, 79, 101, 131, 151, 199):
    best = min(((len(Bk(p, k)), k) for k in range(1, p)))
    B = Bk(p, best[1]); Y = max((greedy_Y(p, B, s) for s in range(5)), key=len)
    print(f"p={p}: min_kappa |B|={best[0]} (kappa={best[1]}), |B|/(p-2)={best[0]/(p-2):.2f}; greedy |Y| with Y/Y avoiding B: {len(Y)} ({len(Y)/(p-1):.2f}(p-1)), sqrt(p)={p**.5:.1f}", flush=True)
