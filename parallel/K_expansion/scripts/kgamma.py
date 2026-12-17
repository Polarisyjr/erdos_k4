# K route, check 5 (route L request): weighted exceptional set K_gamma(Y)=#{u!=0: N(u) < gamma |Y|^2/p}
# vs Chebyshev bound Var/((1-gamma')^2 mu^2), gamma' = gamma*|Y|^2/(p*mu).
import sys, random, numpy as np
sys.path.insert(0, 'scripts')
import importlib.util
spec = importlib.util.spec_from_file_location('ve', 'scripts/var_energy.py')
src = open('scripts/var_energy.py').read().split('ps = [int(a)')[0]; ns = {}; exec(src, ns)
rng = random.Random(11)
for p in (1009, 2003, 4001):
    fam = {'rand.25': set(rng.sample(range(1, p), p // 4)), 'interval.25': set(range(1, p // 4)),
           'bohr.25': {x for x in range(1, p) if min((x * 37) % p, p - (x * 37) % p) < .125 * p}}
    if p <= 2003:
        fam['greedyC8'] = ns['greedy_avoid'](p, set(rng.sample(range(1, p), 8)), rng)
        fam['greedyCsqrt'] = ns['greedy_avoid'](p, set(rng.sample(range(1, p), int(p ** .5))), rng)
    for name, Y in fam.items():
        N = ns['Nvec'](p, Y)[1:].astype(float); mu = N.mean(); var = ((N - mu) ** 2).sum(); n = len(Y)
        out = []
        for g in (0.25, 0.5):
            thr = g * n * n / p; Kg = int((N < thr).sum()); gp = thr / mu
            out.append(f"K_{g}={Kg} (Cheb {var/((1-gp)**2*mu**2):.0f})")
        print(f"p={p} {name:12s} eta={n/p:.3f} K0={int((N==0).sum())} " + " ".join(out), flush=True)
