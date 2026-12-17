# Scaling-invariant ansatz for Problem Q':  t(x,R) = x^2 psi(R/x)  (contains C's closed form kappa x^3/R, psi=kappa/z).
# With W = {(x, z x): x in Y, z in F_p^*}:  W independent  <=>  (Y/Y \ {1}) cap B(psi) = empty, where
# B(psi) = { omega != 0,1 : exists z != z' with P(omega)=(omega^2 psi(z') - psi(z))(omega z' - z) + (omega-1)^2(omega+1) = 0,
#            and omega z' != z }.
# (1) verify this equivalence against I_prime's problemQ_pairs for small p, random psi, random Y.
# (2) anneal psi with A(psi)<=3 (fold tables non-concentrated) to minimise |B(psi)|; report min |B| / (p-2).
import itertools, random, sys, math
import numpy as np

def inv(a, p): return pow(a, p - 2, p)

def problemQ_pairs(q, tcl, T):
    bad = set()
    for h in range(1, q):
        hi = inv(h, q); buckets = {}
        for (x, R) in T:
            rho0 = (R - h * x) % q
            if rho0 == 0: continue
            key = (rho0, (tcl[(x, R)] + x * x * hi) % q)
            buckets.setdefault(key, []).append((x, R))
        for vs in buckets.values():
            for a, b in itertools.combinations(vs, 2): bad.add(frozenset([a, b]))
    return bad

def count_table(p, psi):
    # cnt[omega] = #ordered (z,z'), z!=z', omega z' != z, with P(omega)=0
    z = np.arange(1, p); Z, Zp = np.meshgrid(z, z, indexing='ij')
    a = psi[Zp]; b = psi[Z]
    cnt = np.zeros(p, np.int64)
    for w in range(2, p):
        val = ((w * w * a - b) * (w * Zp - Z) + (w - 1) ** 2 * (w + 1)) % p
        ok = (val == 0) & (Z != Zp) & ((w * Zp - Z) % p != 0)
        cnt[w] = ok.sum()
    return cnt

def Bset(p, psi):
    c = count_table(p, psi); return {w for w in range(2, p) if c[w] > 0}

def A_aff(p, psi):
    z = np.arange(1, p); best = 0
    for k in range(p):
        best = max(best, np.bincount((psi[z] - k * z) % p, minlength=p).max())
    return int(best)

out = []
# (1) equivalence check
rng = random.Random(3)
for p in (7, 11, 13):
    ok = 0; n = 0
    for trial in range(60):
        psi = np.array([0] + [rng.randrange(p) for _ in range(p - 1)])
        if trial % 3 == 0: k = rng.randrange(1, p); psi = np.array([0] + [k * inv(zz, p) % p for zz in range(1, p)])
        Y = set(rng.sample(range(1, p), rng.randrange(2, 5)))
        T = [(x, x * zz % p) for x in Y for zz in range(1, p)]
        tcl = {(x, R): x * x * int(psi[R * inv(x, p) % p]) % p for (x, R) in T}
        indep = len(problemQ_pairs(p, tcl, T)) == 0
        B = Bset(p, psi); quot = {y2 * inv(y, p) % p for y in Y for y2 in Y if y != y2}
        n += 1; ok += (indep == (len(quot & B) == 0))
    out.append(f"(1) p={p}: equivalence agrees {ok}/{n}")
print("\n".join(out), flush=True)

# (2) annealing
def anneal(p, iters, seed, Amax=3):
    rng = random.Random(seed)
    while True:
        psi = np.array([0] + [rng.randrange(p) for _ in range(p - 1)])
        if A_aff(p, psi) <= Amax: break
    cnt = count_table(p, psi); cur = int((cnt[2:] > 0).sum()); best = cur; bestpsi = psi.copy()
    for it in range(iters):
        T = 1.5 * (1 - it / iters) + 0.05
        z0 = rng.randrange(1, p); old = psi[z0]; psi[z0] = rng.randrange(p)
        if A_aff(p, psi) > Amax: psi[z0] = old; continue
        newcnt = count_table(p, psi); new = int((newcnt[2:] > 0).sum())
        if new <= cur or rng.random() < math.exp((cur - new) / T):
            cur = new; cnt = newcnt
            if cur < best: best = cur; bestpsi = psi.copy()
        else: psi[z0] = old
    return best, bestpsi

for p, iters in ((11, 1500), (13, 1500), (17, 1200), (19, 1000), (23, 800), (29, 600), (31, 500)):
    res = [anneal(p, iters, s) for s in range(2)]
    b, ps = min(res, key=lambda r: r[0])
    # kappa/z reference
    ref = min(len(Bset(p, np.array([0] + [k * inv(zz, p) % p for zz in range(1, p)]))) for k in range(1, p))
    rnd = len(Bset(p, np.array([0] + [random.Random(p).randrange(p) for _ in range(p - 1)])))
    line = f"(2) p={p}: min|B(psi)| over A(psi)<=3 (annealed) = {b} of {p-2} omegas ({b/(p-2):.2f}); best kappa/z: {ref}; random psi: {rnd}; best psi={ps[1:].tolist()}"
    print(line, flush=True)
