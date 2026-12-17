# Exact Hoffman ratio bound for the clique conflict graph H_kappa of the family
# b0=s^2, lambda = 2s/u + kappa*r/u^2 (clique-constant).  Edge (u,r)~(u',r') iff matched (u!=u', r!=r',
# ru!=r'u') and t - t' = delta*(1/u+1/u'), delta = r'/u' - r/u + (r-r')^2/(ru - r'u')  [Lemma 4.2].
# H_kappa is a Cayley graph on (K^*)^2 (checked by brute force for small q); eigenvalues via 2D FFT.
import sys, numpy as np
def edge(q, k, u, r, u2, r2):
    if u == u2 or r == r2 or (r * u - r2 * u2) % q == 0: return False
    iv = lambda a: pow(a % q, q - 2, q)
    d = (r2 * iv(u2) - r * iv(u) + (r - r2) ** 2 * iv(r * u - r2 * u2)) % q
    t, t2 = k * r * iv(u * u) % q, k * r2 * iv(u2 * u2) % q
    return (t - t2 - d * (iv(u) + iv(u2))) % q == 0
def gen(q):
    for g in range(2, q):
        if all(pow(g, (q - 1) // pr, q) != 1 for pr in {p for p in range(2, q) if (q - 1) % p == 0 and all(p % d for d in range(2, p))}): return g
for q in map(int, sys.argv[2:]):
    k = int(sys.argv[1]) % q; n = q - 1; g = gen(q)
    lg = {pow(g, i, q): i for i in range(n)}
    Gam = np.zeros((n, n))
    for u2 in range(1, q):
        for r2 in range(1, q):
            if edge(q, k, 1, 1, u2, r2): Gam[lg[u2], lg[r2]] = 1
    if q <= 13:   # Cayley check
        rng = np.random.default_rng(0); ok = True
        for _ in range(3000):
            u, r, u2, r2 = map(int, rng.integers(1, q, 4))
            e1 = edge(q, k, u, r, u2, r2); e2 = Gam[(lg[u2] - lg[u]) % n, (lg[r2] - lg[r]) % n] == 1
            ok &= (e1 == e2)
        assert ok, "not Cayley"
    ev = np.real(np.fft.fft2(Gam)); d = Gam.sum(); lmin = ev.min()
    hof = (-lmin) / (d - lmin)
    print(f"q={q} kappa={k}: degree={int(d)}, lambda_min={lmin:.2f}, sqrt(q)={q**0.5:.2f}, Hoffman ratio <= {hof:.3f}, ratio*sqrt(q)={hof*q**0.5:.2f}")
