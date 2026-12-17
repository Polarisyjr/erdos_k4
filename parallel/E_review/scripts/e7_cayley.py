"""Referee E: sanity test of the endpoint-counting lemma on a simple algebraic graph with a known
answer: Cayley graph on F_p^3 with symmetric generating curve S={(t,t^3,t^5): t != 0}.
Hypotheses (W_j irreducible, generic j-walk fibre {sum c(t_i)=w} geometrically irreducible of dim
j-3 for j>=4) are expected for p>5.  We compute the exact distribution of (T^4)_{xy}=N4(y-x) by FFT,
the Hoffman ratio bound from exact eigenvalues, and (small p) the exact independence number."""
import sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
for p in map(int, sys.argv[1:]):
    ind = np.zeros((p, p, p))
    S = [(t % p, pow(t, 3, p), pow(t, 5, p)) for t in range(1, p)]
    for s in S: ind[s] += 1
    F = np.fft.fftn(ind)
    eig = np.real(F)                       # eigenvalues (S symmetric)
    d = p - 1
    lam_min = eig.min()
    hoff = -lam_min / (d - lam_min)
    N4 = np.rint(np.real(np.fft.ifftn(F**4))).ravel()
    N4o = N4[1:]
    mean = N4o.mean()
    bad = np.abs(N4o - mean) > 3 * np.sqrt(mean) * 2
    out = (f'p={p}: n={p**3} d={d} lam_min={lam_min:.2f} (={lam_min/np.sqrt(p):.2f} sqrt p) Hoffman alpha/n <= {hoff:.3f}; '
           f'N4 over w!=0: mean/p={mean/p:.3f} rel_std={N4o.std()/mean:.3f} max/mean={N4o.max()/mean:.2f} '
           f'frac(|N4-mean|>6sqrt(mean))={bad.mean():.4f} mass there={N4o[bad].sum()/N4o.sum():.4f}; lemma rate p^(-1/6)={p**(-1/6):.3f}')
    if p <= 11:
        idx = lambda v: (v[0] % p) * p * p + (v[1] % p) * p + (v[2] % p)
        edges = set()
        for x in range(p**3):
            a, b, c = x // (p * p), (x // p) % p, x % p
            for s in S:
                y = idx((a + s[0], b + s[1], c + s[2]))
                edges.add((min(x, y), max(x, y)))
        edges = sorted(edges); M = lil_matrix((len(edges), p**3))
        for k, (i, j) in enumerate(edges): M[k, i] = 1; M[k, j] = 1
        res = milp(-np.ones(p**3), constraints=LinearConstraint(M.tocsr(), -np.inf, 1), integrality=np.ones(p**3),
                   bounds=Bounds(0, 1), options={'time_limit': 120})
        out += f'; MIS in [{-res.fun:.0f}, {-res.mip_dual_bound:.0f}] -> ratio {-res.fun/p**3:.3f}'
    print(out, flush=True)
