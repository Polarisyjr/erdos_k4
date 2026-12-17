# Round 11b: cross-check of the claims in route_round11_algebraic_rigidity_and_quadratic_bounds.md
# (Theorems 2 and 4(2)) against the round-11b classification.
#  (P) pencil alpha_tau = a^2 + tau (b^2 - a e): homogeneity, base-point edge counts vs
#      (q-1)^2 (q-2)(q-3)/2 + [2/tau nonzero square] q (q-1)^2, the map (s,u,m) -> (mu s, u, mu m),
#      alpha(G_O) at q = 5,7,9.
#  (N) alpha_1 = -ab: size of S(alpha) = {tau: alpha o tau - alpha in span{1,a,b}}, edges of G_X0 at
#      all base points, and G_X0 (x0 = t) versus G_O[-ab + t a^2].
import sys
import numpy as np
from round11b_common import GF, alpha_table, local_graph_fast, edge_keyset, mis, homogeneity_profile
for q in [5, 7, 9]:
    F = GF(q)
    A, M = F.A, F.M
    sq = set(int(M[x, x]) for x in range(1, q))
    a = np.arange(q)[:, None, None]
    b = np.arange(q)[None, :, None]
    e = np.arange(q)[None, None, :]
    for tau in range(1, q):
        T = A[M[a, a] * np.ones((1, q, q), dtype=np.int64), M[tau, A[M[b, b], F.neg[M[a, e]]]]]
        good, _ = homogeneity_profile(F, T)
        k, E = local_graph_fast(F, T)
        ind = 1 if int(F.D[2 % q if q != 9 else F.two, tau]) in sq else 0
        pred = (q - 1) ** 2 * (q - 2) * (q - 3) // 2 + ind * q * (q - 1) ** 2
        ks = edge_keyset(k, E)
        okmu = True
        for mu in range(2, q):
            img = set()
            q1 = k.max() + 1
            def mp(c):
                s, rest = divmod(c, q1 * q1)
                u, m = divmod(rest, q1)
                return (int(M[mu, s]) * q1 + u) * q1 + int(M[mu, m])
            img = {tuple(sorted((mp(x), mp(y)))) for x, y in ks}
            okmu &= (img == ks)
        es = set()
        for X0 in [(x0, y0, 0, w0) for x0 in range(q) for y0 in range(q) for w0 in range(q)][::7]:
            kk, EE = local_graph_fast(F, T, X0)
            es.add(len(EE))
        line = f"q={q} tau={tau}: homogeneous {good == q ** 3}; e(G_O)={len(E)} predicted {pred} ({len(E) == pred}); " \
               f"edge counts at sampled base points {sorted(es)}; (s,u,m)->(mu s,u,mu m) automorphism for all mu: {okmu}"
        if tau == 1 or q <= 7:
            line += f"; alpha(G_O)={mis(len(k), E, tl=120)[0]}"
        print(line, flush=True)
    # (N) -ab
    T = (F.neg[M[a, b]] * np.ones((1, 1, q), dtype=np.int64))
    good, _ = homogeneity_profile(F, T)
    cnt = {}
    for x0 in range(q):
        vals = set()
        for y0 in range(q):
            for w0 in range(q):
                kk, EE = local_graph_fast(F, T, (x0, y0, 0, w0))
                vals.add(len(EE))
        # compare with G_O of -ab + x0 a^2 (= alpha o tau^{-1} mod span{1,a,b})
        T2 = A[T, M[x0, M[a, a]] * np.ones((1, q, q), dtype=np.int64)]
        k2, E2 = local_graph_fast(F, T2)
        kk, EE = local_graph_fast(F, T, (x0, 0, 0, 0))
        same = edge_keyset(kk, EE) == edge_keyset(k2, E2)
        cnt[x0] = (sorted(vals), same)
    print(f"q={q} alpha=-ab: |S(alpha)| = {good} = q^2 (only x0 = 0); per x0: (edge counts over (y0,w0), "
          f"G_X0 == G_O[-ab + x0 a^2]) = {cnt}", flush=True)
