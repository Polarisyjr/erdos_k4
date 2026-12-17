"""round10c: degree of G_{X0} for alpha=a^2 (round9b sec 4.1 claim: (q-3)-regular)."""
import sys, random
from collections import Counter
from round10c_common import GF, falpha_family
from round10c_slope import direct_GX0
for q in (5, 7):
    F = GF(q)
    alpha = {(a, b, e): F.mul[a][a] for a in range(q) for b in range(q) for e in range(q)}
    fam, params = falpha_family(F, alpha)
    rng = random.Random(q)
    degs = Counter()
    for _ in range(5):
        X0 = rng.randrange(q ** 4)
        V, lab, E, far = direct_GX0(fam, params, q, X0)
        d = Counter()
        for i, j in E:
            d[i] += 1; d[j] += 1
        degs.update(d[i] for i in range(len(V)))
    print(f"[9b v5 regularity] q={q}: degree distribution of G_X0 over 5 base points: {dict(degs)} (claim q-3={q-3})")
