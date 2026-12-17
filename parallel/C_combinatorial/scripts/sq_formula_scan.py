# Scan closed-form t_{u,r} = kappa * u^i * r (q prime) for the b0=s^2 full-labelling condition
#   t_{u,r} - t_{u',r'} != delta (1/u + 1/u')  on all matched clique pairs.
import sys
def check(q, i, kappa):
    inv = lambda x: pow(x % q, q - 2, q)
    t = lambda u, r: kappa * pow(u, i % (q - 1), q) * r % q
    for u in range(1, q):
        for r in range(1, q):
            for u2 in range(1, q):
                if u2 == u: continue
                for r2 in range(1, q):
                    if r2 == r: continue
                    den = (r * u - r2 * u2) % q
                    if den == 0: continue
                    d = (r2 * inv(u2) - r * inv(u) + (r - r2) ** 2 * inv(den)) % q
                    c = d * (inv(u) + inv(u2)) % q
                    if (t(u, r) - t(u2, r2)) % q == c:
                        return False
    return True
for q in [int(x) for x in sys.argv[1].split(",")]:
    good = [(i, k) for i in range(-2, 3) for k in range(1, q) if check(q, i, k)]
    print(f"q={q}: (i, kappa) with t = kappa u^i r giving a full labelling: {good}", flush=True)
