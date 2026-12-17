# (1) refute "dense Y => M(Y) contains a full square class": greedy Y independent in G_{v1} u G_{v2}
# (2) sanity check of incidence lemma: #{(R*,R): V(R*,R) in T} <= p*sqrt(A*p*|T|) + p*|T|
import random, math
def is_sq(a, p): return pow(a % p, (p - 1) // 2, p) == 1
def m(y, z, p): return ((y + z) * (z - y) ** 2) % p
def A_aff(phi, p):  # max points of graph on a non-vertical line, domain F_p^*
    best = 0
    D = list(range(1, p))
    for k in range(p):
        cnt = {}
        for R in D:
            c = (phi[R] - k * R) % p; cnt[c] = cnt.get(c, 0) + 1
        best = max(best, max(cnt.values()))
    return best
out = []
for p in (101, 211, 401, 809, 1601):
    v1 = 1; v2 = next(v for v in range(2, p) if not is_sq(v, p))
    order = list(range(1, p)); random.Random(p).shuffle(order)
    Y = []
    for y in order:
        if all(m(y, z, p) not in (v1, v2) for z in Y): Y.append(y)
    M = {m(a, b, p) for a in Y for b in Y if a != b}
    out.append(f"(1) p={p}: greedy |Y|={len(Y)} = {len(Y)/(p-1):.3f}(p-1); v1={v1} in M? {v1 in M}; v2={v2} (nonsq) in M? {v2 in M}")
rng = random.Random(5)
worst = 0
for p in (31, 61):
    for trial in range(60):
        mode = trial % 3
        if mode == 0: phi = {R: rng.randrange(p) for R in range(1, p)}
        elif mode == 1:
            k = rng.randrange(1, p); phi = {R: (k * R + (rng.randrange(p) if rng.random() < .3 else 0)) % p for R in range(1, p)}
        else: phi = {R: (rng.randrange(1, p) * pow(R, p - 2, p) + (R * R if rng.random() < .5 else 0)) % p for R in range(1, p)}
        A = A_aff(phi, p)
        T = set(rng.sample(range(1, p), rng.randrange(1, p // 3)))
        I = sum(1 for a in range(1, p) for b in range(1, p) if a != b and ((phi[b] - phi[a]) * (b - a)) % p in T)
        bound = (p - 1) * math.sqrt(A * (p - 1) * len(T)) + (p - 1) * len(T)
        worst = max(worst, I / bound)
out.append(f"(2) incidence lemma: max over 120 random (phi,T) of I/bound = {worst:.3f} (must be <=1)")
print("\n".join(out))
