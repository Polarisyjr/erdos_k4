"""Heuristic only: greedy / local search for parallelogram-free subfamilies of the translation family
F_trans = {lines of direction s(a)=(1,a,a^2,a^3) through every point} in F_p^4 (p prime >= 5).
Quadrilaterals in F_trans are exactly parallelograms (any 3 or 4 distinct directions are independent).
Constraint: in each plane z+span(s(a),s(a')), at most one of the two direction classes has >= 2 chosen lines.
"""
import sys, random, itertools

def run(p, seeds=3, passes=4):
    s = [(1, a, a * a % p, a ** 3 % p) for a in range(p)]
    # coordinates: line of dir a <-> its point at x=0: (0,y,z,w)
    def plane_key(a, a2, P):
        # canonical id of plane P + span(s(a), s(a2)), P with x=0: move along s(a2) and s(a) ... use invariant:
        # two functionals vanishing on s(a), s(a2); compute basis of annihilator once per pair.
        return tuple(sum(f[i] * P[i] for i in range(4)) % p for f in ann[(min(a, a2), max(a, a2))])
    ann = {}
    for a in range(p):
        for a2 in range(a + 1, p):
            # annihilator of span(s(a), s(a2)) : brute force over functionals
            basis = []
            for f in itertools.product(range(p), repeat=4):
                if not any(f): continue
                if sum(f[i] * s[a][i] for i in range(4)) % p or sum(f[i] * s[a2][i] for i in range(4)) % p: continue
                # keep if independent of basis
                if len(basis) == 0: basis.append(f); continue
                g = basis[0]
                indep = any((f[i] * g[j] - f[j] * g[i]) % p for i in range(4) for j in range(4))
                if indep: basis.append(f); break
            ann[(a, a2)] = basis
    lines = [(a, (0, y, z, w)) for a in range(p) for y in range(p) for z in range(p) for w in range(p)]
    best = 0
    for seed in range(seeds):
        rng = random.Random(seed)
        cnt = {}   # (a, a2, planekey) -> number of chosen dir-a lines in that plane
        chosen = set()
        def ok(L):
            a, P = L
            for a2 in range(p):
                if a2 == a: continue
                k = plane_key(a, a2, P)
                na = cnt.get((a, a2, k), 0) + 1
                nb = cnt.get((a2, a, k), 0)
                if na >= 2 and nb >= 2: return False
            return True
        def add(L, sgn):
            a, P = L
            for a2 in range(p):
                if a2 == a: continue
                k = plane_key(a, a2, P)
                cnt[(a, a2, k)] = cnt.get((a, a2, k), 0) + sgn
        order = lines[:]
        for _ in range(passes):
            rng.shuffle(order)
            for L in order:
                if L not in chosen and ok(L):
                    chosen.add(L); add(L, 1)
            # random kick: drop 10%
            if _ < passes - 1:
                for L in rng.sample(sorted(chosen), len(chosen) // 10):
                    chosen.discard(L); add(L, -1)
        best = max(best, len(chosen))
        print(f"p={p} seed={seed}: {len(chosen)} lines, density {len(chosen)/p**4:.3f}", flush=True)
    return best

if __name__ == '__main__':
    for p in [int(x) for x in sys.argv[1:]] or [5, 7]:
        run(p)
