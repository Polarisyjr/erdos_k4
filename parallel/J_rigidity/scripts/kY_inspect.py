import sys; sys.path.insert(0, 'scripts')
from kY_search import run, mtab
def primitive_root(p):
    fs = [f for f in range(2, p) if (p - 1) % f == 0 and all(f % d for d in range(2, f))]
    for g in range(2, p):
        if all(pow(g, (p - 1) // f, p) != 1 for f in fs): return g
def dlog(p):
    g = primitive_root(p); L = {}; x = 1
    for k in range(p - 1): L[x] = k; x = x * g % p
    return L
for p, eta in ((61, .25), (151, .25), (211, .125), (211, .25)):
    K, Y = run(p, eta, 20000, 0)
    L = dlog(p); m = mtab(p)
    M = {int(m[a, b]) for a in Y for b in Y if a != b}
    miss = sorted(set(range(1, p)) - M)
    print(f"p={p} eta={eta} K={K} Y={Y}")
    for k in (2, 3, 4, 5, 6):
        if (p - 1) % k == 0:
            print(f"  index {k}: Y dlog mod k counts", [sum(1 for y in Y if L[y] % k == j) for j in range(k)],
                  " missing dlog mod k counts", [sum(1 for v in miss if L[v] % k == j) for j in range(k)])
    print("  Y symmetric? |Y cap -Y|=", sum(1 for y in Y if (p - y) in Y))
