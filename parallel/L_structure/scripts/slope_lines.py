# Homogeneous ansatz: columns are full lines t(x,R)=a*R+b_x (shared slope a!=0), D=F_p.
# Pair criterion (full domains): (b'-b)^2-4a*m(x,x') nonsquare (m!=0); b'=b if m=0. Verified by brute force p<=13.
import sys, random
from qprime import m, conflicts_formula
from mobius import search
def leg(v, p): v %= p; return 0 if v == 0 else (1 if pow(v, (p - 1) // 2, p) == 1 else -1)
def table(p, a):
    C = {}
    for x in range(p):
        for x2 in range(p):
            if x == x2: continue
            mm = m(x, x2, p)
            for b in range(p):
                for b2 in range(p):
                    C[(x, b, x2, b2)] = (b == b2) if mm == 0 else (leg((b2 - b) ** 2 - 4 * a * mm, p) == -1)
    return C
def search2(p, C):   # adapt mobius.search (labels 1..p-1) to labels 0..p-1 by shifting
    C2 = {(x, k, y, l): C[(x, k - 1, y, l - 1)] for (x, k0, y, l0) in C for k, l in [(k0 + 1, l0 + 1)] if k <= p - 1 and l <= p - 1}
    return search(p, C2)
for p in [int(v) for v in sys.argv[1:]]:
    for a in (1, next(v for v in range(2, p) if leg(v, p) == -1)):
        C = table(p, a)
        if p <= 13:
            rng = random.Random(0); ok = 0
            for _ in range(200):
                x, x2 = rng.sample(range(p), 2); b, b2 = rng.randrange(p), rng.randrange(p)
                tab = {(x, R): (a * R + b) % p for R in range(p)}; tab.update({(x2, R): (a * R + b2) % p for R in range(p)})
                ok += ((len(conflicts_formula(p, tab)) == 0) == C[(x, b, x2, b2)])
            print(f"p={p} a={a}: criterion check {ok}/200")
        best = search2(p, C)
        print(f"p={p} a={a}: best #cols={len(best)} ratio/sqrt(p)={len(best)/p**0.5:.2f}", flush=True)
