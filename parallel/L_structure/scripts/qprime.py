# Common utilities for Problem Q' (prime field p).
# Points (x,R) with label t. Conflict between (x,R),(x',R') iff
#   x!=x', R!=R', R*x' != R'*x, and (t'-t)(R'-R) + m(x,x') == 0,  m=(x+x')(x'-x)^2.
import itertools
def m(x, y, p): return ((x + y) * (y - x) * (y - x)) % p

def conflicts_formula(p, tab):
    pts = list(tab.items()); bad = []
    for (a, ta), (b, tb) in itertools.combinations(pts, 2):
        (x, R), (x2, R2) = a, b
        if x == x2 or R == R2 or (R * x2 - R2 * x) % p == 0: continue
        if ((tb - ta) * (R2 - R) + m(x, x2, p)) % p == 0: bad.append((a, b))
    return bad

def conflicts_lines(p, tab):
    # definition: for each line R=rho0+h x (h,rho0!=0) the map x-> t + x^2/h injective
    bad = set()
    for h in range(1, p):
        hi = pow(h, p - 2, p); buck = {}
        for (x, R), t in tab.items():
            rho0 = (R - h * x) % p
            if rho0 == 0: continue
            buck.setdefault((rho0, (t + x * x * hi) % p), []).append((x, R))
        for vs in buck.values():
            for a, b in itertools.combinations(vs, 2): bad.add(frozenset([a, b]))
    return bad

def affine_agreement(p, col):
    # col: dict R->t ; max #points of {(R,t)} on a non-vertical line
    items = list(col.items()); n = len(items)
    if n <= 2: return n
    best = 1
    for i in range(n):
        R0, t0 = items[i]; cnt = {}
        for j in range(n):
            if j == i: continue
            R1, t1 = items[j]
            s = (t1 - t0) * pow((R1 - R0) % p, p - 2, p) % p
            cnt[s] = cnt.get(s, 0) + 1
        best = max(best, 1 + max(cnt.values()))
    return best
