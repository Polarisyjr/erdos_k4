#!/usr/bin/env python3
"""Round 10b: numerical checks of the two-slice injection bound (Theorem 2.1).

For a colouring of K_q (prime q) and times t != u, every triple (X, l, m) with
x_X = t, l red, m blue through X is sent to the unordered pair {l(u), m(u)}.
Theorem 2.1: under 2+2-freeness this map is injective (B1); under RRBB-freeness
alone each ordered pair (red end, blue end) is hit at most once.
Reports, per colouring: max multiplicity over all (t,u), I_RB(t), the pair
counts q*C(q^2,2) (all pairs) and q^4*|D|/2 (pairs with z-difference in
(u-t)*D, D=(C-C)\\{0}), and checks I_cross <= q^5 |D| / 2.

usage: round10b_bounds.py            (built-in constructions, q=5,7)
       round10b_bounds.py q file     (colouring file "a b c d e col")
"""
import sys
from collections import Counter


def constr(q, name):
    out = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                for d in range(q):
                    for e in range(q):
                        col = 0
                        if name == 'KC':
                            if c == 0 and a != 0: col = 1
                            elif a == 0 and 1 <= c <= (q - 1) // 2: col = 2
                        elif name == 'A4':
                            if a == 0: col = 1
                            elif c == 0: col = 2
                        elif name == 'K2':
                            if a == 0 and c == 1: col = 2
                            elif (c == 0 and a != 0) or (c == 1 and a == 1): col = 1
                        if col: out.append((a, b, c, d, e, col))
    return out


def analyse(q, cols, label):
    pt = lambda L, x: (x, (L[0] * x + L[1]) % q, (L[2] * x + L[3]) % q, (L[1] * x + L[4]) % q)
    by = {}
    for L in cols:
        for x in range(q):
            by.setdefault(pt(L, x), []).append(L)
    classes = sorted({L[2] for L in cols})
    D = {(c1 - c2) % q for c1 in classes for c2 in classes} - {0}
    Itot = Icross = 0
    for X, ls in by.items():
        for l in ls:
            for m in ls:
                if l[5] == 1 and m[5] == 2:
                    Itot += 1; Icross += (l[2] != m[2])
    worst_un = worst_or = 0; It = Counter()
    for t in range(q):
        for u in range(q):
            if u == t: continue
            un = Counter(); orc = Counter()
            for X, ls in by.items():
                if X[0] != t: continue
                R = [l for l in ls if l[5] == 1]; B = [m for m in ls if m[5] == 2]
                for l in R:
                    Yr = pt(l, u)
                    for m in B:
                        Yb = pt(m, u)
                        un[frozenset((Yr, Yb))] += 1; orc[(Yr, Yb)] += 1
                        if u == (t + 1) % q: It[t] += 1
            worst_un = max(worst_un, max(un.values(), default=0))
            worst_or = max(worst_or, max(orc.values(), default=0))
    allpairs = q * q * q * (q * q - 1) // 2 * q  # summed over t: q * [q * C(q^2,2)]
    print(f"{label}: q={q} classes={classes} I_RB={Itot} I_cross={Icross}  "
          f"max mult per unordered pair={worst_un} per ordered pair={worst_or}  "
          f"bound all={allpairs} (=(q^6-q^4)/2)  cross bound q^5|D|/2={q**5*len(D)//2}  "
          f"I_cross<=bound: {Icross <= q**5*len(D)/2}")


if __name__ == '__main__':
    if len(sys.argv) == 3:
        q = int(sys.argv[1])
        cols = [tuple(int(t) for t in line.split()) for line in open(sys.argv[2]) if line.strip()]
        analyse(q, cols, sys.argv[2].split('/')[-1])
    else:
        for q in (5, 7):
            for name in ('KC', 'A4', 'K2'):
                analyse(q, constr(q, name), name)
