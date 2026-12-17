# Lemma L3: a full constant column x (t=alpha on all R in F_p) leaves at (x',R') (m(x,x')!=0, R'!=0) exactly the
# allowed labels {alpha, alpha-(x+x')(x'-x)x'/R'}; two such columns x1!=+-x2 force alpha.
from qprime import m
def allowed(p, cols, xp, Rp):
    out = []
    for t in range(p):
        ok = True
        for (x, R), tt in cols.items():
            if x == xp or R == Rp or (R * xp - Rp * x) % p == 0: continue
            if ((t - tt) * (Rp - R) + m(x, xp, p)) % p == 0: ok = False; break
        if ok: out.append(t)
    return out
for p in (11, 13, 17):
    a = 3; bad1 = bad2 = 0; n1 = n2 = 0
    for x in range(p):
        col = {(x, R): a for R in range(p)}
        for xp in range(p):
            if xp == x or m(x, xp, p) == 0: continue
            for Rp in range(1, p):
                pred = sorted({a, (a - (x + xp) * (xp - x) * xp * pow(Rp, p - 2, p)) % p})
                n1 += 1; bad1 += (allowed(p, col, xp, Rp) != pred)
    x1, x2 = 1, 2; col2 = {(x, R): a for x in (x1, x2) for R in range(p)}
    for xp in range(p):
        if xp in (x1, x2, p - x1, p - x2): continue
        for Rp in range(p):
            n2 += 1; bad2 += (allowed(p, col2, xp, Rp) != [a])
    print(f"p={p}: one full const column: mismatches {bad1}/{n1}; two columns x=1,2: not forced to alpha {bad2}/{n2}")
