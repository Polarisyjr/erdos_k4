"""Numerical check of Lemma G: |U_X| <= q^4/(q-3) + 2 t_X ; also report max and mean of rho_X=|U_X|/q^3."""
import sys, fam
from collections import defaultdict
path = sys.argv[1]
q, L = fam.read_family(path)
inc = defaultdict(list)
for i, l in enumerate(L):
    for P in l: inc[P].append(i)
deg = {P: len(v) for P, v in inc.items()}
Ls = [set(l) for l in L]
worst = -1e9; rhos = []; tot = 0
for X in range(q**4):
    star = inc.get(X, [])
    U = sum(deg[P] - 1 for i in star for P in L[i] if P != X)
    # triangles at X: unordered pairs of star lines + third line meeting both off X
    t = 0
    for a in range(len(star)):
        for b in range(a+1, len(star)):
            la, lb = L[star[a]], Ls[star[b]]
            for P in la:
                if P == X: continue
                for m in inc[P]:
                    if m == star[a]: continue
                    if any((Y in lb) and Y != X for Y in L[m]): t += 1
    bound = q**4/(q-3) + 2*t
    worst = max(worst, U - bound); rhos.append(U / q**3); tot += U
n = len(L)
print(f"{path.split('/')[-1]}: n={n} max(U-bound)={worst:.1f} (<=0 ok) mean rho={sum(rhos)/len(rhos):.3f} max rho={max(rhos):.3f} sumU/(q^7)={tot/q**7:.3f}")
