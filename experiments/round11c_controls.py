"""round11c: negative controls / cross-validation for the checkers.
1. three independent quadrilateral detectors agree (full pair search, full cyclic count, incremental);
2. reduce_and_check raises on families that are NOT quadrilateral-free (the checks have teeth);
3. Lemma 1.1 is specific to K_q: among ALL lines of K^4 (q=3) triangles not lying in a Pi_{a,b,e} exist.
"""
import random, itertools, sys
from round11c_common import Contact, IncFamily, find_c4_full, count_c4_full, GF
from round11c_global import reduce_and_check

rnd = random.Random(7)
ok = True
for q in (3, 4):
    C = Contact(q)
    agree = tot = withc4 = 0
    for trial in range(400):
        N = rnd.randint(6, 60 if q == 3 else 90)
        fam = rnd.sample(range(len(C.params)), N)
        sets = [C.ptset[li] for li in fam]
        a = find_c4_full(sets) is not None
        b = count_c4_full(sets) > 0
        inc = IncFamily()
        c = False
        for S in sets:
            if inc.creates_c4(S):
                c = True
                break
            inc.add(S)
        tot += 1
        withc4 += a
        agree += (a == b == c)
    print(f"[ctrl] q={q}: detectors agree on {agree}/{tot} random families ({withc4} contain a quadrilateral)")
    ok &= agree == tot
    # teeth: non-C4-free families make the reduction checks fail
    fails = 0
    for trial in range(200):
        N = rnd.randint(q ** 3, 3 * q ** 3)
        L = set(rnd.sample(range(len(C.params)), N))
        try:
            reduce_and_check(C, L, 'min', rnd)
        except AssertionError:
            fails += 1
    print(f"[ctrl] q={q}: reduction checks raise on {fails}/200 random NON-quadrilateral-free families")
    ok &= fails > 0

# 3. all lines of K^3 / K^4 contain triangles outside any Pi: trivial control that Lemma 1.1 uses isotropy.
q = 3
F = GF(q)
C = Contact(q)
# a triangle in a non-isotropic plane: lines y=0,z=0 in the (x,w)-plane... use the plane y=z=0, lines w = m x + n
# those lines are K_q lines only if b = 0 (y = 0 => a=b=0) and w-slope b = 0, so slopes m != 0 are NOT in K_q.
print("[ctrl] (x,w)-plane lines w = m x + n with m != 0 are not in K_q (w-slope must equal y-intercept b=0): "
      f"{all(C.line_through(C.enc(0,0,0,n), C.enc(1,0,0,F.add[m][n])) is None for m in range(1,q) for n in range(q))}")
print("[ctrl] ALL OK" if ok else "[ctrl] FAILURE")
sys.exit(0 if ok else 1)
