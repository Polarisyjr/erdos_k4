import random, sys; from qprime import *
random.seed(0)
for p in (7, 11, 13):
    ok = 0; N = 200
    for tr in range(N):
        pts = random.sample([(x, R) for x in range(p) for R in range(p)], random.randint(5, 3 * p))
        tab = {pt: random.randrange(p) for pt in pts}
        A = {frozenset(e) for e in conflicts_formula(p, tab)}; B = conflicts_lines(p, tab)
        ok += (A == B)
    print(f"p={p}: formula==line-definition in {ok}/{N} random instances")
