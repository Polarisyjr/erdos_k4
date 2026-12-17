# Does the Gaussian phi (|V|~p/sqrt(log p)) admit a dense Y with M(Y)\0 disjoint from -V\0 ?  (J0 condition)
# M(Y) = {(y+y')(y'-y)^2}.  Greedy (random orders) maximal Y; report max |Y|/p and /sqrt(p).
import numpy as np, sys, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from gauss import build, V_from_norms
rng = np.random.default_rng(0)
for p in [int(a) for a in sys.argv[1:]]:
    for shape in ('disk', 'full'):
        A, B, x, y = build(p, shape)
        V = V_from_norms(A, B, p)
        bad = np.zeros(p, bool)
        for v in V: bad[(-v) % p] = True
        best = 0
        for trial in range(30):
            Y = []
            order = rng.permutation(np.arange(1, p))
            for c in order:
                if Y:
                    Ya = np.array(Y)
                    m1 = ((Ya + c) * (c - Ya) ** 2) % p; m2 = ((Ya + c) * (Ya - c) ** 2) % p  # m(y,c) and m(c,y)
                    if bad[m1].any() or bad[(-m1) % p].any() if False else (bad[m1].any() or bad[m2].any()): continue
                if bad[0]: pass
                Y.append(int(c))
            best = max(best, len(Y))
        print(f"p={p} {shape}: |V\\0|={len(V)} greedy max|Y|={best} (/p={best/p:.3f}, /sqrt p={best/math.sqrt(p):.2f})", flush=True)
