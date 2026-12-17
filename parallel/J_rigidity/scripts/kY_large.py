import sys; sys.path.insert(0, 'scripts')
from kY_search import run
import random, numpy as np
from kY_search import mtab
for p, eta, it in ((307, .25, 8000), (401, .25, 6000), (503, .25, 5000), (401, .125, 8000), (601, .125, 6000), (809, .125, 5000)):
    K, Y = run(p, eta, it, 0)
    m = mtab(p); n = len(Y)
    rng = random.Random(7); Yr = rng.sample(range(1, p), n)
    Mr = {int(m[a, b]) for a in Yr for b in Yr if a != b}
    print(f"p={p} eta={eta} |Y|={n} eta^2 p={eta*eta*p:.1f}: annealed K={K}, random K={p-1-len(Mr-{0})}", flush=True)
