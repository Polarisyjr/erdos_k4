# Start from a random fraction of the Codex example (t=0, Y={0..(p-1)/2}) and re-anneal with free labels.
# Measure: final size, fraction of points with t==0, sum A_x/|W|.
import sys, random
from anneal_general import run, describe
from qprime import conflicts_formula
p = int(sys.argv[1]); keep = float(sys.argv[2]); iters = int(sys.argv[3])
Y = list(range(0, (p + 1) // 2))
codex = {(x, R): 0 for x in Y for R in range(p)}
assert len(conflicts_formula(p, codex)) == 0 if p <= 23 else True
for s in range(2):
    rng = random.Random(100 + s)
    init = {k: v for k, v in codex.items() if rng.random() < keep}
    W = run(p, iters, s, init=init)
    cols, A = describe(p, W)
    z = sum(1 for v in W.values() if v == 0)
    print(f"p={p} keep={keep} seed={s}: start={len(init)} final={len(W)} (codex={len(codex)}) dens={len(W)/p/p:.3f} frac t=0: {z/len(W):.2f} sumA/|W|={sum(A.values())/len(W):.2f}", flush=True)
