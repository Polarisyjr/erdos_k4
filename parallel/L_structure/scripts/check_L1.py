# Check the counting core of Theorem L1 on independent configurations found by annealing:
# every quadruple (x,x',R,R') with V_phi(R,R')=-m(x,x')!=0 has one of (x,R),(x',R'),(x,R'),(x',R) in E=(YxD)\G.
import sys, random
from anneal_general import run
from qprime import m, conflicts_formula
p = int(sys.argv[1])
for s in range(3):
    W = run(p, 60000, 10 + s) if s < 2 else {(x, R): 0 for x in range((p + 1) // 2) for R in range(p) if random.Random(5).random() < 2}
    assert not conflicts_formula(p, W)
    Y = sorted({x for x, _ in W}); D = list(range(p))
    for mode in ("majority", "random"):
        rng = random.Random(s)
        phi = {}
        for R in D:
            vals = [t for (x, RR), t in W.items() if RR == R]
            phi[R] = max(set(vals), key=vals.count) if (vals and mode == "majority") else rng.randrange(p)
        E = {(x, R) for x in Y for R in D if W.get((x, R)) != phi[R]}
        Q = viol = 0
        for x in Y:
            for x2 in Y:
                if x == x2 or m(x, x2, p) == 0: continue
                for R in D:
                    for R2 in D:
                        if R == R2 or ((phi[R2] - phi[R]) * (R2 - R) + m(x, x2, p)) % p: continue
                        Q += 1
                        if not ({(x, R), (x2, R2), (x, R2), (x2, R)} & E): viol += 1
        print(f"p={p} config{s} phi={mode}: |Y|={len(Y)} |E|={len(E)} |Q|={Q} bound 12|D||E|={12*p*len(E)} quadruples missing E: {viol}")
