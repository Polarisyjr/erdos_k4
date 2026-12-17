# Round 11a: inspect empty labellings found by CP-SAT (b0 = 0, star at P=(s,u)=(0,1) not flat), q = 7:
# for each clique (u,r) classify the permutation s -> lambda(u,r,s): translation s + t, affine k s + t, other.
# Also: enumerate several solutions (different seeds) and report the classification counts.
# Usage: python round11a_empty_inspect.py q nsol
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ortools.sat.python import cp_model  # noqa: E402
from round11a_empty import model, edges  # noqa: E402

q, nsol = int(sys.argv[1]), int(sys.argv[2])
for seed in range(nsol):
    m = model(q, "E2", (0, 1))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 300
    s.parameters.num_workers = 16
    s.parameters.random_seed = seed
    # read back lambda variables in creation order: model() creates lam first (dict order u, r, s)
    st = s.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        print("  seed", seed, s.StatusName(st))
        continue
    proto_vars = m.Proto().variables
    keys = [(u, r, x) for u in range(1, q) for r in range(1, q) for x in range(q)]
    lam = {k: s.Value(m.GetIntVarFromProtoIndex(i)) for i, k in enumerate(keys)}
    cls = {"translation": 0, "affine(k!=1)": 0, "other": 0}
    for u in range(1, q):
        for r in range(1, q):
            vals = [lam[u, r, x] for x in range(q)]
            k = (vals[1] - vals[0]) % q
            if all((vals[x] - vals[0] - k * x) % q == 0 for x in range(q)):
                cls["translation" if k == 1 else "affine(k!=1)"] += 1
            else:
                cls["other"] += 1
    # verify emptiness directly
    ok = all(len({lam[u, r, x] for x in range(q)}) == q for u in range(1, q) for r in range(1, q))
    for (u, r, u2, r2, d, g) in edges(q):
        for x in range(q):
            if lam[u, r, x] == lam[u2, r2, (x + d) % q]:
                ok = False
    print(f"  q={q} seed={seed}: empty labelling verified={ok}; clique permutations: {cls}", flush=True)
