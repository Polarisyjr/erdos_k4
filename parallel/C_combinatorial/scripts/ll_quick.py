import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local, solve_LL, check_independent
q = int(sys.argv[1]); tl = float(sys.argv[2]); kinds = sys.argv[3].split(",")
L = Local(q); F = L.F
rng = np.random.default_rng(q)
for kind in kinds:
    if kind == "zero": b0 = np.zeros(q, dtype=np.int64)
    elif kind == "sq": b0 = np.array([F.M[s, s] for s in range(q)])
    elif kind == "cube": b0 = np.array([F.M[F.M[s, s], s] for s in range(q)])
    elif kind == "two":  # 0 on first half, s on second half
        h = (q + 1) // 2; b0 = np.array([0 if s < h else s for s in range(q)])
    elif kind == "rand": b0 = rng.integers(0, q, size=q)
    t = time.time()
    best, bd, lam, ch, st = solve_LL(L, b0, time_limit=tl, workers=int(os.environ.get("W","48")))
    ok = check_independent(L, b0, lam, ch)
    print(f"q={q} b0={kind} {list(b0)}: best {best} = {best/(q-1)**2:.3f}(q-1)^2 = {best/L.nV:.3f}|V|, bound {bd}, {st}, indep_ok={ok}, {time.time()-t:.0f}s", flush=True)
