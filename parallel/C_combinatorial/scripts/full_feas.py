# Conjecture 5.3 (round 11a), first sentence, at a single base point:
# does a non-affine star label b0 admit labels lambda with NO retained edge (alpha(G)=|V|)?
# CP-SAT feasibility with integer lambda (q prime): AllDifferent on cliques, lambda_v - lambda_v' != phi_e (mod q).
import sys, os, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local


def feasible_full(L, b0, time_limit=600, workers=32, S=None):
    from ortools.sat.python import cp_model
    q = L.q
    S = set(range(q)) if S is None else set(S)
    md = cp_model.CpModel()
    lam = {}
    for v in range(L.nV):
        if v % q in S:
            lam[v] = md.NewIntVar(0, q - 1, "")
    first = min(lam)
    md.Add(lam[first] == 0)                        # global shift symmetry
    for ci in range(len(L.cliques)):
        md.AddAllDifferent([lam[ci * q + s] for s in range(q) if s in S])
    for (v, v2, g, s, s2) in L.matching_edges():
        if s not in S or s2 not in S:
            continue
        ph = L.phi(b0, g, s, s2)
        md.Add(lam[v] - lam[v2] != ph)
        md.Add(lam[v] - lam[v2] != ph - q)
    so = cp_model.CpSolver()
    so.parameters.max_time_in_seconds = time_limit
    so.parameters.num_workers = workers
    st = so.Solve(md)
    sol = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = np.array([so.Value(lam[v]) if v in lam else -1 for v in range(L.nV)])
    return so.StatusName(st), sol


def canon_classes(q):
    """b0 : F_q -> F_q (q prime) modulo affine functions, modulo s -> rho s + t and b0 -> c b0.
    Returns list of (representative, orbit size) for non-affine classes."""
    def normalize(b):  # subtract affine interpolant through s=0,1
        b = np.array(b) % q
        a0 = b[0]; a1 = (b[1] - b[0]) % q
        return tuple(((b - a0 - a1 * np.arange(q)) % q)[2:])
    seen = {}
    reps = []
    for tail in itertools.product(range(q), repeat=q - 2):
        if all(t == 0 for t in tail):
            continue
        key = tail
        if key in seen:
            continue
        b = np.array((0, 0) + tail)
        orbit = set()
        for rho in range(1, q):
            for t in range(q):
                idx = (rho * np.arange(q) + t) % q
                bb = b[idx]
                for c in range(1, q):
                    orbit.add(normalize(c * bb))
        for o in orbit:
            seen[o] = True
        reps.append((b, len(orbit)))
    return reps


if __name__ == "__main__":
    q = int(sys.argv[1]); mode = sys.argv[2]; tl = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    L = Local(q)
    if mode == "sq":
        b0 = np.array([(s * s) % q for s in range(q)])
        t = time.time(); st, sol = feasible_full(L, b0, tl, 64)
        print(f"q={q} b0=s^2 full labelling: {st} ({time.time()-t:.0f}s)", flush=True)
    elif mode == "affine":
        b0 = np.array([(3 * s + 1) % q for s in range(q)])
        t = time.time(); st, sol = feasible_full(L, b0, tl, 64)
        print(f"q={q} b0=3s+1 full labelling: {st} ({time.time()-t:.0f}s)", flush=True)
    elif mode == "all":
        reps = canon_classes(q)
        print(f"q={q}: {len(reps)} non-affine classes, total size {sum(n for _, n in reps)} (= q^{q-2}-1 = {q**(q-2)-1})", flush=True)
        stats = {}
        for i, (b0, n) in enumerate(reps):
            t = time.time(); st, sol = feasible_full(L, b0, tl, 64)
            stats[st] = stats.get(st, 0) + 1
            print(f"class {i}: b0={list(int(x) for x in b0)} orbit {n}: {st} ({time.time()-t:.1f}s)", flush=True)
        print("summary", stats, flush=True)
