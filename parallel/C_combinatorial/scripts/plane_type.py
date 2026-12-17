# "Plane-type" labellings at a single base point O (route C, report section 4):
# at each star point P=(s,u) put all q-1 second lines in ONE 2-plane Pi_{s,u} = span(d_s, (0,1,zeta,-u)) through O.
# With Z(s,mu) := zeta_{s,u} * mu, mu = 1/u, two such planes (s != s') meet only in O  iff
#     Z(s',mu') - Z(s,mu) != beta_{ss'} (mu' - mu),   beta_{ss'} = (b0(s')-b0(s))/(s'-s).
# If every pair of kept (s,mu) satisfies this, the kept star points give an independent set of size (q-1)*#kept.
# Here: maximise #kept (q prime).  Verified afterwards in the label model (local_model.py).
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local, check_independent


def solve(q, b0, tl=120, workers=32, force_all=False):
    from ortools.sat.python import cp_model
    md = cp_model.CpModel()
    Z = {(s, m): md.NewIntVar(0, q - 1, "") for s in range(q) for m in range(1, q)}
    K = {(s, m): md.NewBoolVar("") for s in range(q) for m in range(1, q)}
    inv = [0] + [pow(x, q - 2, q) for x in range(1, q)]
    for s in range(q):
        for s2 in range(s + 1, q):
            beta = (b0[s2] - b0[s]) * inv[(s2 - s) % q] % q
            for m in range(1, q):
                for m2 in range(1, q):
                    c = beta * (m2 - m) % q
                    lits = [K[s, m], K[s2, m2]]
                    md.Add(Z[s2, m2] - Z[s, m] != c).OnlyEnforceIf(lits)
                    md.Add(Z[s2, m2] - Z[s, m] != c - q).OnlyEnforceIf(lits)
    if force_all:
        for k in K.values():
            md.Add(k == 1)
    md.Maximize(sum(K.values()))
    so = cp_model.CpSolver()
    so.parameters.max_time_in_seconds = tl
    so.parameters.num_workers = workers
    st = so.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return so.StatusName(st), None, None, None
    Zs = {k: so.Value(v) for k, v in Z.items()}
    kept = [k for k, v in K.items() if so.Value(v)]
    return so.StatusName(st), int(so.ObjectiveValue()), int(so.BestObjectiveBound()), (Zs, kept)


def to_labels(q, b0, Zs, kept):
    """lambda labels in the 10a model: vertex (u,r,s), m = s - r/u; the line through P=(u,su,b0(s)u,0) with slope m
    in Pi_{s,u} has direction d_s + t(0,1,zeta,-u) with t = m - s, so c = b0(s) + (m-s) zeta, B = c."""
    L = Local(q); F = L.F
    lam = -np.ones(L.nV, dtype=np.int64); chosen = []
    keptset = set(kept)
    for (u, r) in L.cliques:
        mu = int(F.inv[u])
        for s in range(q):
            if (s, mu) not in keptset:
                continue
            zeta = Zs[s, mu] * u % q
            m = (s - r * int(F.inv[u])) % q
            B = (b0[s] + (m - s) * zeta) % q
            v = L.vid(u, r, s)
            lam[v] = (b0[s] - B) * int(F.inv[r]) % q
            chosen.append(v)
    return L, lam, chosen


if __name__ == "__main__":
    qs = [int(x) for x in sys.argv[1].split(",")]; tl = float(sys.argv[2])
    for q in qs:
        for name, b0 in [("s^2", [s * s % q for s in range(q)]), ("s^3", [s ** 3 % q for s in range(q)]),
                         ("random", list(np.random.default_rng(q).integers(0, q, size=q)))]:
            t = time.time()
            st, val, bd, sol = solve(q, b0, tl)
            msg = f"q={q} b0={name}: {st}"
            if sol is not None:
                L, lam, chosen = to_labels(q, b0, *sol)
                ok = check_independent(L, np.array(b0), np.where(lam < 0, 0, lam), chosen)
                msg += f", kept {val}/{q*(q-1)} star points (bound {bd}) -> independent set {len(chosen)} = {len(chosen)/L.nV:.3f}|V|, verified={ok}"
            print(msg + f" ({time.time()-t:.0f}s)", flush=True)
