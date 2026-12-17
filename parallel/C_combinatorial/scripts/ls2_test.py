# Test of the two-level local statement LS2 at q=5,7 (exact CP-SAT, capped):
# Is there a FULL labelling (alpha(G_O)=|V|) such that the star at O is non-flat (b0 has no 3 collinear
# points) AND every star point P=(s,u) has a non-flat star, i.e. the q points (m, B_P(m)) (with B_P(s)=b0(s))
# have no 3 collinear?   Variant 'Xonly': only the X-star constraint (= Conj 5.3 test);
# variant 'Ponly': b0 = 0 (flat X star), P-stars required to be arcs.
import sys, os, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local


def run(q, b0, require_P_arcs, tl, workers=48):
    from ortools.sat.python import cp_model
    L = Local(q); F = L.F
    md = cp_model.CpModel()
    lam = [md.NewIntVar(0, q - 1, "") for _ in range(L.nV)]
    md.Add(lam[0] == 0)
    for ci in range(len(L.cliques)):
        md.AddAllDifferent([lam[ci * q + s] for s in range(q)])
    for (v, v2, g, s, s2) in L.matching_edges():
        ph = L.phi(b0, g, s, s2)
        md.Add(lam[v] - lam[v2] != ph)
        md.Add(lam[v] - lam[v2] != ph - q)
    if require_P_arcs:
        # B_v = b0(s) - r*lambda_v (mod q); P=(s,u): vertices (u, r=(s-m)u, s), m != s
        for u in range(1, q):
            for s in range(q):
                pts = {}  # slope m -> (coef dict, const) for B as affine expr in lambda vars
                pts[s] = ({}, int(b0[s]))
                for m in range(q):
                    if m == s:
                        continue
                    r = int(F.M[F.A[s, F.neg[m]], u])
                    v = L.vid(u, r, s)
                    pts[m] = ({v: (-r) % q}, int(b0[s]))
                for m1, m2, m3 in itertools.combinations(range(q), 3):
                    # (m2-m1)(B3-B1) - (m3-m1)(B2-B1) != 0 mod q
                    c21, c31 = (m2 - m1) % q, (m3 - m1) % q
                    coef = {}; const = 0
                    for (mm, w) in ((m3, c21), (m1, -c21), (m2, -c31), (m1, c31)):
                        cd, cc = pts[mm]
                        const += w * cc
                        for vv, cv in cd.items():
                            coef[vv] = (coef.get(vv, 0) + w * cv) % q
                    coef = {k: c for k, c in coef.items() if c}
                    const %= q
                    lo = 0; hi = sum(c * (q - 1) for c in coef.values()) + const
                    e = md.NewIntVar(lo, hi, "")
                    md.Add(e == sum(c * lam[k] for k, c in coef.items()) + const)
                    t = md.NewIntVar(0, q - 1, "")
                    md.AddModuloEquality(t, e, q)
                    md.Add(t != 0)
    so = cp_model.CpSolver()
    so.parameters.max_time_in_seconds = tl
    so.parameters.num_workers = workers
    st = so.Solve(md)
    sol = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = np.array([so.Value(x) for x in lam])
    return so.StatusName(st), sol


if __name__ == "__main__":
    q = int(sys.argv[1]); tl = float(sys.argv[2])
    sq = np.array([(s * s) % q for s in range(q)])
    zero = np.zeros(q, dtype=np.int64)
    sel = sys.argv[3].split(",") if len(sys.argv) > 3 else ["0","1","2"]
    cases = [("b0=s^2, X-star only (Conj 5.3)", sq, False),
             ("b0=s^2, X-star arc + all P-stars arcs (LS2 full case)", sq, True),
             ("b0=0 (flat), all P-stars arcs", zero, True)]
    for name, b0, req in [cases[int(i)] for i in sel]:
        t = time.time()
        st, sol = run(q, b0, req, tl)
        print(f"q={q} {name}: {st} ({time.time()-t:.0f}s)", flush=True)
        if sol is not None:
            np.save(os.path.join(os.path.dirname(__file__), '..', 'checks', f'fullsol_q{q}_{"P" if req else "X"}_{"sq" if b0.any() else "zero"}.npy'), sol)
