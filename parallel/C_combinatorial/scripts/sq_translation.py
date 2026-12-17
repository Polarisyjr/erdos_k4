# b0 = s^2 at a single base point.  Labels lambda(u,r,s) = 2s/u + t_{u,r}.
# Lemma (report section 5): the s-dependence cancels; the labelling is FULL (empty local graph) iff
#     t_{u,r} - t_{u',r'} != delta * (1/u + 1/u')   for every matched clique pair.
# Search t (q prime) by CP-SAT: form 'gen' (t arbitrary) or 'lin' (t = A(u) r + C(u), A(u) != 0).
# Every solution is re-verified in the label model (local_model.retained_edges).
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local


def search(q, form, tl=120, workers=32):
    from ortools.sat.python import cp_model
    L = Local(q); F = L.F
    inv = F.inv
    md = cp_model.CpModel()
    if form == "gen":
        t = {c: md.NewIntVar(0, q - 1, "") for c in L.cliques}
        tx = lambda c: t[c]
    else:
        Au = {u: md.NewIntVar(1, q - 1, "") for u in range(1, q)}
        Cu = {u: md.NewIntVar(0, q - 1, "") for u in range(1, q)}
        t = {}
        for (u, r) in L.cliques:
            v = md.NewIntVar(0, q - 1, "")
            md.AddModuloEquality(v, Au[u] * r + Cu[u], q) if False else None
            e = md.NewIntVar(0, (q - 1) * (q - 1) + q - 1, "")
            md.Add(e == r * Au[u] + Cu[u])
            md.AddModuloEquality(v, e, q)
            t[(u, r)] = v
        tx = lambda c: t[c]
    for (i, j, d, g) in L.match:
        (u, r), (u2, r2) = L.cliques[i], L.cliques[j]
        c = int(F.M[d, F.A[inv[u], inv[u2]]])
        md.Add(tx((u, r)) - tx((u2, r2)) != c)
        md.Add(tx((u, r)) - tx((u2, r2)) != c - q)
    md.Add(tx(L.cliques[0]) == 0)
    so = cp_model.CpSolver()
    so.parameters.max_time_in_seconds = tl
    so.parameters.num_workers = workers
    st = so.Solve(md)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return so.StatusName(st), None, L
    tv = {c: so.Value(v) for c, v in t.items()}
    extra = None
    if form == "lin":
        extra = ({u: so.Value(Au[u]) for u in Au}, {u: so.Value(Cu[u]) for u in Cu})
    return so.StatusName(st), (tv, extra), L


def verify(L, tv):
    q, F = L.q, L.F
    b0 = np.array([s * s % q for s in range(q)])
    lam = np.zeros(L.nV, dtype=np.int64)
    for (u, r) in L.cliques:
        for s in range(q):
            lam[L.vid(u, r, s)] = (2 * s * F.inv[u] + tv[(u, r)]) % q
    return len(L.retained_edges(b0, lam))


if __name__ == "__main__":
    form = sys.argv[1]; qs = [int(x) for x in sys.argv[2].split(",")]; tl = float(sys.argv[3])
    for q in qs:
        t0 = time.time()
        st, sol, L = search(q, form, tl)
        msg = f"q={q} form={form}: {st}"
        if sol is not None:
            msg += f", retained edges after verification = {verify(L, sol[0])}"
            if sol[1] is not None:
                msg += f", A(u)={sol[1][0]}, C(u)={sol[1][1]}"
        print(msg + f" ({time.time()-t0:.0f}s)", flush=True)
