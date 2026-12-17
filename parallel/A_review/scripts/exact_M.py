"""Referee A: exact / bounded maximum quadrilateral-free subfamily of F_{a^2+e} over F_q
(quadrilateral = 4 distinct lines l1..l4, l_i meets l_{i+1} in a point P_i, P_1..P_4 distinct),
plus exact independence number of the local graph (= CL, the family is homogeneous).
Usage: python exact_M.py q timelimit"""
import sys, itertools, math
from collections import defaultdict
from ortools.sat.python import cp_model
from gf import GF
from local_graph import build

def lines_and_points(K):
    q = K.q; A, M = K.add, K.mul
    lines = []
    for a in range(q):
        for b in range(q):
            for e in range(q):
                al = A[M[a, a], e]
                for d in range(q):
                    pts = tuple((x, A[M[a, x], b], A[M[al, x], d], A[M[b, x], e]) for x in range(q))
                    lines.append(pts)
    through = defaultdict(list)
    for li, pts in enumerate(lines):
        for P in pts: through[P].append(li)
    return lines, through

def quadrilaterals(K):
    lines, through = lines_and_points(K)
    paths = defaultdict(list)  # (X,Z) with X<Z -> list of (Y, l, m)
    for Y, ls in through.items():
        for l, m in itertools.permutations(ls, 2):
            for X in lines[l]:
                if X == Y: continue
                for Z in lines[m]:
                    if Z == Y: continue
                    assert X != Z
                    if X < Z:
                        paths[(X, Z)].append((Y, l, m))
    quads = set()
    for (X, Z), lst in paths.items():
        for (Y, l, m), (Y2, l2, m2) in itertools.combinations(lst, 2):
            if Y == Y2: continue
            if len({l, m, l2, m2}) < 4: continue
            quads.add(frozenset((l, m, l2, m2)))
    return lines, quads

def max_family(q, tl):
    K = GF(q)
    lines, quads = quadrilaterals(K)
    print(f"q={q}: lines={len(lines)} quadrilateral line-sets={len(quads)}", flush=True)
    mdl = cp_model.CpModel()
    xs = [mdl.NewBoolVar(f"x{i}") for i in range(len(lines))]
    for Qd in quads:
        mdl.Add(sum(xs[i] for i in Qd) <= 3)
    mdl.Maximize(sum(xs))
    sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = tl; sol.parameters.num_workers = 16
    st = sol.Solve(mdl)
    chosen = [i for i in range(len(lines)) if sol.Value(xs[i])]
    # independent re-check of the found family
    cs = set(chosen)
    assert not any(Qd <= cs for Qd in quads)
    print(f"  M: status={sol.StatusName(st)} found={len(chosen)} upper_bound={sol.BestObjectiveBound():.0f} "
          f"q^3={q**3} q^4={q**4}", flush=True)
    return len(chosen), sol.BestObjectiveBound()

def local_alpha(q, tl):
    K = GF(q)
    verts, adj = build(K, (0, 0, 0, 0))
    vid = {v: k for k, v in enumerate(verts)}
    mdl = cp_model.CpModel()
    xs = [mdl.NewBoolVar("") for _ in verts]
    for v, nb in adj.items():
        for w in nb:
            if vid[v] < vid[w]: mdl.AddBoolOr([xs[vid[v]].Not(), xs[vid[w]].Not()])
    mdl.Maximize(sum(xs))
    sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = tl; sol.parameters.num_workers = 16
    st = sol.Solve(mdl)
    val = sum(sol.Value(x) for x in xs); ub = sol.BestObjectiveBound()
    bound = q**3 * (1 + math.sqrt(ub / (q - 1)))
    print(f"  local alpha(G_O): status={sol.StatusName(st)} value={val} ub={ub:.0f} |V|={len(verts)} "
          f"ratio={val/len(verts):.3f}; round11a bound q^3(1+sqrt(CL/(q-1)))={bound:.0f}", flush=True)

if __name__ == "__main__":
    q, tl = int(sys.argv[1]), float(sys.argv[2])
    local_alpha(q, tl)
    max_family(q, tl)
