"""CP-SAT max C4-free subfamily of a pool (all C4s of the pool given). hint: first H lines. Heuristic local search
(the pool is a restriction, so the result is only a LOWER bound for M_4(q))."""
import sys
from ortools.sat.python import cp_model
pool=sys.argv[1]; c4=sys.argv[2]; H=int(sys.argv[3]); T=float(sys.argv[4]); out=sys.argv[5]
rows=open(pool).read().split('\n'); np_,nl,k=map(int,rows[0].split())
m=cp_model.CpModel(); x=[m.NewBoolVar(f"x{i}") for i in range(nl)]
for ln in open(c4):
    a,b,c,d=map(int,ln.split()); m.AddBoolOr([x[a].Not(),x[b].Not(),x[c].Not(),x[d].Not()])
for i in range(nl): m.AddHint(x[i], 1 if i<H else 0)
m.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=T; s.parameters.num_workers=48
r=s.Solve(m); print("status",s.StatusName(r),"obj",s.ObjectiveValue(),"bound(within pool)",s.BestObjectiveBound())
sel=[i for i in range(nl) if s.Value(x[i])]
open(out,'w').write(f"{np_} {len(sel)} {k}\n"+"\n".join(rows[1+i] for i in sel)+"\n")
