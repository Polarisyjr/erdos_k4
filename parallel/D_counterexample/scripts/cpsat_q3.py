"""CP-SAT for M_4(3): max number of lines of AG(4,3) with no C4 (all 4.7M C4s as clauses).
Symmetry: AGL(4,3) is transitive on lines, so WLOG line 0 is chosen. 5-minute cap."""
import sys
from ortools.sat.python import cp_model
nl=1080
m=cp_model.CpModel(); x=[m.NewBoolVar(f"x{i}") for i in range(nl)]
with open(sys.argv[1]) as f:
    for ln in f:
        a,b,c,d=map(int,ln.split()); m.AddBoolOr([x[a].Not(),x[b].Not(),x[c].Not(),x[d].Not()])
m.Add(x[0]==1)
m.Maximize(sum(x))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=float(sys.argv[2]) if len(sys.argv)>2 else 300; s.parameters.num_workers=48
r=s.Solve(m)
print("status",s.StatusName(r),"obj",s.ObjectiveValue(),"bound",s.BestObjectiveBound())
sel=[i for i in range(nl) if s.Value(x[i])]
open(sys.argv[3] if len(sys.argv)>3 else '/tmp/q3sel.txt','w').write(' '.join(map(str,sel)))
