"""CP-SAT: max C4-free AND triangle-free family in AG(4,3) (5-minute cap); WLOG line 0 chosen."""
import sys,itertools
from ortools.sat.python import cp_model
rows=open('../checks/AG43_all.txt').read().split('\n')[1:1081]
L=[tuple(map(int,r.split())) for r in rows]; S=[set(l) for l in L]
by_pair={}
for i,l in enumerate(L):
    for a,b in itertools.combinations(l,2): by_pair[(a,b)]=i
inc={}
for i,l in enumerate(L):
    for p in l: inc.setdefault(p,[]).append(i)
tris=set()
for z,ls in inc.items():
    for a,b in itertools.combinations(ls,2):
        for x in L[a]:
            if x==z: continue
            for y in L[b]:
                if y==z: continue
                c=by_pair[(min(x,y),max(x,y))]
                tris.add(tuple(sorted((a,b,c))))
print("triangles",len(tris))
m=cp_model.CpModel(); x=[m.NewBoolVar(f"x{i}") for i in range(1080)]
for ln in open('/tmp/AG43_c4.txt'):
    a,b,c,d=map(int,ln.split()); m.AddBoolOr([x[a].Not(),x[b].Not(),x[c].Not(),x[d].Not()])
for a,b,c in tris: m.AddBoolOr([x[a].Not(),x[b].Not(),x[c].Not()])
m.Add(x[0]==1); m.Maximize(sum(x))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=280; s.parameters.num_workers=48
r=s.Solve(m); print("status",s.StatusName(r),"obj",s.ObjectiveValue(),"bound",s.BestObjectiveBound())
sel=[i for i in range(1080) if s.Value(x[i])]
open('../checks/q3_trifree_family.txt','w').write(f"81 {len(sel)} 3\n"+"\n".join(rows[i] for i in sel)+"\n")
