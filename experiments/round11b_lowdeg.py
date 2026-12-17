# Round 11b: alpha(G_O) for low-degree normal forms (III: a^2, a^3; II: e, e+a^2, e+a^3; I: Q, Q+a^2, Q+n a^2, Q+a^3), q=5..13, MILP time limit 400 s per component; run from experiments/.
import sys, time
sys.path.insert(0,'.')
from round11b_common import *
import networkx as nx
from multiprocessing import Pool
def job(args):
    q,name,kQ,mu,fk,c=args
    F=GF(q)
    f=np.array([F.M[c,F.pw(a,fk)] if fk>0 else 0 for a in range(q)])
    T=alpha_table(F,f=f,kQ=kQ,mu=mu)
    k,E=local_graph_fast(F,T)
    G=nx.Graph(); G.add_nodes_from(range(len(k))); G.add_edges_from(map(tuple,E.tolist()))
    cs=sorted(len(C) for C in nx.connected_components(G))
    degs=np.bincount([d for _,d in G.degree()])
    t=time.time(); v=mis(len(k),E,tl=400)
    return f"q={q} {name}: |V|={len(k)} e={len(E)} e/|V|={len(E)/len(k):.3f} comps={len(cs)} sizes={sorted(set(cs))[:6]} degs={dict((i,int(x)) for i,x in enumerate(degs) if x)} alpha={v} ={v[0]/(q-1)**2:.3f}(q-1)^2 [{time.time()-t:.0f}s]"
jobs=[]
for q in [5,7,9,11,13]:
    nsq=[a for a in range(2,q) if all(GF(q).M[x,x]!=a for x in range(q))][0]
    for name,kQ,mu,fk,c in [('III a^2',0,0,2,1),('II e',0,1,0,0),('II e+a^2',0,1,2,1),('I Q',1,0,0,0),('I Q+a^2',1,0,2,1),('I Q+n a^2',1,0,2,nsq),('III a^3',0,0,3,1),('II e+a^3',0,1,3,1),('I Q+a^3',1,0,3,1)]:
        jobs.append((q,name,kQ,mu,fk,c))
with Pool(48) as P:
    for r in P.imap(job,jobs): print(r,flush=True)
