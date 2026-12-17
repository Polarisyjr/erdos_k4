"""Write candidate sets for structured families. Usage: cands.py q family [param] > file"""
import sys; sys.path.insert(0,'.')
from gf import GF
q=int(sys.argv[1]); fam=sys.argv[2]; F=GF(q); P=[]
def pw(a,k):
    r=1
    for _ in range(k): r=F.mul[r][a]
    return r
if fam=='mono':   # graph of m -> m^k
    k=int(sys.argv[3]); P=[(1,m,pw(m,k)) for m in range(q)]
elif fam=='mono_inf':  # graph plus point at m=inf
    k=int(sys.argv[3]); P=[(1,m,pw(m,k)) for m in range(q)]+[(0,1,0)]
elif fam=='inv':  # alpha = 1/m  plus alpha=c m
    P=[(1,m,F.inv[m]) for m in range(1,q)]
elif fam=='all':
    P=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,b) for b in range(q)]
print(len(P))
for p in P: print(*p)
