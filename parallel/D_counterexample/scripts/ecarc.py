"""Test cubic-curve arcs: A = coset H+t of an index-3 subgroup of E(F_p) (an arc, size ~p/3).
For every candidate N not on any secant of A... we compute #bad pairings using the bitangent-pencil
criterion is NOT used here; we use the diagonal-point criterion with general N (independent of the frame)."""
import sys,itertools,random
p=int(sys.argv[1]); seed=int(sys.argv[2]); random.seed(seed)
inv=lambda a: pow(a,p-2,p)
def det(a,b,c): return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))%p
def cross(a,b): return ((a[1]*b[2]-a[2]*b[1])%p,(a[2]*b[0]-a[0]*b[2])%p,(a[0]*b[1]-a[1]*b[0])%p)
A_=B_=0
def add(P,Q):
    if P is None: return Q
    if Q is None: return P
    if P[0]==Q[0] and (P[1]+Q[1])%p==0: return None
    if P==Q: l=(3*P[0]*P[0]+A_)*inv(2*P[1])%p
    else: l=(Q[1]-P[1])*inv(Q[0]-P[0])%p
    x=(l*l-P[0]-Q[0])%p; return (x,(l*(P[0]-x)-P[1])%p)
while True:
    A_,B_=random.randrange(p),random.randrange(p)
    if (4*A_**3+27*B_**2)%p==0: continue
    pts=[None]+[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-A_*x-B_)%p==0]
    if len(pts)%2==0 and len(set(add(P,P) for P in pts))*2==len(pts): break
n=len(pts)
def mul(k,P):
    R=None
    for _ in range(k): R=add(R,P)
    return R
H=[P for P in pts if mul(3,P) is not None or P is None]  # placeholder
H=sorted(set(add(P,P) for P in pts),key=str)  # 2E, index 2
t=next(P for P in pts if P not in H)
A=[add(h,t) for h in H]
proj=lambda P: (0,1,0) if P is None else (P[0],P[1],1)
A=[proj(P) for P in A]
# arc check
assert all(det(a,b,c) for a,b,c in itertools.combinations(A,3)), "not an arc"
quads=list(itertools.combinations(A,4))
diag=[]
for (i,j,k,l) in quads:
    diag.append([cross(cross(i,j),cross(k,l)),cross(cross(i,k),cross(j,l)),cross(cross(i,l),cross(j,k))])
# for each N in PG(2) not making A∪N non-arc: count bad quadruples (two diagonal pts collinear with N)
allN=[(1,a,b) for a in range(p) for b in range(p)]+[(0,1,b) for b in range(p)]+[(0,0,1)]
best=None
secant_pts=set()
for a,b in itertools.combinations(A,2):
    L=cross(a,b)
    for N in allN:
        if (L[0]*N[0]+L[1]*N[1]+L[2]*N[2])%p==0: secant_pts.add(N)
cands=[N for N in allN if N not in secant_pts]
import numpy as np
if not cands: print(f"p={p} #E={n} |A|={len(A)}: no N with A∪{{N}} an arc"); sys.exit()
Nn=np.array(cands,dtype=np.int64)
res=np.zeros(len(cands),dtype=np.int64)
for D in diag:
    hit=np.zeros(len(cands),dtype=bool)
    for a,b in ((0,1),(0,2),(1,2)):
        L=np.array(cross(D[a],D[b]),dtype=np.int64)
        hit|=((Nn@L)%p==0)
    res+=hit
res=list(res)
print(f"p={p} #E={n} |A|={len(A)} quads={len(quads)} N-candidates(off all secants)={len(cands)} min bad={min(res)} (fraction {min(res)/len(quads):.4f}, 3/p={3/p:.4f}) median={sorted(res)[len(res)//2] if res else None}")
