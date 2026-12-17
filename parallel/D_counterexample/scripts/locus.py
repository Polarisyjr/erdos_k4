"""For fixed p1,p2,p3 (with N an arc), compute the locus of p4 making {p1..p4} bad, split by which
pair of diagonal points is collinear with N, and test whether each locus lies on a conic (and through which base points)."""
import sys,itertools,random; sys.path.insert(0,'.')
from gf import GF
from contact import det3,cross,N
from conic_analysis import nullspace_mod_p,ver
q=int(sys.argv[1]); F=GF(q); random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
pts=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,b) for b in range(q)]
def norm(v):
    i=next(k for k in range(3) if v[k]); iv=F.inv[v[i]]; return tuple(F.mul[c][iv] for c in v)
while True:
    p1,p2,p3=random.sample(pts,3)
    if all(det3(F,a,b,c) for a,b,c in itertools.combinations([p1,p2,p3,N],3)): break
loci={0:[],1:[],2:[]}
for p4 in pts:
    if any(det3(F,a,b,p4)==0 for a,b in itertools.combinations([p1,p2,p3,N],2)): continue
    i,j,k,l=p1,p2,p3,p4
    D=[cross(F,cross(F,i,j),cross(F,k,l)),cross(F,cross(F,i,k),cross(F,j,l)),cross(F,cross(F,i,l),cross(F,j,k))]
    for t,(a,b) in enumerate([(0,1),(0,2),(1,2)]):
        if det3(F,N,D[a],D[b])==0: loci[t].append(p4)
base={'p1':p1,'p2':p2,'p3':p3,'N':N}
for t,L in loci.items():
    if len(L)<5: print(t,len(L)); continue
    B=nullspace_mod_p([ver(P,q) for P in L],q)
    msg=f"locus{t}: {len(L)} pts; conics through all: {len(B)}"
    if len(B)==1:
        c=B[0]; on=[n for n,P in base.items() if sum(x*y for x,y in zip(c,ver(P,q)))%q==0]
        msg+=f"; conic passes through {on}"
    print(msg)
# --- identify the conics: polar of N, tangency tests
def conic_matrix(c):  # c = coeffs of x^2,y^2,z^2,xy,xz,yz
    h=F.inv[2]; a,b,cc,d,e,f=c
    return [[a,F.mul[d][h],F.mul[e][h]],[F.mul[d][h],b,F.mul[f][h]],[F.mul[e][h],F.mul[f][h],cc]]
def apply(M,v): return tuple(F.add[F.add[F.mul[M[i][0]][v[0]]][F.mul[M[i][1]][v[1]]]][F.mul[M[i][2]][v[2]]] for i in range(3))
def dot(a,b): return F.add[F.add[F.mul[a[0]][b[0]]][F.mul[a[1]][b[1]]]][F.mul[a[2]][b[2]]]
for t,L in loci.items():
    c=nullspace_mod_p([ver(P,q) for P in L],q)[0]; M=conic_matrix(c)
    polN=apply(M,N)
    tests={f"N on tangent at {n}":dot(apply(M,P),N)==0 for n,P in base.items() if n!='N'}
    tests.update({f"polar(N) through {n}":dot(polN,P)==0 for n,P in base.items() if n!='N'})
    # tangent at p_i passes through intersection of opposite chord with something?
    print(t,[k for k,v in tests.items() if v])
