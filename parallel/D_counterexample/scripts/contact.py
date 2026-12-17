"""Contact-arc families L(A) in F_q^4 (q odd) and the projective criterion.
Line L(x0,y0,w0,z0;u) = {(x0+s u1, y0+s u2, w0 + s(x0 u2 - y0 u1)/2, z0 + s u4)}.
Criterion (to be cross-checked against exact C4 enumeration):
  (i) A ∪ {N}, N=[0:0:1], is an arc in PG(2,q);
  (ii) for every 4 points of A, no two of the three diagonal points are collinear with N."""
import itertools,sys
sys.path.insert(0,'.')
from gf import GF
from lines_io import line
def family(F,A):
    q=F.q; h=F.inv[2]; out=set()
    for (u1,u2,u4) in A:
        for x0,y0,w0,z0 in itertools.product(range(q),repeat=4):
            c=F.mul[h][F.sub(F.mul[x0][u2],F.mul[y0][u1])]
            out.add(line(F,[x0,y0,w0,z0],[u1,u2,c,u4]))
    return sorted(out)
def det3(F,a,b,c):
    m=F.mul; ad=F.add; sb=F.sub
    t1=m[a[0]][sb(m[b[1]][c[2]],m[b[2]][c[1]])]
    t2=m[a[1]][sb(m[b[0]][c[2]],m[b[2]][c[0]])]
    t3=m[a[2]][sb(m[b[0]][c[1]],m[b[1]][c[0]])]
    return ad[sb(t1,t2)][t3]
def cross(F,a,b):
    m=F.mul; sb=F.sub
    return (sb(m[a[1]][b[2]],m[a[2]][b[1]]), sb(m[a[2]][b[0]],m[a[0]][b[2]]), sb(m[a[0]][b[1]],m[a[1]][b[0]]))
N=(0,0,1)
def is_contact_arc(F,A,verbose=False):
    pts=list(A)+[N]
    for a,b,c in itertools.combinations(pts,3):
        if det3(F,a,b,c)==0: return False
    for P in itertools.combinations(A,4):
        i,j,k,l=P
        D=[cross(F,cross(F,i,j),cross(F,k,l)), cross(F,cross(F,i,k),cross(F,j,l)), cross(F,cross(F,i,l),cross(F,j,k))]
        for a,b in itertools.combinations(D,2):
            if det3(F,N,a,b)==0:
                if verbose: print("bad",P)
                return False
    return True
