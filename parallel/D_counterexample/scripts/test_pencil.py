"""Check: pairing {ab|cd} bad (diagonal criterion: N collinear with the two diagonal points other than ab∩cd)
<=> lambda_ab(c) == lambda_ab(d), where lambda_ab(p)=x*y/z^2 in coordinates with a=[1:0:0], b=[0:1:0], N=[0:0:1]
(i.e. c,d lie on one conic having N as pole of chord ab).  Prime q, random samples."""
import random,itertools
def det(a,b,c,p): return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))%p
def cr(a,b,p): return ((a[1]*b[2]-a[2]*b[1])%p,(a[2]*b[0]-a[0]*b[2])%p,(a[0]*b[1]-a[1]*b[0])%p)
def solve3(M,v,p):  # solve M x = v (M columns given as list of column vectors)
    # Cramer
    D=det(M[0],M[1],M[2],p); iD=pow(D,p-2,p)
    return [det(*(M[:i]+[v]+M[i+1:]),p)*iD%p for i in range(3)]
N=(0,0,1); random.seed(2); agree=tot=bad=0
for p in [7,11,13,17,19,23,29,31]:
    for _ in range(3000):
        A=[(random.randrange(p),random.randrange(p),random.randrange(p)) for _ in range(4)]
        if any(v==(0,0,0) for v in A) or any(det(x,y,z,p)==0 for x,y,z in itertools.combinations(A+[N],3)): continue
        a,b,c,d=A
        D1=cr(cr(a,b,p),cr(c,d,p),p); D2=cr(cr(a,c,p),cr(b,d,p),p); D3=cr(cr(a,d,p),cr(b,c,p),p)
        diag_bad = det(N,D2,D3,p)==0
        def lam(P):
            x,y,z=solve3([list(a),list(b),list(N)],list(P),p)  # P = x a + y b + z N
            return x*y*pow(z*z%p,p-2,p)%p
        pen_bad = lam(c)==lam(d)
        tot+=1; agree+=(diag_bad==pen_bad); bad+=diag_bad
print("samples",tot,"agree",agree,"bad",bad)
