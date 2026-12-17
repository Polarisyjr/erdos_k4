"""First-moment (random-set) model for the max contact arc size vs exact values (prime q).
E(d)=C(n,d) P2^C(d,2) P3^C(d,3) P4^C(d,4); P4 measured by sampling (integer arithmetic mod p)."""
import random,math,itertools
exact={7:4,11:6,13:6,17:7,19:7,23:8,29:9,31:10}
def det(a,b,c,p): return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]))%p
def cr(a,b,p): return ((a[1]*b[2]-a[2]*b[1])%p,(a[2]*b[0]-a[0]*b[2])%p,(a[0]*b[1]-a[1]*b[0])%p)
N=(0,0,1)
def P4(p,S=20000):
    good=tot=0
    while tot<S:
        A=[(1,random.randrange(p),random.randrange(p)) for _ in range(4)]
        if any(det(a,b,c,p)==0 for a,b,c in itertools.combinations(A+[N],3)): continue
        tot+=1; i,j,k,l=A
        D=[cr(cr(i,j,p),cr(k,l,p),p),cr(cr(i,k,p),cr(j,l,p),p),cr(cr(i,l,p),cr(j,k,p),p)]
        good+=all(det(N,a,b,p) for a,b in itertools.combinations(D,2))
    return good/tot
def dstar(q,p4):
    n=q*q+q; P2=1-(q-1)/(n-1); P3=1-1/q
    f=lambda d: math.lgamma(n+1)-math.lgamma(d+1)-math.lgamma(n-d+1)+math.comb(d,2)*math.log(P2)+math.comb(d,3)*math.log(P3)+math.comb(d,4)*math.log(p4)
    return max(d for d in range(1,min(n,2000)) if f(d)>=0)
random.seed(5)
print("q exact d*_firstmoment q(1-P4) exact/sqrt(q)")
for q,e in exact.items():
    p4=P4(q); print(q,e,dstar(q,p4),round(q*(1-p4),2),round(e/q**.5,2))
print("extrapolation with P4=1-3/q:")
for q in [101,1009,10007,100003,10**6+3]:
    print(q,dstar(q,1-3/q),"vs conic sqrt(2q)=",round((2*q)**.5))
