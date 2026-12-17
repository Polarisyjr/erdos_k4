import random,subprocess,sys
sys.path.insert(0,'.')
from gf import GF
from contact import family,is_contact_arc,det3,N
def run(lines,np_,k):
    s=f"{np_} {len(lines)} {k}\n"+"\n".join(' '.join(map(str,l)) for l in lines)+"\n"
    out=subprocess.run(['./c4check'],input=s,capture_output=True,text=True).stdout.split()
    return int(out[out.index('C4')+1]),int(out[out.index('triangles')+1]),int(out[out.index('maxdeg')+1])
random.seed(7)
res={'agree':0,'n':0}
for q in [3,5,7,9]:
    F=GF(q)
    pts=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,b) for b in range(q)]
    for trial in range(40 if q<9 else 12):
        d=random.choice([2,3,4,5])
        # random arc with N (rejection)
        A=[]
        for _ in range(200):
            if len(A)==d: break
            P=random.choice(pts)
            if P in A: continue
            if all(det3(F,a,b,P)!=0 for a in A+[N] for b in A+[N] if a<b or (a==N)!= (b==N)) and all(det3(F,a,b,P) for i,a in enumerate(A+[N]) for b in (A+[N])[i+1:]):
                A.append(P)
        crit=is_contact_arc(F,A)
        fam=family(F,A)
        c4,tri,md=run(fam,q**4,q)
        assert len(fam)==len(A)*q**3
        res['n']+=1; res['agree']+= (crit==(c4==0))
        if crit!=(c4==0): print("MISMATCH",q,A,crit,c4)
    print(q,res)
