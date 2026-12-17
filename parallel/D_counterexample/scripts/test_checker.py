"""Cross-check c4check against a naive O(n^4) enumerator on random small families."""
import random,subprocess,itertools,sys
sys.path.insert(0,'.')
from gf import GF
from lines_io import line,pid
def naive(lines):
    n=len(lines); S=[set(l) for l in lines]
    def meet(a,b):
        I=S[a]&S[b]; return next(iter(I)) if len(I)==1 else None
    c4=0
    for quad in itertools.permutations(range(n),4):
        a,b,c,d=quad
        if a!=min(quad) or b>d: continue
        pts=[meet(a,b),meet(b,c),meet(c,d),meet(d,a)]
        if None in pts or len(set(pts))<4: continue
        c4+=1
    tri=0
    for a,b,c in itertools.combinations(range(n),3):
        pts=[meet(a,b),meet(b,c),meet(c,a)]
        if None in pts or len(set(pts))<3: continue
        tri+=1
    return c4,tri
def run(lines,np_,k):
    s=f"{np_} {len(lines)} {k}\n"+"\n".join(' '.join(map(str,l)) for l in lines)+"\n"
    out=subprocess.run(['./c4check'],input=s,capture_output=True,text=True).stdout.split()
    return int(out[out.index('C4')+1]),int(out[out.index('triangles')+1])
random.seed(1)
for q,dim,n in [(3,2,10),(3,3,14),(2,4,12),(4,2,12),(3,4,16),(5,2,14)]:
    F=GF(q)
    allL=set()
    for P in itertools.product(range(q),repeat=dim):
        for D in itertools.product(range(q),repeat=dim):
            if any(D): allL.add(line(F,list(P),list(D)))
    allL=sorted(allL)
    for trial in range(5):
        fam=random.sample(allL,n)
        a=naive(fam); b=run(fam,q**dim,q)
        assert a==b,(q,dim,a,b)
    print("ok",q,dim,len(allL),a)
