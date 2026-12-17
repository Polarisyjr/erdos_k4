"""For the exact optimal contact arcs, find the max number of points of A ∪ {N} on one conic."""
import itertools,sys,re
sys.path.insert(0,'.')
from gf import GF
def nullspace_mod_p(rows,p):
    # rows: list of lists over F_p (prime only); return basis of nullspace
    m=[r[:] for r in rows]; n=len(m[0]); piv=[]; r=0
    for c in range(n):
        pr=next((i for i in range(r,len(m)) if m[i][c]%p),None)
        if pr is None: continue
        m[r],m[pr]=m[pr],m[r]; iv=pow(m[r][c],p-2,p); m[r]=[x*iv%p for x in m[r]]
        for i in range(len(m)):
            if i!=r and m[i][c]%p:
                f=m[i][c]; m[i]=[(x-f*y)%p for x,y in zip(m[i],m[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]; basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,pc in enumerate(piv): v[pc]=(-m[i][fc])%p
        basis.append(v)
    return basis
def ver(P,p): x,y,z=P; return [x*x%p,y*y%p,z*z%p,x*y%p,x*z%p,y*z%p]
def main(files):
  for f in files:
      txt=open(f).read(); q=int(re.search(r'q (\d+)',txt).group(1))
      if q not in (3,5,7,11,13,17,19,23,29,31,37,41,43,47): continue
      A=[tuple(map(int,t.split(':'))) for t in re.findall(r'\[([\d:]+)\]',txt)]
      pts=A+[(0,0,1)]; best=(0,None)
      for five in itertools.combinations(range(len(pts)),5):
          B=nullspace_mod_p([ver(pts[i],q) for i in five],q)
          if len(B)!=1: continue
          c=B[0]; on=[i for i in range(len(pts)) if sum(a*b for a,b in zip(c,ver(pts[i],q)))%q==0]
          if len(on)>best[0]: best=(len(on),(len(pts)-1) in on)
      print(f"q={q} d={len(A)}  max points of A∪N on a conic: {best[0]} (includes N: {best[1]})")

if __name__=='__main__': main(sys.argv[1:])
