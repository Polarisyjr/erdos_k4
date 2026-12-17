# 4-cycle defect E4 = e(P1,P1')-e(P2,P1')-e(P1,P2')+e(P2,P2'), e(P,P')=(x'-x)^2/(s'-s).
# (a) symbolic: E4 not identically zero, numerator degree; (b) count zeros over F_p (p=5,7) among admissible tuples.
import itertools, numpy as np
for p in (5,7):
    K=np.arange(p); inv=np.array([0]+[pow(a,p-2,p) for a in range(1,p)])
    # folds (s,x), x != 0
    F=[(s,x) for s in range(p) for x in range(1,p)]
    # e table
    n=len(F); E=np.full((n,n),-1,dtype=np.int64)
    for i,(s,x) in enumerate(F):
        for j,(t,y) in enumerate(F):
            if t!=s: E[i,j]=((y-x)**2*inv[(t-s)%p])%p
    tot=0; zer=0
    for i in range(n):
        for k in range(n):
            # pairs (P1=i,P2=k) with P1' and P2' j,l : need s distinct across bipartite pairs
            a=E[i]; b=E[k]
            ok=(a>=0)&(b>=0)
            d=(a-b)%p  # e(P1,P')-e(P2,P')
            d=np.where(ok,d,-1)
            vals=d[d>=0]
            cnt=np.bincount(vals,minlength=p)
            tot+=int(ok.sum())**2; zer+=int((cnt*cnt).sum())
    print(f'p={p}: admissible 4-cycles {tot}, with E4=0: {zer}, ratio {zer/tot:.4f} (1/p={1/p:.4f})')
