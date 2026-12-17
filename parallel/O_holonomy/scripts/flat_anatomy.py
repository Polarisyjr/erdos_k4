"""Anatomy of flat 4-cycles a-g-d-g'-a (T_gd T_ag = T_g'd T_ag'): rank of the 4 directions,
rank of the 4 normals, and whether the offset relation holds. Sampled over base a."""
import sys, random, collections
import numpy as np
from hosts import *; from triangle_hol import build_hosts
p=int(sys.argv[1]); rng=random.Random(p)
w=np.array([1,p,p**2,p**3,p**4,p**5],dtype=np.int64)
for H in build_hosts(p, rng):
    if not any(s in H.name for s in ("sympl_Frand_krandom","generic","quadric_split_krandom","Kq_F(random)")): continue
    H.all_T(); T,ok,m=H.Tall,H.ok,H.m
    stat=collections.Counter()
    for a in rng.sample(range(m), min(m,12)):
        vg=np.where(ok[a])[0]
        TT=np.einsum('gdij,gjk->gdik',T[vg],T[a,vg])%p
        key=(TT[:,:,:2,:].reshape(len(vg),m,6)*w).sum(-1)
        for d in range(m):
            if d==a: continue
            sel=np.where(ok[vg,d]&(vg!=d))[0]
            groups=collections.defaultdict(list)
            for i in sel: groups[key[i,d]].append(vg[i])
            for gl in groups.values():
                for i in range(len(gl)):
                    for j in range(i+1,len(gl)):
                        g,g2=gl[i],gl[j]
                        rd=rank_mod(H.D[[a,g,d,g2]],p); rn=rank_mod(H.N[[a,g,d,g2]],p)
                        # homogeneous rank of (N|k) rows
                        rk=rank_mod(np.hstack([H.N[[a,g,d,g2]],H.k[[a,g,d,g2]][:,None]]),p)
                        stat[(rd,rn,rk)]+=1
    print(H.name, "flat cycles by (rank dirs, rank normals, rank [N|k]):", dict(stat), flush=True)
