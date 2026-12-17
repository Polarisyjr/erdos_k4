"""For linear normal maps n_x = beta(x,.) check the derived flatness criterion for a 4-cycle a->c->d->b->a:
 directions rank 3 with relation x a + y c + z d + w b = 0, and
   (C2) x y beta(c,a) = z w beta(d,b),     (C3) x k_a + y k_c + z k_d + w k_b = 0  (offsets obey the same relation)
Compare with actual flatness T_ba T_db T_cd T_ac = I on random samples."""
import sys, random, collections, itertools
import numpy as np
from hosts import *; from triangle_hol import build_hosts
p=int(sys.argv[1]); rng=random.Random(5); SAMP=float(sys.argv[2]) if len(sys.argv)>2 else 0.02
def relation(vs):
    # find (x,y,z,w) with sum coef*v = 0, by brute force over nullspace (rank 3 -> 1-dim)
    M=np.array(vs).T % p  # 4x4 columns
    for c in itertools.product(range(p),repeat=3):
        coef=np.array((1,)+c)
        if not ((M@coef)%p).any(): return coef
    return None
for H in build_hosts(p, rng):
    if not any(s in H.name for s in ("sympl","quadric_split_krandom")): continue
    H.all_T(); T,ok=H.Tall,H.ok
    beta=lambda u,v: int(H.N[u]@H.D[v])%p   # N_u . v = beta(u, v)
    st=collections.Counter()
    # enumerate flat cycles from a few bases + equally many random rank-3 quadruples with (C3)
    for a in rng.sample(range(H.m),6):
        for c,d,b in itertools.permutations([i for i in range(H.m) if i!=a],3):
            if not (ok[a,c] and ok[c,d] and ok[d,b] and ok[b,a]): continue
            if rng.random()>SAMP: continue
            if rank_mod(H.D[[a,c,d,b]],p)!=3: continue
            co=relation([H.D[a],H.D[c],H.D[d],H.D[b]])
            if co is None or (co==0).any(): continue
            x,y,z,w=map(int,co)
            C2=(x*y*beta(c,a)-z*w*beta(d,b))%p==0
            C3=(x*H.k[a]+y*H.k[c]+z*H.k[d]+w*H.k[b])%p==0
            h=(T[b,a]@T[d,b]@T[c,d]@T[a,c])%p
            flat=np.array_equal(h,np.eye(3,dtype=np.int64))
            st[(flat,C2,C3)]+=1
    print(H.name, "(flat, C2, C3) counts:", dict(st), flush=True)
