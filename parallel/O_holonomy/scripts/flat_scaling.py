import sys, random
from hosts import *; from triangle_hol import flat_records
for p in map(int, sys.argv[1:]):
    rng=random.Random(p)
    ar={(a,b):rng.randrange(p) for a in range(p) for b in range(p)}; fr=lambda a,b: ar[(a,b)]
    for H in (quadric_split(p,rng,"random"), sympl(p,fr,rng,"random",name="sympl_Frand"), generic(p,fr,rng,"generic"), Kq_falpha(p,fr,"Kq_F(random)")):
        H.all_T(); tot,hist,paths=flat_records(H)
        print(f"p={p} {H.name} m={H.m} flat={tot} flat/m^4={tot/H.m**4:.3e} flat*q^2/m^4={tot*p*p/H.m**4:.4f}", flush=True)
