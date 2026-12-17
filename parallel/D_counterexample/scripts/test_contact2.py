import random,subprocess,sys,collections
sys.path.insert(0,'.')
from gf import GF
from contact import family,is_contact_arc
from test_contact import run
random.seed(11)
tally=collections.Counter()
for q in [3,5,7]:
    F=GF(q)
    pts=[(1,a,b) for a in range(q) for b in range(q)]+[(0,1,b) for b in range(q)]
    for trial in range(60):
        d=random.choice([2,3,4,5,6])
        A=random.sample(pts,d)
        crit=is_contact_arc(F,A)
        c4,tri,md=run(family(F,A),q**4,q)
        tally[(q,crit,c4==0,tri==0)]+=1
print(sorted(tally.items()))
