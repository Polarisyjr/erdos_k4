import sys; sys.path.insert(0,'.')
from gf import GF
q=int(sys.argv[1]); F=GF(q)
print(q)
for r in F.add: print(' '.join(map(str,r)))
for r in F.mul: print(' '.join(map(str,r)))
