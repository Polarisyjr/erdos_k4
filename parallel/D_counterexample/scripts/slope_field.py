"""Contact-host slope field F_alpha = {(x, a x + b, alpha(a,b,e) x + d, b x + e)}; usage: q alphaname out"""
import sys,itertools; sys.path.insert(0,'.')
from gf import GF
from lines_io import line,write_family
q=int(sys.argv[1]); F=GF(q); name=sys.argv[2]
al={'ab':lambda a,b,e: F.mul[a][b], 'a2b2':lambda a,b,e: F.add[F.mul[a][a]][F.mul[b][b]]}[name]
L=sorted(set(line(F,[0,b,d,e],[1,a,al(a,b,e),b]) for a,b,d,e in itertools.product(range(q),repeat=4)))
write_family(sys.argv[3],F,4,L); print(len(L))
