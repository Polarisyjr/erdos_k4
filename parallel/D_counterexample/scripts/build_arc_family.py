import sys; sys.path.insert(0,'.')
from gf import GF
from contact import family,is_contact_arc
from lines_io import write_family
q=int(sys.argv[1]); A=[tuple(map(int,t.split(':'))) for t in sys.argv[2].split(',')]
F=GF(q); assert is_contact_arc(F,A); fam=family(F,A); write_family(sys.argv[3],F,4,fam); print(len(fam))
