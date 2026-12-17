"""All lines of AG(n,q) as point-id tuples; writes c4check input. usage: all_lines.py q n out"""
import sys,itertools; sys.path.insert(0,'.')
from gf import GF
from lines_io import line,write_family
q=int(sys.argv[1]); n=int(sys.argv[2]); F=GF(q)
dirs=[]
for D in itertools.product(range(q),repeat=n):
    if any(D):
        first=next(c for c in D if c)
        if first==1: dirs.append(list(D))
L=set()
for D in dirs:
    for P in itertools.product(range(q),repeat=n): L.add(line(F,list(P),D))
L=sorted(L); write_family(sys.argv[3],F,n,L); print(len(L))
