"""Helpers: points of F_q^4 as ints, build an affine line {P + s D} as list of point ids."""
def pid(F,v):
    q=F.q; r=0
    for c in reversed(v): r=r*q+c
    return r
def line(F,P,D):
    pts=[]
    for s in range(F.q):
        pts.append(pid(F,[F.add[P[i]][F.mul[s][D[i]]] for i in range(len(P))]))
    return tuple(sorted(pts))
def write_family(path,F,dim,lines):
    with open(path,'w') as f:
        f.write(f"{F.q**dim} {len(lines)} {F.q}\n")
        for l in lines: f.write(' '.join(map(str,l))+'\n')
