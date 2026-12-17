"""Apply projective map u -> (u0+u4, u1..u4) of PG(4,p) to a family of affine lines; keep lines that stay affine
(i.e. not inside the new hyperplane at infinity); write as affine point sets in the new chart."""
import sys, fam
src, p, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
q, R = fam.read_family(src)
def T(u): return [(u[0]+u[4]) % p] + [x % p for x in u[1:]]
res = []
for l in R:
    P = fam.unpid(p, l[0]); Q = fam.unpid(p, l[1])
    D = [(Q[i]-P[i]) % p for i in range(4)]
    a = T([1]+P); b = T([0]+D)
    pts = []
    for (s, t) in [(1, x) for x in range(p)] + [(0, 1)]:
        u = [(s*a[i] + t*b[i]) % p for i in range(5)]
        if u[0] % p:
            inv = pow(u[0], p-2, p); pts.append(fam.pid(p, [(x*inv) % p for x in u[1:]]))
    if len(pts) == p: res.append(tuple(sorted(pts)))
fam.write_family(out, p, res)
print("kept", len(res), "of", len(R))
