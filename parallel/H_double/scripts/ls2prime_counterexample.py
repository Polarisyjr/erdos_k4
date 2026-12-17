"""Check the explicit single-base-point configuration in a double slope field (all q, here p prime):
X = 0, star directions (1, a, 0, a^2)  (alpha_X = 0, phi_X = a^2: an arc, no 3 star lines coplanar),
Sigma = {x=0, z=y} (2-plane in slice 0 through X), T_a = {(0,t,t,a+t^2): t != 0},
designed second lines: join Y in T_a to every P_{a,u} = u(1,a,0,a^2).
All other host parameters get random (c,f) re-drawn until they avoid every star point.
Claims checked: |V_X| = p(p-1)^2, zero edges in G_X (no quadrilateral of the host through X),
max coplanar star lines at X, max coplanar lines in each P-star (star line + second lines).
"""
import sys, random, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from hostlib import local_graph, lines_through_index, max_collinear

def build(p, seed=1):
    rng = random.Random(seed)
    inv = lambda x: pow(x % p, p - 2, p)
    AL = -np.ones((p,) * 4, dtype=np.int64); PH = -np.ones((p,) * 4, dtype=np.int64)
    for a in range(p):                       # star at X = 0
        AL[a, 0, 0, 0] = 0; PH[a, 0, 0, 0] = a * a % p
    designed = 0
    for a in range(p):
        for t in range(1, p):
            Y = (t, t, (a + t * t) % p)      # (b,d,e) = (y,z,w) of Y
            for u in range(1, p):
                P = (u, u * a % p, 0, u * a * a % p)
                iu = inv(u)
                a2 = (P[1] - Y[0]) * iu % p
                c = (P[2] - Y[1]) * iu % p
                f = (P[3] - Y[2]) * iu % p
                assert AL[a2, Y[0], Y[1], Y[2]] == -1, "slot collision"
                AL[a2, Y[0], Y[1], Y[2]] = c; PH[a2, Y[0], Y[1], Y[2]] = f
                designed += 1
    star_pts = set((u, u * a % p, 0, u * a * a % p) for a in range(p) for u in range(1, p))
    free = np.argwhere(AL < 0)
    for (a2, b, d, e) in free:
        while True:
            c = rng.randrange(p); f = rng.randrange(p)
            ok = True
            for u in range(1, p):
                if (u, (b + a2 * u) % p, (d + c * u) % p, (e + f * u) % p) in star_pts:
                    ok = False; break
            if ok: break
        AL[a2, b, d, e] = c; PH[a2, b, d, e] = f
    return AL, PH, designed

def main():
    out = []
    for p in [int(s) for s in sys.argv[1:]] or [5, 7]:
        t0 = time.time()
        AL, PH, designed = build(p)
        par, al, ph, idx = lines_through_index(p, AL, PH)
        verts, edges, Ls = local_graph(p, AL, PH, (0, 0, 0, 0), idx, par, al, ph)
        star = [(a, 0, a * a % p) for a in range(p)]
        mstar = max_collinear(star, p)
        # P-stars: star line direction + second-line directions through each P
        byP = {}
        for (a, u, li), L in zip(verts, Ls):
            byP.setdefault((a, u), []).append((L[0], L[2], L[4]))
        mP = max(max_collinear(v + [star[a]], p) for (a, u), v in byP.items())
        hP = sorted(set(len(v) + 1 for v in byP.values()))
        line = (f"p={p}: designed={designed}  |V_X|={len(verts)}  p(p-1)^2={p*(p-1)**2}  edges={len(edges)}  "
                f"host deg at star pts={hP}  max coplanar star lines at X={mstar}  max coplanar in P-stars={mP}  "
                f"({time.time()-t0:.1f}s)")
        print(line, flush=True); out.append(line)

if __name__ == '__main__':
    main()
