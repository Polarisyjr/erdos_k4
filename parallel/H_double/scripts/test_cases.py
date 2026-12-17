"""Test families F_{alpha,phi} (p prime): host degree distribution off slice 0, linear-complex rank,
hyperplane-fibration degeneracy, local closure graph at base points on slice 0 (size, edges, components,
exact independence number via HiGHS MILP when small, spectral ratio)."""
import sys, time, random
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from hostlib import make_field, host_degrees, lines_through_index, local_graph

def nonsq(p):
    sq = set(x * x % p for x in range(1, p))
    return min(x for x in range(1, p) if x not in sq)

def rank_mod_p(Mat, p):
    M = Mat.copy() % p; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        nz = np.nonzero(M[:, c])[0]
        for i in nz:
            if i != r: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows: break
    return r

def plucker_rank(p, AL, PH):
    a, b, d, e = [x.ravel() for x in np.meshgrid(*(np.arange(p),) * 4, indexing='ij')]
    c = AL.ravel(); f = PH.ravel()
    cols = [np.ones_like(a), a, c, f, -b, -d, -e, b * c - d * a, b * f - e * a, d * f - e * c]
    return rank_mod_p(np.stack(cols, 1) % p, p)

def hyperplane_fibred(p, AL, PH):
    """lambda=(ly,lz,lw)!=0 s.t. slope combo is a function of intercept combo -> lines in <= p hyperplanes."""
    a, b, d, e = np.meshgrid(*(np.arange(p),) * 4, indexing='ij')
    found = []
    for lam in [(1, z, w) for z in range(p) for w in range(p)] + [(0, 1, w) for w in range(p)] + [(0, 0, 1)]:
        ly, lz, lw = lam
        s = (ly * a + lz * AL + lw * PH) % p; i = (ly * b + lz * d + lw * e) % p
        ok = True
        for v in range(p):
            if len(np.unique(s[i == v])) > 1: ok = False; break
        if ok: found.append(lam)
    return found

def mis_exact(n, edges, tl=60):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    if not edges: return n, True
    m = len(edges)
    rows = np.repeat(np.arange(m), 2); cols = np.array(edges).ravel()
    A = coo_matrix((np.ones(2 * m), (rows, cols)), shape=(m, n))
    res = milp(-np.ones(n), constraints=LinearConstraint(A, -np.inf, 1), integrality=np.ones(n),
               bounds=Bounds(0, 1), options={'time_limit': tl})
    val = int(round(-res.fun)) if res.x is not None else None
    return val, res.status == 0

def components(n, edges):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, j in edges: par[f(i)] = f(j)
    from collections import Counter
    cnt = Counter(f(i) for i in range(n))
    return len(cnt), max(cnt.values()) if cnt else 0

FAMS = {
    'P1 contact  phi=b, alpha=b^2-ae+3a^2': (lambda a,b,d,e,p: b*b - a*e + 3*a*a, lambda a,b,d,e,p: b),
    'contact+d   phi=b, alpha=b^2-ae+3a^2+d^2': (lambda a,b,d,e,p: b*b - a*e + 3*a*a + d*d, lambda a,b,d,e,p: b),
    'swapped     phi=d, alpha=ae+b^2': (lambda a,b,d,e,p: a*e + b*b, lambda a,b,d,e,p: d),
    'translation (a^2, a^3)': (lambda a,b,d,e,p: a*a, lambda a,b,d,e,p: a**3),
    'new         (a^2, ad)': (lambda a,b,d,e,p: a*a, lambda a,b,d,e,p: a*d),
    'new         (ae+b^2, ad+e^2)': (lambda a,b,d,e,p: a*e + b*b, lambda a,b,d,e,p: a*d + e*e),
    'elliptic    (eps*e, d)': (lambda a,b,d,e,p: nonsq(p)*e, lambda a,b,d,e,p: d),
    'degenerate  phi=0, alpha random': ('rand', lambda a,b,d,e,p: 0*a),
    'degenerate  phi=a, alpha random': ('rand', lambda a,b,d,e,p: a),
    'random      (alpha,phi)': ('rand', 'rand'),
}

def main(ps, do_mis=True):
    rng = np.random.default_rng(7)
    for p in ps:
        print(f"===== p = {p} =====", flush=True)
        for name, (fa, fp) in FAMS.items():
            t0 = time.time()
            fa2 = (lambda a,b,d,e,p: rng.integers(0, p, a.shape)) if fa == 'rand' else fa
            fp2 = (lambda a,b,d,e,p: rng.integers(0, p, a.shape)) if fp == 'rand' else fp
            AL, PH = make_field(p, fa2, fp2)
            h = host_degrees(p, AL, PH).reshape(p, p ** 3)[1:]   # off slice 0
            pr = plucker_rank(p, AL, PH)
            hf = hyperplane_fibred(p, AL, PH)
            par, al, ph, idx = lines_through_index(p, AL, PH)
            msg = (f"{name:42s} h: mean={h.mean():.2f} var={h.var():.2f} min={h.min()} max={h.max()} "
                   f"frac(h=p)={np.mean(h==p):.2f} | Plucker rank={pr} ({10-pr} lin. complexes) | fibred lam={hf[:2]}")
            print(msg, flush=True)
            for X in [(0, 0, 0, 0), (0, 1, 2, 3 % p)]:
                verts, edges, Ls = local_graph(p, AL, PH, X, idx, par, al, ph)
                n = len(verts)
                nc, big = components(n, edges)
                line = f"      X={X}: |V|={n} |E|={len(edges)} avgdeg={2*len(edges)/max(n,1):.1f} comps={nc} largest={big}"
                if n:
                    Adj = np.zeros((n, n))
                    for i, j in edges: Adj[i, j] = Adj[j, i] = 1
                    ev = np.sort(np.abs(np.linalg.eigvalsh(Adj)))[::-1]
                    line += f" |lam2|/lam1={ev[1]/max(ev[0],1e-9):.2f}"
                if do_mis and n <= 400:
                    val, opt = mis_exact(n, edges, tl=40)
                    line += f" alpha(G)={val}{'' if opt else '(time-limit LB)'} ratio={val/n:.3f}" if val is not None else " alpha: none"
                print(line + f"  [{time.time()-t0:.1f}s]", flush=True)

if __name__ == '__main__':
    main([int(s) for s in sys.argv[1:]] or [5])
