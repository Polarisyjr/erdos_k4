"""Double slope fields F_{alpha,phi} over F_p (p prime).
Line with params (a,b,d,e): x -> (x, a x + b, c x + d, f x + e), c = alpha(a,b,d,e), f = phi(a,b,d,e).
Arrays AL, PH have shape (p,p,p,p) indexed [a,b,d,e].
"""
import numpy as np

def make_field(p, alpha, phi):
    a, b, d, e = np.meshgrid(*(np.arange(p),) * 4, indexing='ij')
    AL = np.asarray(alpha(a, b, d, e, p)) % p * np.ones_like(a)
    PH = np.asarray(phi(a, b, d, e, p)) % p * np.ones_like(a)
    return AL.astype(np.int64), PH.astype(np.int64)

def pt_id(p, x, y, z, w):
    return ((x * p + y) * p + z) * p + w

def host_degrees(p, AL, PH):
    """h[Z] = number of host lines through Z, Z in K^4 (id = pt_id)."""
    a, b, d, e = np.meshgrid(*(np.arange(p),) * 4, indexing='ij')
    h = np.zeros(p ** 4, dtype=np.int64)
    for t in range(p):
        ids = pt_id(p, t, (b + a * t) % p, (d + AL * t) % p, (e + PH * t) % p)
        h += np.bincount(ids.ravel(), minlength=p ** 4)
    return h

def lines_through_index(p, AL, PH):
    """dict point id -> list of params (a,b,d,e) of host lines through it."""
    a, b, d, e = np.meshgrid(*(np.arange(p),) * 4, indexing='ij')
    par = np.stack([a.ravel(), b.ravel(), d.ravel(), e.ravel()], 1)
    al = AL.ravel(); ph = PH.ravel()
    idx = {}
    for t in range(p):
        ids = pt_id(p, t, (par[:, 1] + par[:, 0] * t) % p, (par[:, 2] + al * t) % p, (par[:, 3] + ph * t) % p)
        for i, z in enumerate(ids):
            idx.setdefault(int(z), []).append(i)
    return par, al, ph, idx

def meet(p, L1, L2):
    """L = (a,b,c,d,f,e) slope/intercepts. Return list of meeting x (0 or 1 element) or None if equal."""
    a1, b1, c1, d1, f1, e1 = L1; a2, b2, c2, d2, f2, e2 = L2
    if (a1 - a2) % p:
        x = ((b2 - b1) * pow(a1 - a2, p - 2, p)) % p
        if (d1 + c1 * x - d2 - c2 * x) % p == 0 and (e1 + f1 * x - e2 - f2 * x) % p == 0:
            return x
        return None
    if (b1 - b2) % p: return None
    # same y-line: solve z and w
    xs = None
    for (s1, i1, s2, i2) in ((c1, d1, c2, d2), (f1, e1, f2, e2)):
        if (s1 - s2) % p:
            x = ((i2 - i1) * pow(s1 - s2, p - 2, p)) % p
            if xs is None: xs = x
            elif xs != x: return None
        elif (i1 - i2) % p:
            return None
    return xs  # None here would mean identical lines (excluded by caller)

def local_graph(p, AL, PH, X, idx=None, par=None, al=None, ph=None):
    """Local closure graph at base point X=(0,bX,dX,eX) on slice 0.
    Returns vertices list [(a,u,lineindex)], edges list, star params."""
    if idx is None:
        par, al, ph, idx = lines_through_index(p, AL, PH)
    _, bX, dX, eX = X
    verts = []
    for a in range(p):
        c = AL[a, bX, dX, eX]; f = PH[a, bX, dX, eX]
        star_i = ((a * p + bX) * p + dX) * p + eX
        for u in range(1, p):
            P = pt_id(p, u, (bX + a * u) % p, (dX + c * u) % p, (eX + f * u) % p)
            for li in idx[int(P)]:
                if li != star_i:
                    verts.append((a, u, li))
    def L(li):
        aa, bb, dd, ee = par[li]
        return (int(aa), int(bb), int(al[li]), int(dd), int(ph[li]), int(ee))
    Ls = [L(v[2]) for v in verts]
    edges = []
    n = len(verts)
    for i in range(n):
        ai, ui, li = verts[i]
        for j in range(i + 1, n):
            aj, uj, lj = verts[j]
            if ai == aj or li == lj: continue
            x = meet(p, Ls[i], Ls[j])
            if x is None: continue
            # meeting point must differ from P_i (time ui) and P_j (time uj): meeting at time x on L_i;
            # Z = P_i iff x == ui (L_i meets star line only at P_i); Z = P_j iff x == uj and Z on star line j
            # Z on slice 0 is allowed (that is the clique type) -- Z != X automatically.
            if x == ui or x == uj:
                # check whether Z actually equals P_i / P_j
                Zi = (x, (Ls[i][1] + Ls[i][0] * x) % p, (Ls[i][3] + Ls[i][2] * x) % p, (Ls[i][5] + Ls[i][4] * x) % p)
                ci = AL[ai, X[1], X[2], X[3]]; fi = PH[ai, X[1], X[2], X[3]]
                cj = AL[aj, X[1], X[2], X[3]]; fj = PH[aj, X[1], X[2], X[3]]
                Pi = (ui, (X[1] + ai * ui) % p, (X[2] + ci * ui) % p, (X[3] + fi * ui) % p)
                Pj = (uj, (X[1] + aj * uj) % p, (X[2] + cj * uj) % p, (X[3] + fj * uj) % p)
                if Zi == Pi or Zi == Pj: continue
            edges.append((i, j))
    return verts, edges, Ls

def max_collinear(points, p):
    """max number of points of an (affine) set in K^3 lying on a common line (>=min(2,n))."""
    pts = list(set(points)); n = len(pts)
    if n <= 2: return n
    best = 2
    for i in range(n):
        dirs = {}
        for j in range(n):
            if j == i: continue
            v = [(pts[j][k] - pts[i][k]) % p for k in range(3)]
            for k in range(3):
                if v[k]:
                    inv = pow(v[k], p - 2, p); v = tuple((x * inv) % p for x in v); break
            dirs[v] = dirs.get(v, 0) + 1
        best = max(best, 1 + max(dirs.values()))
    return best
