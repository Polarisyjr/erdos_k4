"""Generic crossing-collision-graph tool for an explicit host of lines.

Input: a host as an integer array `lines` of shape (n, q): row i lists the q point ids of line i
(any injective labelling of points; helpers below use id = sum x_i q^i for points of K^4), or a
list of iterables of hashable points (converted with `lines_to_ids`).

A true quadrilateral: 4 distinct lines l1..l4 with l1∩l2, l2∩l3, l3∩l4, l4∩l1 four distinct points.
A crossing: an unordered pair of distinct host lines that meet.  The crossing-collision graph C has
the crossings as vertices and, for every true quadrilateral, the two edges
{l4,l1}~{l2,l3} and {l1,l2}~{l3,l4}.  The adjacency matrix counts multiplicity (a pair of crossings
can be opposite corners of two different quadrilaterals only if the four lines pairwise meet); this
is the same normalisation as kdir_collision_spectrum.py (weight 1 per quadrilateral per edge).

analyze_host returns: #lines, lines per point (min/max), #true quadrilaterals, #crossings, degree
statistics of C, lam_min, lam_max and the Hoffman ratio -lam_min/(lam_max-lam_min).
NOTE: the ratio -lam_min/(lam_max-lam_min) is a proven bound on the independence ratio only when
C is regular (lam_max = degree); the tool reports whether C is regular, and also
  haemers     = -lam_min*lam_max/(dmin^2 - lam_min*lam_max)  (bound on |S|/|V| for any graph, dmin>0),
  mu_min      = smallest eigenvalue of D^-1/2 A D^-1/2,
  vol_hoffman = -mu_min/(1-mu_min)  (bound on vol(S)/vol(C) = degree-weighted density, any graph).

Core enumeration is in quadcore.c (libquadcore.so); `reference_analyze` is an independent slow
pure-Python implementation (dict based, same style as kdir_bruteforce_check.py) for self-checks.
"""
import ctypes, os, time, itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, LinearOperator

_here = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(_here, 'libquadcore.so'))
_i64p = np.ctypeslib.ndpointer(np.int64, flags='C_CONTIGUOUS')
_i32p = np.ctypeslib.ndpointer(np.int32, flags='C_CONTIGUOUS')
_f64p = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
_lib.quad_enum.restype = ctypes.c_int64
_lib.quad_enum.argtypes = [ctypes.c_int32, _i64p, _i32p, _i32p, _i32p, _i64p, _i64p, _i32p, ctypes.c_int32]
_lib.pattern_matvec.restype = None
_lib.pattern_matvec.argtypes = [ctypes.c_int64, _i64p, _i32p, _f64p, _f64p]


# ----------------------------------------------------------------------------- helpers
def lines_to_ids(lines):
    """list of iterables of hashable points -> (n, q) int array of point ids."""
    ids = {}
    out = []
    for L in lines:
        out.append(sorted(ids.setdefault(P, len(ids)) for P in L))
    return np.asarray(out, dtype=np.int64)


def affine_lines(q, bases, dirs):
    """lines {X + t v}: bases (n,4), dirs (n,4) int arrays -> (n, q) point ids, id = sum x_i q^i."""
    bases = np.asarray(bases, dtype=np.int64) % q
    dirs = np.asarray(dirs, dtype=np.int64) % q
    t = np.arange(q, dtype=np.int64)
    pts = (bases[:, None, :] + t[None, :, None] * dirs[:, None, :]) % q        # (n, q, 4)
    w = q ** np.arange(pts.shape[2], dtype=np.int64)
    return pts @ w


# ----------------------------------------------------------------------------- incidence
def build_crossings(lines):
    """returns (cr_i, cr_j, cr_p, per_point_counts).  crossing c = lines cr_i[c] < cr_j[c] meeting at point cr_p[c]."""
    lines = np.asarray(lines, dtype=np.int64)
    n, q = lines.shape
    srt = np.sort(lines, axis=1)
    if (srt[:, 1:] == srt[:, :-1]).any():
        raise ValueError('a line has a repeated point')
    if len(np.unique(srt, axis=0)) != n:
        raise ValueError('host contains a repeated line')
    flat_p = lines.ravel()
    flat_l = np.repeat(np.arange(n, dtype=np.int64), q)
    order = np.lexsort((flat_l, flat_p))
    P = flat_p[order]; Ls = flat_l[order]
    starts = np.flatnonzero(np.r_[True, P[1:] != P[:-1]])
    counts = np.diff(np.r_[starts, len(P)])
    ci, cj, cp = [], [], []
    for m in np.unique(counts):
        if m < 2:
            continue
        s = starts[counts == m]
        blk = Ls[s[:, None] + np.arange(m)[None, :]]            # (#points, m) lines through each point, sorted
        a, b = np.triu_indices(m, 1)
        ci.append(blk[:, a].ravel()); cj.append(blk[:, b].ravel())
        cp.append(np.repeat(P[s], len(a)))
    if not ci:
        z = np.zeros(0, dtype=np.int64)
        return z, z, z, counts
    ci = np.concatenate(ci); cj = np.concatenate(cj); cp = np.concatenate(cp)
    key = ci * n + cj
    order = np.argsort(key, kind='stable')
    ci, cj, cp, key = ci[order], cj[order], cp[order], key[order]
    if (key[1:] == key[:-1]).any():
        raise ValueError('two distinct lines share more than one point')
    return ci, cj, cp, counts


def line_adjacency(n, ci, cj, cp):
    """CSR adjacency of the line-meeting graph with point ids and crossing ids."""
    nc = len(ci)
    src = np.concatenate([ci, cj]); dst = np.concatenate([cj, ci])
    pts = np.concatenate([cp, cp]); cid = np.concatenate([np.arange(nc), np.arange(nc)])
    order = np.lexsort((dst, src))
    src, dst, pts, cid = src[order], dst[order], pts[order], cid[order]
    ptr = np.zeros(n + 1, dtype=np.int64)
    np.add.at(ptr, src + 1, 1)
    ptr = np.cumsum(ptr)
    # compress point ids to int32
    _, pts32 = np.unique(pts, return_inverse=True)
    return ptr, dst.astype(np.int32), pts32.astype(np.int32), cid.astype(np.int32)


def collision_graph(lines):
    """returns dict with crossings, #quadrilaterals and the CSR pattern (indptr, indices) of C."""
    lines = np.asarray(lines, dtype=np.int64)
    n = lines.shape[0]
    ci, cj, cp, counts = build_crossings(lines)
    nc = len(ci)
    ptr, nbr, pt, cid = line_adjacency(n, ci, cj, cp)
    deg = np.zeros(max(nc, 1), dtype=np.int64)
    dummy64 = np.zeros(1, dtype=np.int64); dummy32 = np.zeros(1, dtype=np.int32)
    nq = _lib.quad_enum(n, ptr, nbr, pt, cid, deg, dummy64, dummy32, 0)
    deg = deg[:nc]
    indptr = np.zeros(nc + 1, dtype=np.int64)
    indptr[1:] = np.cumsum(deg)
    indices = np.zeros(max(int(indptr[-1]), 1), dtype=np.int32)
    fillpos = np.ascontiguousarray(indptr[:-1].copy()) if nc else dummy64
    nq2 = _lib.quad_enum(n, ptr, nbr, pt, cid, dummy64, fillpos, indices, 1)
    assert nq == nq2 and (nc == 0 or (fillpos == indptr[1:]).all())
    return dict(n=n, ci=ci, cj=cj, cp=cp, point_counts=counts, nq=int(nq), deg=deg,
                indptr=indptr, indices=indices[:int(indptr[-1])], line_deg=np.diff(ptr))


# ----------------------------------------------------------------------------- spectrum
def extreme_eigs(indptr, indices, nv, dense_max=6000, tol=1e-7, full=False):
    """(lam_min, lam_max, mu_min, method, full_spectrum_or_None) of the multiplicity adjacency matrix A.
    mu_min = smallest eigenvalue of D^-1/2 A D^-1/2 (D = weighted degrees; isolated vertices dropped)."""
    if nv == 0 or len(indices) == 0:
        return 0.0, 0.0, 0.0, 'empty', (np.zeros(nv) if full else None)
    deg = np.diff(indptr).astype(np.float64)
    isd = np.where(deg > 0, 1.0 / np.sqrt(np.maximum(deg, 1.0)), 0.0)
    if nv <= dense_max or full:
        A = sp.csr_matrix((np.ones(len(indices)), indices, indptr), shape=(nv, nv)).toarray()
        assert (A == A.T).all()
        w = np.linalg.eigvalsh(A)
        mu = np.linalg.eigvalsh(A * isd[:, None] * isd[None, :])
        return float(w[0]), float(w[-1]), float(mu[0]), 'dense', w

    def mv(x):
        x = np.ascontiguousarray(x, dtype=np.float64).reshape(nv)
        y = np.empty(nv)
        _lib.pattern_matvec(nv, indptr, indices, x, y)
        return y
    op = LinearOperator((nv, nv), matvec=mv, dtype=np.float64)
    opn = LinearOperator((nv, nv), matvec=lambda x: isd * mv(isd * np.asarray(x).reshape(nv)), dtype=np.float64)
    rng = np.random.default_rng(12345)
    lo = eigsh(op, k=2, which='SA', ncv=48, tol=tol, v0=rng.standard_normal(nv), return_eigenvectors=False)
    hi = eigsh(op, k=2, which='LA', ncv=48, tol=tol, v0=rng.standard_normal(nv), return_eigenvectors=False)
    mu = eigsh(opn, k=2, which='SA', ncv=48, tol=tol, v0=rng.standard_normal(nv), return_eigenvectors=False)
    return float(lo.min()), float(hi.max()), float(mu.min()), 'eigsh', None


def induced_extremes(indptr, indices, nv, mask, dense_max=6000, tol=1e-7):
    """lam_min, lam_max, mean degree of the subgraph of C induced on the crossings with mask True."""
    A = sp.csr_matrix((np.ones(len(indices), dtype=np.float64), indices, indptr), shape=(nv, nv))
    idx = np.flatnonzero(mask)
    S = A[idx][:, idx].tocsr()
    S.sum_duplicates()
    m = S.shape[0]
    d = np.asarray(S.sum(1)).ravel()
    if m == 0 or S.nnz == 0:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    if m <= dense_max:
        w = np.linalg.eigvalsh(S.toarray())
        return float(w[0]), float(w[-1]), float(d.mean()), float(d.min()), float(d.max())
    rng = np.random.default_rng(999)
    lo = eigsh(S, k=2, which='SA', ncv=48, tol=tol, v0=rng.standard_normal(m), return_eigenvectors=False)
    hi = eigsh(S, k=2, which='LA', ncv=48, tol=tol, v0=rng.standard_normal(m), return_eigenvectors=False)
    return float(lo.min()), float(hi.max()), float(d.mean()), float(d.min()), float(d.max())


def analyze_host(lines, name='', q=None, npoints=None, dense_max=6000, full=False, verbose=True,
                 crossing_label=None, label_names=None, induced_max_nnz=400_000_000):
    """Main entry.  `npoints` (or q, then npoints=q^4) is used only to report uncovered points.
    crossing_label(ci, cj) -> integer label per crossing (optional): per-label degree statistics and
    the extreme eigenvalues of the subgraph of C induced on each label class."""
    t0 = time.time()
    g = collision_graph(lines)
    t1 = time.time()
    nc = len(g['ci'])
    deg = g['deg']
    lam_min, lam_max, mu_min, method, spec = extreme_eigs(g['indptr'], g['indices'], nc, dense_max=dense_max, full=full)
    t2 = time.time()
    nnz = len(g['indices'])
    multi = None
    if 0 < nnz <= 60_000_000:
        A = sp.csr_matrix((np.ones(nnz, dtype=np.int8), g['indices'], g['indptr']), shape=(nc, nc))
        A.sum_duplicates()
        multi = (nnz - A.nnz) // 2          # number of doubled (unordered) edges
        del A
    pc = g['point_counts']
    if npoints is None and q is not None:
        npoints = q ** 4
    res = dict(
        name=name, q=q, lines=g['n'],
        points_covered=len(pc), points_total=npoints,
        lpp_min=int(pc.min()), lpp_max=int(pc.max()), lpp_mean=float(pc.mean()),
        line_deg_min=int(g['line_deg'].min()), line_deg_max=int(g['line_deg'].max()),
        quads=g['nq'], crossings=nc, edges=nnz // 2, multi_edges=multi,
        deg_min=int(deg.min()) if nc else 0, deg_max=int(deg.max()) if nc else 0,
        deg_mean=float(deg.mean()) if nc else 0.0, deg_std=float(deg.std()) if nc else 0.0,
        isolated=int((deg == 0).sum()), regular=bool(nc and deg.min() == deg.max()),
        lam_min=lam_min, lam_max=lam_max, mu_min=mu_min, method=method, spectrum=spec,
        t_enum=t1 - t0, t_eig=t2 - t1, classes=[],
    )
    res['hoffman'] = -lam_min / (lam_max - lam_min) if lam_max > lam_min else float('nan')
    res['vol_hoffman'] = -mu_min / (1 - mu_min)
    dmin = res['deg_min']
    res['haemers'] = (-lam_min * lam_max / (dmin * dmin - lam_min * lam_max)) if dmin > 0 else float('nan')
    if crossing_label is not None and nc:
        lab = np.asarray(crossing_label(g['ci'], g['cj']))
        for L in np.unique(lab):
            m = lab == L
            c = dict(label=(label_names[L] if label_names else str(L)), count=int(m.sum()),
                     deg_min=int(deg[m].min()), deg_mean=float(deg[m].mean()), deg_max=int(deg[m].max()),
                     vol_share=float(deg[m].sum() / max(deg.sum(), 1)))
            if nnz <= induced_max_nnz and len(np.unique(lab)) > 1:
                c['ind'] = induced_extremes(g['indptr'], g['indices'], nc, m, dense_max=dense_max)
            res['classes'].append(c)
    res['t_total'] = time.time() - t0
    if verbose:
        print(format_result(res), flush=True)
    return res


def format_result(r):
    q = r['q']
    cov = f"{r['points_covered']}" + (f"/{r['points_total']}" if r['points_total'] else '')
    s = (f"[{r['name']}] lines={r['lines']} covered_points={cov} lines/point(min/max/mean over covered)="
         f"{r['lpp_min']}/{r['lpp_max']}/{r['lpp_mean']:.2f} meets/line(min/max)={r['line_deg_min']}/{r['line_deg_max']}\n"
         f"    quads={r['quads']} crossings={r['crossings']} C-edges={r['edges']} doubled_edges={r['multi_edges']} "
         f"deg(min/mean/max/std)={r['deg_min']}/{r['deg_mean']:.2f}/{r['deg_max']}/{r['deg_std']:.2f} "
         f"isolated={r['isolated']} regular={r['regular']}\n"
         f"    lam_min={r['lam_min']:.4f} lam_max={r['lam_max']:.4f} hoffman={r['hoffman']:.4f} "
         f"haemers={r['haemers']:.4f} mu_min(normalised)={r['mu_min']:.4f} vol_hoffman={r['vol_hoffman']:.4f}")
    if q:
        sd = 2 * np.sqrt(r['deg_mean']) if r['deg_mean'] > 0 else float('nan')
        s += (f" |lam_min|/q={-r['lam_min']/q:.3f} |lam_min|/(2sqrt(meandeg))={-r['lam_min']/sd:.3f} "
              f"hoffman*q={r['hoffman']*q:.3f} meandeg/q^2={r['deg_mean']/q/q:.3f}")
    s += f"  ({r['method']}; enum {r['t_enum']:.1f}s eig {r['t_eig']:.1f}s total {r.get('t_total', 0):.1f}s)"
    for c in r['classes']:
        s += (f"\n    class {c['label']}: crossings={c['count']} deg(min/mean/max)={c['deg_min']}/{c['deg_mean']:.2f}/{c['deg_max']} "
              f"share of total degree={c['vol_share']:.3f}")
        if 'ind' in c:
            lo, hi, dm, dmin, dmax = c['ind']
            sd = 2 * np.sqrt(dm) if dm > 0 else float('nan')
            s += (f"; induced subgraph: deg(min/mean/max)={dmin:.0f}/{dm:.2f}/{dmax:.0f} lam_min={lo:.4f} lam_max={hi:.4f} "
                  f"hoffman={(-lo/(hi-lo) if hi > lo else float('nan')):.4f} |lam_min|/(2sqrt(meandeg))={-lo/sd:.3f}")
    return s


# ----------------------------------------------------------------------------- slow reference
def reference_analyze(lines, spectrum=True):
    """Independent pure-Python implementation (dicts of meeting points, 4 nested loops over ordered
    tuples): #quadrilaterals, crossings, adjacency of C as a dict {(c1,c2): multiplicity} with
    crossings labelled by line pairs (i<j), and optionally the dense spectrum."""
    lines = [frozenset(int(p) for p in L) for L in np.asarray(lines)]
    n = len(lines)
    on = {}
    for i, L in enumerate(lines):
        for P in L:
            on.setdefault(P, []).append(i)
    meet = [dict() for _ in range(n)]
    for P, ls in on.items():
        for i in ls:
            for j in ls:
                if i != j:
                    assert j not in meet[i]
                    meet[i][j] = P
    pairs = sorted((i, j) for i in range(n) for j in meet[i] if i < j)
    cross = {p: c for c, p in enumerate(pairs)}
    nc = len(cross)
    A = {}
    cnt = 0
    for i in range(n):
        for j, Pij in meet[i].items():
            for k, Pjk in meet[j].items():
                if k == i or Pjk == Pij:
                    continue
                for l, Pkl in meet[k].items():
                    if l == j or l == i or Pkl == Pjk:
                        continue
                    Pli = meet[l].get(i)
                    if Pli is None or Pli == Pkl or Pli == Pij or Pkl == Pij or Pli == Pjk:
                        continue
                    cnt += 1
                    # ordered tuple (i,j,k,l) gives the entry c(i,j) -> c(k,l); each matrix entry of a
                    # quadrilateral is produced by exactly 2 of its 8 ordered tuples
                    c1 = cross[(min(i, j), max(i, j))]; c2 = cross[(min(k, l), max(k, l))]
                    A[(c1, c2)] = A.get((c1, c2), 0) + 1
    assert all(v % 2 == 0 for v in A.values())
    A = {k: v // 2 for k, v in A.items()}
    w = None
    if spectrum:
        M = np.zeros((nc, nc))
        for (c1, c2), v in A.items():
            M[c1, c2] = v
        assert (M == M.T).all()
        w = np.linalg.eigvalsh(M) if nc else np.zeros(0)
    return dict(lines=n, quads=cnt // 8, crossings=nc, pairs=pairs, adj=A, spectrum=w,
                lpp_min=min(len(v) for v in on.values()), lpp_max=max(len(v) for v in on.values()))


def selfcheck(lines, name=''):
    """exact comparison of the C core with the pure-Python reference: same crossings (as line pairs),
    same #quadrilaterals, identical adjacency matrix of C including multiplicities."""
    g = collision_graph(lines)
    ref = reference_analyze(lines, spectrum=False)
    ok = g['nq'] == ref['quads'] and list(zip(g['ci'].tolist(), g['cj'].tolist())) == ref['pairs']
    nc = len(g['ci'])
    A = sp.csr_matrix((np.ones(len(g['indices']), dtype=np.int64), g['indices'], g['indptr']), shape=(nc, nc))
    A.sum_duplicates()
    A = A.tocoo()
    mine = {(int(r), int(c)): int(v) for r, c, v in zip(A.row, A.col, A.data)}
    ok = ok and mine == ref['adj']
    print(f'SELFCHECK [{name}] lines={g["n"]} crossings={nc} quads C-core={g["nq"]} reference={ref["quads"]} '
          f'adjacency entries={len(mine)} identical={mine == ref["adj"]}: {"PASS" if ok else "FAIL"}', flush=True)
    return ok
