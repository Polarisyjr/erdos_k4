"""Referee A: build the local closure graph of F_{a^2+e} directly in K^4 (no use of the
authors' formulas), then check structure, Fourier blocks, degrees, sixth traces.
Usage: python local_graph.py q [q ...]"""
import sys, itertools
from collections import defaultdict, Counter
import numpy as np
from gf import GF

def build(K, X0):
    q = K.q; A, M = K.add, K.mul
    sub = K.sub
    x0, y0, z0, w0 = X0
    alpha = lambda a, e: A[M[a, a], e]
    def line_through(P, m):
        xP, yP, zP, wP = P
        b = sub(yP, M[m, xP]); e = sub(wP, M[b, xP]); al = alpha(m, e); d = sub(zP, M[al, xP])
        return (m, b, d, e, al)
    def point(L, x):
        m, b, d, e, al = L
        return (x, A[M[m, x], b], A[M[al, x], d], A[M[b, x], e])
    verts = []; far = {}
    for s in range(q):
        star = line_through(X0, s)
        assert point(star, x0) == tuple(X0)
        for u in range(1, q):
            xP = A[x0, u]
            P = point(star, xP)
            for m in range(q):
                if m == s: continue
                L = line_through(P, m)
                v = (s, u, m)
                verts.append(v)
                far[v] = [point(L, x) for x in range(q) if x != xP]
    hits = defaultdict(list)
    for v in verts:
        for X in far[v]:
            hits[X].append(v)
    adj = defaultdict(set)
    for X, vs in hits.items():
        for v, w in itertools.combinations(vs, 2):
            assert v[0] != w[0], "same star line far sets meet (triangle?)"
            adj[v].add(w); adj[w].add(v)
    return verts, adj

def analyse(q, out):
    K = GF(q); A, M, sub, div = K.add, K.mul, K.sub, K.div
    verts, adj = build(K, (0, 0, 0, 0))
    n = len(verts); assert n == q * (q - 1) ** 2
    nE = sum(len(a) for a in adj.values()) // 2
    out(f"== q={q}: |V|={n}, edges={nE}, predicted q(q-1)(q-3)^2/2={q*(q-1)*(q-3)**2//2}")
    # relabel (s,u,m) -> (u, r, s), r=(s-m)u
    lab = {v: (v[1], M[sub(v[0], v[2]), v[1]], v[0]) for v in verts}
    U = [(u, r) for u in range(1, q) for r in range(1, q)]
    idx = {ur: k for k, ur in enumerate(U)}
    shift = {}  # (i,j) -> s'-s ; check translation invariance
    for v, nb in adj.items():
        u, r, s = lab[v]
        for w in nb:
            vv, t, s2 = lab[w]
            key = (idx[(u, r)], idx[(vv, t)])
            d = sub(s2, s)
            if key in shift:
                assert shift[key] == d, "not a translation"
            else:
                shift[key] = d
    # each (i,j) with an edge must have exactly q edges (perfect matching over s)
    cnt = Counter()
    for v, nb in adj.items():
        u, r, s = lab[v]
        for w in nb:
            cnt[(idx[(u, r)], idx[(w[1], M[sub(w[0], w[2]), w[1]])])] += 1
    assert all(c == q for c in cnt.values()), "not perfect matchings"
    # compare with the paper's edge condition D and delta formula
    nD = 0
    for (u, r) in U:
        for (v, t) in U:
            if u == v or r == t: continue
            D0 = sub(M[r, u], M[t, v])
            if D0 == 0: continue
            lhs = M[sub(r, t), sub(div(r, u), div(t, v))]
            rhs = M[sub(u, v), D0]
            inD = (lhs == rhs)
            key = (idx[(u, r)], idx[(v, t)])
            assert inD == (key in shift), ("edge condition mismatch", u, r, v, t)
            if inD:
                nD += 1
                delta = A[sub(div(t, v), div(r, u)), div(M[sub(r, t), sub(r, t)], D0)]
                assert delta == shift[key], "delta mismatch"
    # also: no clique edges (u=v,r=t) and no edges with u=v etc.
    assert all(U[i] != U[j] for (i, j) in shift)
    assert all(U[i][0] != U[j][0] and U[i][1] != U[j][1] for (i, j) in shift)
    out(f"  translation structure OK; edge set == D condition; delta formula OK; base edges(ordered)={nD}")
    N = len(U)
    deg = np.zeros(N, dtype=int)
    for (i, j) in shift: deg[i] += 1
    out(f"  degree: min={deg.min()} max={deg.max()} mean={deg.mean():.4f} (q-3)^2/(q-1)={(q-3)**2/(q-1):.4f}; "
        f"(max-q)/sqrt q={(deg.max()-q)/np.sqrt(q):.3f} (min-q)/sqrt q={(deg.min()-q)/np.sqrt(q):.3f}")
    # Fourier blocks
    blocks = {}
    for xi in range(q):
        T = np.zeros((N, N), dtype=complex)
        for (i, j), d in shift.items():
            T[i, j] = K.psi(M[xi, d])
        assert np.allclose(T, T.conj().T)
        blocks[xi] = T
    spec = {xi: np.linalg.eigvalsh(T) for xi, T in blocks.items()}
    nonsq = next(x for x in range(1, q) if x not in K.squares)
    for name, xi in (("0", 0), ("square(1)", 1), (f"nonsquare({nonsq})", nonsq)):
        ev = spec[xi]
        out(f"  block xi={name}: lambda_min={ev[0]:.4f} lambda_2nd_min={ev[1]:.4f} lambda_max={ev[-1]:.4f} "
            f"2nd_max={ev[-2]:.4f}  |lambda_min|/sqrt q={-ev[0]/np.sqrt(q):.3f} /q={-ev[0]/q:.3f} "
            f"/q^(11/12)={-ev[0]/q**(11/12):.3f}")
    # isospectrality across square classes
    for xi in range(1, q):
        rep = 1 if xi in K.squares else nonsq
        assert np.allclose(spec[xi], spec[rep], atol=1e-8), f"xi={xi} not isospectral to rep"
    sq_same_nsq = np.allclose(spec[1], spec[nonsq], atol=1e-8)
    out(f"  all nonzero xi isospectral to their square-class rep: OK; square vs nonsquare same spectrum: {sq_same_nsq}")
    # check full local graph spectrum = union of blocks (small q)
    if n <= 2000:
        vid = {v: k for k, v in enumerate(verts)}
        Afull = np.zeros((n, n))
        for v, nb in adj.items():
            for w in nb: Afull[vid[v], vid[w]] = 1
        evf = np.linalg.eigvalsh(Afull)
        union = np.sort(np.concatenate([spec[x] for x in range(q)]))
        out(f"  full local graph spectrum == union of blocks: {np.allclose(evf, union, atol=1e-7)}; "
            f"full lambda_min={evf[0]:.4f}")
    # sixth traces and direct walk enumeration
    tr6 = {xi: float(np.real(np.trace(np.linalg.matrix_power(blocks[xi], 6)))) for xi in range(q)}
    nbrs = defaultdict(list)
    for (i, j), d in shift.items(): nbrs[i].append((j, d))
    Z = 0; Zeq = 0
    for i in range(N):
        byj = Counter(); byjphi = Counter()
        for a, d1 in nbrs[i]:
            for b, d2 in nbrs[a]:
                for j, d3 in nbrs[b]:
                    byj[j] += 1; byjphi[(j, A[A[d1, d2], d3])] += 1
        Z += sum(c * c for c in byj.values()); Zeq += sum(c * c for c in byjphi.values())
    out(f"  tr(T0^6)={tr6[0]:.1f}  |Z(F_q)| direct={Z}  ratio tr0/q^6={tr6[0]/q**6:.4f}  "
        f"lambda_max^6/q^6={spec[0][-1]**6/q**6:.4f}")
    out(f"  sum_xi tr(T_xi^6)={sum(tr6.values()):.1f}  q|Z_eq| direct={q*Zeq}  |Z_eq|/q^5={Zeq/q**5:.4f}")
    rest0 = sum(spec[0][:-1] ** 6)
    out(f"  sum of lambda^6 over non-top eigenvalues of T0 = {rest0:.1f}; /q^(11/2)={rest0/q**5.5:.4f}")
    out(f"  tr6 per class: square={tr6[1]:.1f} nonsquare={tr6[nonsq]:.1f}; /q^5: {tr6[1]/q**5:.4f}, {tr6[nonsq]/q**5:.4f}")
    # mean-subtraction density bound vs nothing (just report)
    lmin = min(spec[x][0] for x in range(q))
    out(f"  overall lambda_min(T)={lmin:.4f}; density bound |lmin|/(min deg + |lmin|) ~ {(-lmin)/(deg.min()-lmin) if deg.min()>0 else float('nan'):.4f}")
    # base-point independence: compare invariants at random base points
    rng = np.random.default_rng(q)
    for _ in range(2):
        X0 = tuple(int(x) for x in rng.integers(0, q, 4))
        v2, adj2 = build(K, X0)
        nE2 = sum(len(a) for a in adj2.values()) // 2
        degs1 = sorted(len(adj[v]) for v in verts); degs2 = sorted(len(adj2[v]) for v in v2)
        out(f"  base point {X0}: edges={nE2} (origin {nE}); degree multiset equal: {degs1 == degs2}")
    return deg

if __name__ == "__main__":
    lines = []
    def out(s):
        print(s, flush=True); lines.append(s)
    for q in map(int, sys.argv[1:]):
        analyse(q, out)
