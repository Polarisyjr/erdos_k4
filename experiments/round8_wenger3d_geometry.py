# Round 8, part G: geometry of the 3D Wenger (Heisenberg) copies inside the 4D contact family.
# Output appended to notes/checks/2026-12-16-round8.txt (via tee in the driver).
import itertools
import sys
from collections import Counter, defaultdict
import numpy as np
from round8_common import GF, Wenger3D, two_path_table


def wenger_checks(q):
    F = GF(q)
    G = Wenger3D(F)
    A, M, neg = F.A, F.M, F.neg
    N = G.N
    print(f"--- G1-G5  3D Wenger, q={q}")
    # G1: counts, degrees, each line has q distinct points, each point q distinct lines
    assert all(len(set(G.LP[l])) == q for l in range(N))
    assert all(len(set(G.PL[p])) == q for p in range(N))
    inc = Counter(G.LP.flatten().tolist())
    assert all(inc[p] == q for p in range(N))
    # incidence consistency
    for p in range(N):
        for l in G.PL[p]:
            assert p in G.LP[l]
    # two lines meet in <= 1 point and intersection criterion
    ptsets = [set(G.LP[l].tolist()) for l in range(N)]
    bad = 0
    meetcount = 0
    for l in range(N):
        a, b, e = G.ln(l)
        for m in range(l + 1, N):
            a2, b2, e2 = G.ln(m)
            s = len(ptsets[l] & ptsets[m])
            assert s <= 1
            crit = (a != a2) and M[F.sub(e, e2), F.sub(a, a2)] == M[F.sub(b, b2), F.sub(b, b2)]
            if crit != (s == 1):
                bad += 1
            meetcount += s
    print(f"G1 q={q}: |P|=|L|={N}, point degree q, line size q, two lines meet <=1 point; "
          f"criterion [a!=a', (e-e')(a-a')=(b-b')^2] mismatches={bad}; meeting pairs={meetcount}"
          f" (predicted q^3*q*(q-1)/2={N*q*(q-1)//2})")
    # G2: lines through X lie in contact plane pi_X: w-w0 = y0(x-x0) - x0(y-y0); no other line in pi_X
    def in_plane(P, X):
        x, y, w = G.pt(P)
        x0, y0, w0 = G.pt(X)
        lhs = F.sub(w, w0)
        rhs = F.sub(M[y0, F.sub(x, x0)], M[x0, F.sub(y, y0)])
        return lhs == rhs
    other = 0
    for X in range(0, N, max(1, N // 50)):
        for l in G.PL[X]:
            assert all(in_plane(P, X) for P in G.LP[l])
        cnt = sum(1 for l in range(N) if all(in_plane(P, X) for P in G.LP[l]))
        other += cnt - q
    print(f"G2 q={q}: lines through X lie in pi_X: OK on sampled X; extra family lines inside pi_X: {other}")
    # G3: triangle-free (no point X != Z collinear AND joined by a 2-path through Y off line XZ)
    collinear = np.zeros((N, N), dtype=bool)
    for l in range(N):
        P = G.LP[l]
        collinear[np.ix_(P, P)] = True
    np.fill_diagonal(collinear, False)
    key, l1, l2, Ys = two_path_table(G)
    X = key // N
    Z = key % N
    tri = int(collinear[X, Z].sum())
    print(f"G3 q={q}: number of 2-paths X-Y-Z with X,Z collinear = {tri}  (0 <=> triangle-free); "
          f"total 2-paths (X<Z) = {len(key)} (pred q^3*q(q-1)*(q-1)^2/2 = {N*q*(q-1)*(q-1)**2//2})")
    # G4: 2-path multiplicity W(X,Z)
    uk, cnts = np.unique(key, return_counts=True)
    Wd = Counter(cnts.tolist())
    ncol = int(collinear.sum() // 2)
    total_pairs = N * (N - 1) // 2
    print(f"G4 q={q}: unordered pairs {total_pairs}; collinear {ncol}; pairs with W>=1: {len(uk)}; "
          f"W distribution {dict(sorted(Wd.items()))}")
    # classify by (x_X == x_Z?)
    Xs, Zs = uk // N, uk % N
    xX, xZ = Xs // (q * q), Zs // (q * q)
    cls = defaultdict(Counter)
    for same, w in zip((xX == xZ).tolist(), cnts.tolist()):
        cls['x_X=x_Z' if same else 'x_X!=x_Z'][w] += 1
    print(f"G4 q={q}: W by class {{class: {{W: #pairs}}}} = {dict((k, dict(sorted(v.items()))) for k, v in cls.items())}")
    # closing partners: common neighbours collinear (on h = pi_X cap pi_Z), pencil map is Moebius
    order = np.argsort(key, kind='stable')
    ks, Ys_s, l1s, l2s = key[order], Ys[order], l1[order], l2[order]
    starts = np.searchsorted(ks, uk)
    ends = np.searchsorted(ks, uk, side='right')
    rng = np.random.default_rng(1)
    sample = rng.choice(len(uk), size=min(400, len(uk)), replace=False)
    ncoll_fail = 0
    moeb_fail = 0
    for i in sample:
        ys = Ys_s[starts[i]:ends[i]]
        if len(ys) < 3:
            continue
        pts = [G.pt(y) for y in ys]
        # collinearity in AG(3,q): all points on line through first two
        p0, p1 = pts[0], pts[1]
        d = tuple(F.sub(p1[k], p0[k]) for k in range(3))
        for p in pts[2:]:
            v = tuple(F.sub(p[k], p0[k]) for k in range(3))
            # v parallel to d: cross product zero
            cr = [F.sub(M[v[1], d[2]], M[v[2], d[1]]), F.sub(M[v[2], d[0]], M[v[0], d[2]]),
                  F.sub(M[v[0], d[1]], M[v[1], d[0]])]
            if any(cr):
                ncoll_fail += 1
        # Moebius: slopes a(l1) -> a(l2) preserve cross ratio
        sa = [l1s[j] // (q * q) for j in range(starts[i], ends[i])]
        sb = [l2s[j] // (q * q) for j in range(starts[i], ends[i])]
        if len(sa) >= 4:
            def cross(u):
                a, b, c, d2 = u
                num = M[F.sub(a, c), F.sub(b, d2)]
                den = M[F.sub(a, d2), F.sub(b, c)]
                return None if den == 0 else F.div(num, den)
            for idx in itertools.combinations(range(len(sa)), 4):
                c1 = cross([sa[t] for t in idx])
                c2 = cross([sb[t] for t in idx])
                if c1 != c2:
                    moeb_fail += 1
                    break
    print(f"G4 q={q}: sampled {len(sample)} pairs: closing partners not collinear: {ncoll_fail}; "
          f"pencil map not cross-ratio preserving: {moeb_fail}")
    # G5: quadrilaterals = sum_pairs C(W,2)/2 ; types by x-coordinates of vertices
    nq = int((cnts * (cnts - 1) // 2).sum()) // 2
    print(f"G5 q={q}: #quadrilaterals = {nq}  (q^8 = {q**8}; ratio {nq/q**8:.4f})")
    # type classification on a sample of pairs: vertices X, Y, Z, Y' -> x-pattern
    tcount = Counter()
    for i in range(len(uk)):
        if cnts[i] < 2:
            continue
        x0 = int(Xs[i] // (q * q))
        x2 = int(Zs[i] // (q * q))
        ys = Ys_s[starts[i]:ends[i]] // (q * q)
        for u, v in itertools.combinations(ys.tolist(), 2):
            xs = (x0, u, x2, v)
            if len(set(xs)) == 4:
                tcount['generic(4 distinct x)'] += 1
            elif x0 == x2 and u == v:
                tcount['parallelogram(x1=x3,x2=x4)'] += 1
            else:
                tcount['other ' + str(sorted(Counter(xs).values()))] += 1
    tcount = {k: v // 2 for k, v in tcount.items()}
    print(f"G5 q={q}: quadrilateral x-types {tcount}")
    # G7: pigeonhole bound
    bound = len(uk) / (q - 1) ** 2
    print(f"G7 q={q}: per-copy bound I_RB <= #(pairs with W>=1)/(q-1)^2 = {bound:.1f}"
          f"  = {bound/q**4:.4f} q^4   (trivial max q^3*floor(q/2)*ceil(q/2) = {N*(q//2)*((q+1)//2)})")
    return G


def contact_checks(q, Cset):
    """4D contact family restricted to c in Cset: lines L(a,b,c,d,e)."""
    F = GF(q)
    A, M, neg = F.A, F.M, F.neg
    print(f"--- G6  4D contact family, q={q}, c in {Cset}")
    def pidx(x, y, z, w):
        return ((x * q + y) * q + z) * q + w
    lines = []
    for a, b, c, d, e in itertools.product(range(q), range(q), Cset, range(q), range(q)):
        lines.append((a, b, c, d, e))
    LP = []
    for (a, b, c, d, e) in lines:
        pts = []
        for x in range(q):
            pts.append(pidx(x, A[M[a, x], b], A[M[c, x], d], A[M[b, x], e]))
        LP.append(pts)
    # G6a: each line lies in the 3-space z - c x = d, and projects to the Wenger line (a,b,e)
    for (a, b, c, d, e), pts in zip(lines, LP):
        for P in pts:
            x, y, z, w = P // q**3, (P // q**2) % q, (P // q) % q, P % q
            assert F.sub(z, M[c, x]) == d
            assert y == A[M[a, x], b] and w == A[M[b, x], e]
    # K^6 coordinates sigma=(a,c,b), beta=(b,d,e): sigma_3 = beta_1 by construction
    PL = defaultdict(list)
    for i, pts in enumerate(LP):
        for P in pts:
            PL[P].append(i)
    degs = Counter(len(v) for v in PL.values())
    print(f"G6 q={q}: |lines|={len(lines)}, point degrees {dict(degs)} (pred |C|*q={len(Cset)*q})")
    # copies containing a point: for each c exactly one d
    # cross-copy check: lines from same c and different d never meet; enumerate quads via 2-paths
    paths = defaultdict(list)
    for Y, ls in PL.items():
        for i, j in itertools.permutations(ls, 2):
            for X in LP[i]:
                if X == Y:
                    continue
                for Z in LP[j]:
                    if Z == Y or X >= Z:
                        continue
                    paths[(X, Z)].append((i, Y, j))
    pat = Counter()
    nquad = 0
    for (X, Z), lst in paths.items():
        for (i, Y, j), (i2, Y2, j2) in itertools.combinations(lst, 2):
            ls4 = [i, j, j2, i2]
            if len(set(ls4)) < 4 or Y == Y2:
                continue
            nquad += 1
            cs = [lines[t][2] for t in ls4]
            ds = [(lines[t][2], lines[t][3]) for t in ls4]
            ncopies = len(set(ds))
            proj = len(set((lines[t][0], lines[t][1], lines[t][4]) for t in ls4))
            key = ('c-pattern ' + ''.join('0' if c == Cset[0] else '1' for c in cs),
                   'copies=%d' % ncopies, 'proj-lines=%d' % proj)
            pat[key] += 1
    # each quadrilateral counted twice (two diagonals); also cyclic orientation normalisation
    canon = Counter()
    for k, v in pat.items():
        s = k[0].split()[1]
        rots = [s[i:] + s[:i] for i in range(4)] + [(s[::-1])[i:] + (s[::-1])[:i] for i in range(4)]
        canon[(min(rots),) + k[1:]] += v
    print(f"G6 q={q}: #quadrilaterals = {nquad//2}; by (cyclic c-pattern, #distinct copies, #distinct projected Wenger lines):")
    for k, v in sorted(canon.items()):
        print(f"      {k}: {v//2}")


if __name__ == "__main__":
    qs = [int(a) for a in sys.argv[1:]] or [3, 5, 7]
    for q in qs:
        wenger_checks(q)
    contact_checks(3, [0])
    contact_checks(3, [0, 1])
    contact_checks(5, [0, 1])
