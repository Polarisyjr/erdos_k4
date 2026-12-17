"""Round 9a verification: rich points in one 3D Wenger copy.

Sections (labels used in proofs/conlon_round9a_rich_points.md):
  V1  line-intersection graph is the Cayley graph Cay(K^3, Q), Q = {(al,be,ga): al != 0, al*ga = be^2}
  V2  spectrum of Cay(K^3, Q): nontrivial |eigenvalue| <= q  (exact eigenvalue list)
  V3  pencil-correspondence formula a(v) = s + kappa/(D(v-t)), translation by D^2/kappa
  V4  constructions (line star, fibre star, two-slope): independent 2+2 count, rich counts
  V5  every inequality of Theorem 2 / Lemma 3 evaluated on every colouring found by the search
  V6  w-invariant lemma: planar mixed 2-paths between two planar points <= q-1 (on einv outputs)
  V7  planar lemma of round7_route1_3d (Lemma 1.1(1)) exhaustively for q = 5, 7
Usage: python3 round9a_verify.py [section ...]   (default: all)
"""
import sys, os, glob, itertools, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF, Wenger3D, brute_quads_22

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'round9a_out')


def line_diff_in_Q(F, l, m, q):
    a, b, e = l // (q * q), (l // q) % q, l % q
    a2, b2, e2 = m // (q * q), (m // q) % q, m % q
    al, be, ga = F.sub(a, a2), F.sub(b, b2), F.sub(e, e2)
    return al != 0 and F.mul(al, ga) == F.mul(be, be)


def cayley_adj(F):
    q = F.q
    N = q ** 3
    idx = np.arange(N)
    a, b, e = idx // (q * q), (idx // q) % q, idx % q
    AL = F.A[a[:, None], F.neg[a][None, :]]
    BE = F.A[b[:, None], F.neg[b][None, :]]
    GA = F.A[e[:, None], F.neg[e][None, :]]
    return ((AL != 0) & (F.M[AL, GA] == F.M[BE, BE])).astype(np.int64)


def mm(A, B):
    # exact integer matrix product via float64 BLAS (entries far below 2^53)
    return np.rint(A.astype(np.float64) @ B.astype(np.float64)).astype(np.int64)


def incidence(G):
    N, q = G.N, G.q
    Inc = np.zeros((N, N), dtype=np.int64)  # lines x points
    for l in range(N):
        Inc[l, G.LP[l]] = 1
    return Inc


def V1():
    for q in (3, 5, 7):
        F = GF(q); G = Wenger3D(F)
        Inc = incidence(G)
        meet = mm(Inc, Inc.T)
        np.fill_diagonal(meet, 0)
        A = cayley_adj(F)
        print(f"V1 q={q}: max |l cap m| over l!=m = {meet.max()}, mismatches with Cayley criterion = {int(((meet > 0) != (A > 0)).sum())}, degree = {A.sum(1).min()}..{A.sum(1).max()} (q(q-1) = {q*(q-1)})")


def V2():
    for q in (3, 5, 7, 9, 11, 13):
        F = GF(q)
        A = cayley_adj(F).astype(np.float64)
        ev = np.linalg.eigvalsh(A)
        r = np.round(ev).astype(int)
        assert np.abs(ev - r).max() < 1e-6
        vals, cnt = np.unique(r, return_counts=True)
        top = r.max()
        nontriv = np.sort(np.abs(r))[::-1]
        second = sorted(abs(v) for v in vals if v != top)[-1]
        print(f"V2 q={q}: eigenvalues " + ", ".join(f"{v}^{c}" for v, c in zip(vals, cnt)) + f"; top = {top} = q(q-1)? {top == q*(q-1)}; max nontrivial |ev| = {second} (= q? {second == q})")


def V3():
    rng = np.random.default_rng(0)
    for q in (5, 7, 11, 13):
        F = GF(q); G = Wenger3D(F)
        bad = 0; tested = 0
        for _ in range(400):
            X, Z = rng.integers(0, G.N, 2)
            t, y1, w1 = G.pt(X); u, y2, w2 = G.pt(Z)
            if t == u:
                continue
            D = F.sub(u, t)
            kappa = F.sub(F.add(F.sub(w2, w1), F.mul(t, y2)), F.mul(u, y1))
            s = F.div(F.sub(y2, y1), D)
            if kappa == 0:
                continue
            # actual 2-paths X - Y - Z
            setZ = {}
            for m in G.PL[Z]:
                for P in G.LP[m]:
                    setZ[int(P)] = m // (q * q)
            for l in G.PL[X]:
                a = l // (q * q)
                for P in G.LP[l]:
                    P = int(P)
                    if P == X or P not in setZ or P == Z:
                        continue
                    v = G.pt(P)[0]
                    ap = setZ[P]
                    tested += 1
                    pred_a = F.add(s, F.div(kappa, F.mul(D, F.sub(v, t))))
                    pred_ap = F.add(s, F.div(kappa, F.mul(D, F.sub(v, u))))
                    # translation in u = 1/(a-s): 1/(a'-s) = 1/(a-s) - D^2/kappa
                    ua, uap = F.inv[F.sub(a, s)], F.inv[F.sub(ap, s)]
                    tr = F.sub(ua, F.div(F.mul(D, D), kappa))
                    if pred_a != a or pred_ap != ap or tr != uap:
                        bad += 1
        print(f"V3 q={q}: {tested} 2-paths checked, {bad} exceptions to a(v)=s+kappa/(D(v-t)), a'(v)=s+kappa/(D(v-u)), u'=u-D^2/kappa")


def pair_stats(G, colour, Inc=None):
    """Independent 2+2 count by matrix products (triangle-free geometry):
    C_R[X,Y] = 1 iff X != Y lie on a common red line; mixed X->Z paths = (C_R C_B)[X,Z]."""
    N = G.N
    if Inc is None:
        Inc = incidence(G)
    IR = Inc[colour == 1].T  # points x red lines
    IB = Inc[colour == 2].T
    CR = mm(IR, IR.T); np.fill_diagonal(CR, 0)
    CB = mm(IB, IB.T); np.fill_diagonal(CB, 0)
    assert CR.max() <= 1 and CB.max() <= 1
    MRB = mm(CR, CB)
    mix = MRB + MRB.T
    rr = mm(CR, CR); bb = mm(CB, CB)
    iu = np.triu_indices(N, 1)
    m, r, b = mix[iu], rr[iu], bb[iu]
    quads = int((m * (m - 1) // 2 + r * b).sum())
    dR, dB = IR.sum(1), IB.sum(1)
    return dict(quads=quads, maxmix=int(m.max()) if len(m) else 0, CR=CR, CB=CB, IR=IR, IB=IB, dR=dR, dB=dB, MRB=MRB)


def theorem_check(G, colour, theta, st=None, Inc=None):
    """Evaluate every inequality of Lemma 3 / Theorem 2 on a 2+2-free colouring."""
    q, N = G.q, G.N
    if st is None:
        st = pair_stats(G, colour, Inc)
    dR, dB = st['dR'], st['dB']
    S = np.where(np.minimum(dR, dB) >= theta)[0]
    s = len(S)
    inS = np.zeros(N, dtype=np.int64); inS[S] = 1
    IR, IB = st['IR'], st['IB']
    fR = mm(IR.T, inS[:, None])[:, 0]  # per red line |l cap S|
    fB = mm(IB.T, inS[:, None])[:, 0]
    FR, FB = fR.sum(), fB.sum()
    nR2, nB2 = (fR ** 2).sum(), (fB ** 2).sum()
    # T = sum over (red l, blue m) meeting of fR(l) fB(m)
    Inc = Inc if Inc is not None else incidence(G)
    LR = Inc[colour == 1]; LB = Inc[colour == 2]
    meetRB = mm(LR, LB.T) > 0
    T = int(mm(mm(fR[None, :], meetRB), fB[:, None])[0, 0])
    LB_ = (q - 1) / q ** 2 * FR * FB - q * math.sqrt(nR2 * nB2)
    UB_ = s * (s - 1) / 2 + q * (nR2 + nB2)
    # Lemma 3(i): sum_{Y in S} n_R(Y) d_B(Y)(q-1) <= |S| q^3 and colour swap
    CR, CB = st['CR'], st['CB']
    nR = CR[S][:, S].sum(1)  # n_R(Y) = # X in S, X != Y, on a common red line with Y
    nB = CB[S][:, S].sum(1)
    lhsR = int((nR * dB[S]).sum() * (q - 1)); lhsB = int((nB * dR[S]).sum() * (q - 1))
    # also the identity ||fR||^2 = sum_S dR + sum_S nR
    idR = (nR2 == dR[S].sum() + nR.sum()); idB = (nB2 == dB[S].sum() + nB.sum())
    eps = theta / q
    den = eps ** 2 * (q - 1) - 0.5
    bound = 1.5 * q ** 2 * (1 + 2 * q / (eps * (q - 1))) / den if den > 0 else float('inf')
    return dict(S=s, T=T, LB=LB_, UB=UB_, okLB=T >= LB_ - 1e-9, okUB=T <= UB_ + 1e-9,
                lem3=(lhsR <= s * q ** 3 and lhsB <= s * q ** 3), ident=(idR and idB), bound=bound,
                FR=int(FR), FB=int(FB), nR2=int(nR2), nB2=int(nB2))


def constructions(G):
    q, N = G.q, G.N
    out = {}
    def L(a, b, e):
        return (a * q + b) * q + e
    c = np.zeros(N, dtype=np.int64)
    for x in range(q):  # line star on L0 = W(0,0,0): points (x,0,0)
        p = G.LP[L(0, 0, 0)][x]
        for a in range(1, q):
            c[G.PL[p][a]] = 1 if a % 2 else 2
    out['linestar'] = c
    c = np.zeros(N, dtype=np.int64)
    for w in range(q):  # fibre star at points (0,0,w)
        p = w
        for a in range(q):
            c[G.PL[p][a]] = 1 if a % 2 else 2
    out['fibrestar'] = c
    c = np.zeros(N, dtype=np.int64)
    for b in range(q):
        for e in range(q):
            c[L(0, b, e)] = 1; c[L(1, b, e)] = 2
    out['twoslope'] = c
    return out


def V4():
    for q in (3, 5, 7, 9, 11, 13):
        F = GF(q); G = Wenger3D(F); Inc = incidence(G)
        for name, c in constructions(G).items():
            st = pair_stats(G, c, Inc)
            th = max(1, (q - 1) // 2)
            rich = int((np.minimum(st['dR'], st['dB']) >= th).sum())
            I = int((st['dR'] * st['dB']).sum())
            extra = ''
            if q <= 5:
                extra = f", brute-force quads = {brute_quads_22(G, c)}"
            print(f"V4 q={q} {name}: 2+2 quads = {st['quads']}{extra}, max mixed/pair = {st['maxmix']}, I_RB = {I}, #points with min(dR,dB) >= {th}: {rich}")


def V5():
    files = sorted(glob.glob(os.path.join(OUT, 'q*_t*_*.txt')))
    cache = {}
    rows = []
    for f in files:
        base = os.path.basename(f)[:-4]
        q = int(base.split('_')[0][1:]); th = int(base.split('_')[1][1:])
        if q not in cache:
            F = GF(q); G = Wenger3D(F); cache[q] = (G, incidence(G))
        G, Inc = cache[q]
        c = np.loadtxt(f, dtype=np.int64)
        st = pair_stats(G, c, Inc)
        r = theorem_check(G, c, th, st, Inc)
        I = int((st['dR'] * st['dB']).sum())
        rows.append((q, th, base, st['quads'], st['maxmix'], r, I))
        print(f"V5 {base}: quads={st['quads']} maxmix={st['maxmix']} I_RB={I} |S|={r['S']} T={r['T']} "
              f"LB={r['LB']:.1f} UB={r['UB']:.1f} okLB={r['okLB']} okUB={r['okUB']} lem3={r['lem3']} ident={r['ident']} thm-bound={r['bound']:.3g}")
    # summary: best rich count per (q, theta)
    best = {}
    for q, th, base, quads, mm, r, I in rows:
        if quads != 0:
            continue
        k = (q, th)
        if k not in best or r['S'] > best[k][0]:
            best[k] = (r['S'], base)
    print("V5 summary: best verified rich count per (q, theta)")
    for k in sorted(best):
        print(f"   q={k[0]:2d} theta={k[1]}: rich={best[k][0]:4d}  rich/q={best[k][0]/k[0]:.2f}  ({best[k][1]})")
    return best


def V6():
    files = sorted(glob.glob(os.path.join(OUT, 'q*einv*.txt')))
    for f in files:
        base = os.path.basename(f)[:-4]
        q = int(base.split('_')[0][1:])
        F = GF(q)
        c = np.loadtxt(f, dtype=np.int64)
        # planar colouring of y = a x + b by (a,b) (einv: independent of e)
        pc = c.reshape(q, q, q)
        assert (pc == pc[:, :, :1]).all(), "not w-invariant"
        pc = pc[:, :, 0]
        # pencil at planar point (x,y): slope a -> line (a, y - a x)
        pts = [(x, y) for x in range(q) for y in range(q)]
        pen = {}
        for (x, y) in pts:
            pen[(x, y)] = [int(pc[a, F.sub(y, F.mul(a, x))]) for a in range(q)]
        worst = 0; npairs = 0; richp = 0
        th = int(base.split('_')[1][1:])
        for P in pts:
            r = pen[P].count(1); b = pen[P].count(2)
            if min(r, b) >= th:
                richp += 1
        for P, P2 in itertools.permutations(pts, 2):
            if P >= P2:
                continue
            cP, cQ = pen[P], pen[P2]
            if not any(cP) or not any(cQ):
                continue
            cnt = 0
            for a in range(q):
                if cP[a] == 0:
                    continue
                b0 = F.sub(P[1], F.mul(a, P[0]))
                for a2 in range(q):
                    if cQ[a2] == 0 or cQ[a2] == cP[a] or a2 == a:
                        continue
                    b2 = F.sub(P2[1], F.mul(a2, P2[0]))
                    xm = F.div(F.sub(b2, b0), F.sub(a, a2))
                    ym = F.add(F.mul(a, xm), b0)
                    if (xm, ym) in (P, P2):
                        continue
                    cnt += 1
            worst = max(worst, cnt); npairs += 1
        print(f"V6 {base}: planar rich points (theta={th}) = {richp}; max planar mixed 2-paths over {npairs} pairs = {worst} (claim <= q-1 = {q-1}: {worst <= q-1})")


def V7():
    for q in (5, 7):
        F = GF(q)
        # lines of AG(2,q): ('v', c): x = c ; ('s', m, k): y = m x + k
        lines = [('v', c) for c in range(q)] + [('s', m, k) for m in range(q) for k in range(q)]
        pts_of = {}
        for Lr in lines:
            if Lr[0] == 'v':
                pts_of[Lr] = frozenset((Lr[1], y) for y in range(q))
            else:
                pts_of[Lr] = frozenset((x, F.add(F.mul(Lr[1], x), Lr[2])) for x in range(q))
        through0 = [Lr for Lr in lines if (0, 0) in pts_of[Lr]]
        avoid0 = [Lr for Lr in lines if (0, 0) not in pts_of[Lr]]
        def meet(l1, l2):
            s = pts_of[l1] & pts_of[l2]
            return next(iter(s)) if len(s) == 1 else None
        def has22(reds, blues):
            for R2 in itertools.combinations(reds, 2):
                four = list(R2) + list(blues)
                for perm in itertools.permutations(four[1:]):
                    cyc = [four[0]] + list(perm)
                    if cyc[1] > cyc[3]:
                        continue
                    P = [meet(cyc[i], cyc[(i + 1) % 4]) for i in range(4)]
                    if None in P or len(set(P)) < 4:
                        continue
                    return True
            return False
        fails = 0; tot = 0
        for reds in itertools.combinations(through0, 5):
            for blues in itertools.combinations(avoid0, 2):
                tot += 1
                if not has22(reds, blues):
                    fails += 1
        print(f"V7 q={q}: planar lemma 1.1(1): {tot} configurations (5 red through P0, 2 blue avoiding P0), {fails} without a 2+2 quadrilateral")


if __name__ == '__main__':
    secs = sys.argv[1:] or ['V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'V7']
    for s in secs:
        t = time.time()
        globals()[s]()
        print(f"[{s} done in {time.time()-t:.1f}s]", flush=True)
