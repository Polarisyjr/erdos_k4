"""Round 7 checks for proofs/conlon_round7_random_side.md.

Part A (K^6 random side, sections 1-4 of the write-up), q in {5,7}:
  A0  spectrum of Cay(K^6, U_t R_t \\ 0) (eigenvalue classes) by direct character sums.
  A1  exact identity  Q4 = tr A^4 - Back - Coll - Tri  and its variance form, checked against a
      brute-force quadrilateral count on small random families (q=5).
  A2  per-time-pattern multilinear decomposition  sum_tau Lambda_tau = main + V + C + H  (q=5),
      with H computed independently from the slice matrices G_{t,u}.
  A3  table of the decomposition for hosts / random families; Fourier biases on K^6.
  A4  coloured counts N_alt = tr((A_R A_B)^2), N_pair = sum_{X!=Z} W_R W_B against brute force,
      and the A1/A2/A3/A3-random colourings with K^6 Fourier biases of the colour classes.
Part B (v5 host, section 5):
  B1  every v5 quadrilateral has its four dual points (a_i,b_i) on a parabola b=alpha a^2+beta a+gamma,
      alpha != 0, with a1+a3=a2+a4; count check q^5(q-1)^2(q-3); kappa-invariance.
  B2  sheet graphs H_{Pi,kappa} are Cay(K^2, C), C={(u,-u^3/3)}; exhaustive adjacency check.
  B3  Weil constant M(q)=max_{xi!=0}|hat 1_C(xi)| versus 2 sqrt q + 1.
  B4  pair-count inequality of Theorem 5.3 on random colourings of H_q (formula vs direct count).
  B5  local search (C++ tool round7_hq_search.cpp) for pair-free / 2+2-free colourings of H_q.
Usage: python3 experiments/round7_random_side.py  (about 3-4 minutes), output tee'd by the caller.
"""
import itertools
import math
import os
import random
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261216)
random.seed(20261216)


# ---------------------------------------------------------------- K^6 machinery
def pid(q, t, y):
    return t * q**3 + (y[0] * q + y[1]) * q + y[2]


def line_points(q, sig, bet):
    return [pid(q, t, [(bet[i] + t * sig[i]) % q for i in range(3)]) for t in range(q)]


def incidence(q, fam):
    """fam: list of (sigma, beta) 3-tuples. Returns dense point-line incidence (float64)."""
    NP = q**4
    Nm = np.zeros((NP, len(fam)))
    pts = []
    for j, (s, b) in enumerate(fam):
        p = line_points(q, s, b)
        pts.append(p)
        Nm[p, j] = 1.0
    return Nm, pts


def fam_random(q, delta):
    p = delta / q**2
    fam = []
    for s in itertools.product(range(q), repeat=3):
        for b in itertools.product(range(q), repeat=3):
            if rng.random() < p:
                fam.append((s, b))
    return fam


def fam_wenger(q):
    return [((t, t * t % q, t**3 % q), b) for t in range(q) for b in itertools.product(range(q), repeat=3)], \
           [t for t in range(q) for _ in range(q**3)]


def fam_v5(q, slopes=None):
    fam, lab = [], []
    for a in (slopes if slopes is not None else range(q)):
        for b, d, e in itertools.product(range(q), repeat=3):
            fam.append(((a, a * a % q, b), (b, d, e)))
            lab.append(a)
    return fam, lab


def fam_monsterA(q):
    # round6 host: (x, a1 x + a0, b1 x + b0, c1 x + c0), c1 = a1 + b0, c0 = 2 a0 + b1
    fam, lab = [], []
    for a1, a0, b1, b0 in itertools.product(range(q), repeat=4):
        fam.append(((a1, b1, (a1 + b0) % q), (a0, b0, (2 * a0 + b1) % q)))
        lab.append(a1)
    return fam, lab


def fam_fq3(q):
    # E = F_q[x]/(irreducible cubic), gamma = x ; lines sigma = a, beta = gamma a + s*1
    for c0 in range(1, q):
        for c1 in range(q):
            if all((t**3 + c1 * t + c0) % q for t in range(q)):
                break
        else:
            continue
        break
    # x^3 = -c1 x - c0
    def mulx(a):
        a0, a1, a2 = a
        return ((-c0 * a2) % q, (a0 - c1 * a2) % q, a1 % q)
    fam = []
    for a in itertools.product(range(q), repeat=3):
        ga = mulx(a)
        for s in range(q):
            fam.append((a, ((ga[0] + s) % q, ga[1], ga[2])))
    return fam


def weak_sidon(q):
    best = []
    for _ in range(300):
        order = list(range(q)); random.shuffle(order)
        A = []
        for a in order:
            ok = True
            for x, y, z in itertools.permutations(A, 3):
                if len({a, x, y, z}) == 4 and (a + x - y - z) % q == 0:
                    ok = False; break
            if ok:
                A.append(a)
        if len(A) > len(best):
            best = A
    return sorted(best)


def stats_uncoloured(q, fam):
    Nm, pts = incidence(q, fam)
    M = len(fam)
    A = Nm @ Nm.T
    d = np.diag(A).copy()
    np.fill_diagonal(A, 0.0)
    A2 = A @ A
    trA4 = float((A2 * A2).sum())
    trA3 = float((A2 * A).sum())
    Nx = (q - 1) * d
    Back = 2 * (Nx**2).sum() - Nx.sum()
    Coll = q * (q - 1) * (q - 2) * (q - 3) * M
    Delta = (trA3 - M * q * (q - 1) * (q - 2)) / 6
    Tri = 24 * (q - 2) * Delta
    Q4 = trA4 - Back - Coll - Tri
    # variance form
    W = A2 - (q - 2) * A
    np.fill_diagonal(W, 0.0)
    SW = W.sum()
    Npairs = q**4 * (q**4 - 1)
    mu = SW / Npairs
    off = ~np.eye(q**4, dtype=bool)
    varW = float(((W - mu)**2)[off].sum())
    Q4var = SW**2 / Npairs + (varW - SW) - 12 * (q - 2) * Delta
    # multilinear decomposition pieces
    alpha = M / q**6
    P4 = (q - 1)**4 + (q - 1)
    main = P4 * alpha**4 * q**12
    nt = d - M / q**3
    Vtot = float((nt**2).sum())
    Vterm = 4 * (q - 1) * (q * q - 3 * q + 3) * alpha**2 * q**3 * Vtot
    Csum = 0.0
    for p in pts:
        v = nt[p]
        Csum += v.sum()**2 - (v**2).sum()
    Cterm = 4 * alpha * (q * q - 3 * q + 3) * Csum
    Hcirc = Q4 - main - Vterm - Cterm
    return dict(M=M, trA4=trA4, Back=Back, Coll=Coll, Tri=Tri, Delta=Delta, Q4=Q4, Q4var=Q4var,
                main=main, Vterm=Vterm, Cterm=Cterm, Hcirc=Hcirc, SW=SW, varW=varW, mainW=SW**2 / Npairs,
                lam1=float(np.linalg.eigvalsh(A)[-1]) if q <= 5 else None, A=A, d=d, Nm=Nm, pts=pts)


def brute_quads(q, fam, colours=None):
    """Ordered quadrilaterals (L1,L2,L3,L4); with colours returns counts by colour word (tuple)."""
    Nm, pts = incidence(q, fam)
    M = len(fam)
    common = (Nm.T @ Nm)
    ip = -np.ones((M, M), dtype=int)
    for i in range(M):
        for j in range(M):
            if i != j and common[i, j] > 0.5:
                ip[i, j] = int(np.argmax(Nm[:, i] * Nm[:, j]))
    from collections import Counter
    out = Counter()
    for L1 in range(M):
        for L3 in range(M):
            if L1 == L3:
                continue
            Ms = [m for m in range(M) if m not in (L1, L3) and ip[L1, m] >= 0 and ip[L3, m] >= 0 and ip[L1, m] != ip[L3, m]]
            for L2 in Ms:
                for L4 in Ms:
                    if L2 == L4 or ip[L1, L2] == ip[L1, L4] or ip[L3, L2] == ip[L3, L4]:
                        continue
                    key = 'all' if colours is None else (colours[L1], colours[L2], colours[L3], colours[L4])
                    out[key] += 1
    return out


def fourier_bias(q, fam, weights=None):
    """max_{xi generic}|hat f|/|f|_1 and max over large spectrum {(t b, b): b != 0}."""
    f = np.zeros((q,) * 6)
    for j, (s, b) in enumerate(fam):
        f[s + b] += 1.0 if weights is None else weights[j]
    tot = f.sum()
    F = np.abs(np.fft.fftn(f))
    large = np.zeros((q,) * 6, dtype=bool)
    for b in itertools.product(range(q), repeat=3):
        if b == (0, 0, 0):
            continue
        for t in range(q):
            a = tuple((t * x) % q for x in b)
            large[a + b] = True
    gen = ~large
    gen[(0,) * 6] = False
    return F[gen].max() / tot, F[large].max() / tot


def coloured_counts(q, fam, col):
    Nm, pts = incidence(q, fam)
    R = Nm[:, np.array(col) == 1]
    B = Nm[:, np.array(col) == 2]
    AR = R @ R.T; np.fill_diagonal(AR, 0)
    AB = B @ B.T; np.fill_diagonal(AB, 0)
    F = AR @ AB
    Nalt = float((F * F.T).sum())
    WR = AR @ AR - (q - 2) * AR; np.fill_diagonal(WR, 0)
    WB = AB @ AB - (q - 2) * AB; np.fill_diagonal(WB, 0)
    Npair = float((WR * WB).sum())
    dR = R.sum(1); dB = B.sum(1)
    IRB = float((dR * dB).sum())
    NP = q**4 * (q**4 - 1)
    main_alt = F.sum()**2 / NP
    main_pair = WR.sum() * WB.sum() / NP
    return dict(Nalt=Nalt, Npair=Npair, IRB=IRB, main_alt=main_alt, main_pair=main_pair,
                FRvar=float(((F - F.sum() / NP)**2).sum()), SF=float(F.sum()))


# ---------------------------------------------------------------- Part A
def partA():
    print("=" * 100)
    print("PART A: K^6 random side")
    # A0 spectrum
    for q in (5, 7):
        vals = {}
        for a in itertools.product(range(q), repeat=3):
            for b in itertools.product(range(q), repeat=3):
                lam = 0
                for t in range(q):
                    if all((a[i] - t * b[i]) % q == 0 for i in range(3)):
                        lam += q**3
                    lam -= 1
                cls = 'zero' if a == b == (0, 0, 0) else ('a=tb,b!=0' if any(b) and any(all((a[i] - t * b[i]) % q == 0 for i in range(3)) for t in range(q)) else 'other')
                vals.setdefault(cls, set()).add(lam)
        print(f"A0 q={q}: eigenvalue classes {{class: values}} = {vals};  predicted zero:{q**4-q}, a=tb:{q**3-q}, other:{-q}")
    # A1 brute-force check of the identity (q=5)
    q = 5
    for delta in (0.25, 0.4):
        fam = fam_random(q, delta)
        st = stats_uncoloured(q, fam)
        bf = brute_quads(q, fam)['all']
        print(f"A1 q=5 random |S|={st['M']}: brute ordered quads={bf}, trA4-Back-Coll-Tri={st['Q4']:.0f}, variance form={st['Q4var']:.0f}")
    # A2 per-pattern decomposition with H from slice matrices (q=5)
    fam = fam_random(q, 0.4)
    st = stats_uncoloured(q, fam)
    M = st['M']; alpha = M / q**6
    f = np.zeros((q,) * 6)
    for (s, b) in fam:
        f[s + b] = 1
    f = f.reshape(q**3, q**3)  # rows sigma, cols beta
    sig = np.array(list(itertools.product(range(q), repeat=3)))
    def G(t, u):
        # G_{t,u}(y,z) = 1_S(P) with E_t P = y, E_u P = z  =>  sigma = (z-y)/(u-t), beta = y - t sigma
        inv = pow((u - t) % q, q - 2, q)
        Y = sig[:, None, :]; Z = sig[None, :, :]
        s = ((Z - Y) * inv) % q
        b = (Y - t * s) % q
        si = (s[..., 0] * q + s[..., 1]) * q + s[..., 2]
        bi = (b[..., 0] * q + b[..., 1]) * q + b[..., 2]
        return f[si, bi] - alpha
    Gs = {(t, u): G(t, u) for t in range(q) for u in range(q) if t != u}
    H = 0.0
    for tau in itertools.product(range(q), repeat=4):
        if any(tau[i] == tau[(i + 1) % 4] for i in range(4)):
            continue
        H += np.trace(Gs[(tau[0], tau[1])] @ Gs[(tau[1], tau[2])] @ Gs[(tau[2], tau[3])] @ Gs[(tau[3], tau[0])])
    lhs = st['trA4']
    rhs = st['main'] + st['Vterm'] + st['Cterm'] + H
    print(f"A2 q=5 |S|={M}: tr A^4={lhs:.1f}  main+V+C+H={rhs:.1f}  (H from slice matrices={H:.1f}; Back+Coll+Tri={st['Back']+st['Coll']+st['Tri']:.1f})")
    # A3 table
    print("A3 decomposition (ordered quadrilaterals); delta=|S|/q^4; all quantities / q^8")
    hdr = f"{'family':<18}{'q':>3}{'delta':>7}{'Q4':>9}{'main':>9}{'V':>8}{'C':>9}{'Hcirc':>9}{'Back':>8}{'Coll':>8}{'Tri':>8}{'exVar':>9}{'genFour':>9}{'lrgFour':>9}"
    print(hdr)
    for q in (5, 7):
        fams = [('random d=.5', fam_random(q, 0.5)), ('random d=.2', fam_random(q, 0.2)),
                ('Wenger', fam_wenger(q)[0]), ('v5', fam_v5(q)[0]), ('MonsterA', fam_monsterA(q)[0]),
                ('F_{q^3}', fam_fq3(q))]
        A = weak_sidon(q)
        fams.append((f'v5 Sidon|A|={len(A)}', fam_v5(q, A)[0]))
        for name, fam in fams:
            st = stats_uncoloured(q, fam)
            g, l = fourier_bias(q, fam)
            s8 = q**8
            print(f"{name:<18}{q:>3}{st['M']/q**4:>7.3f}{st['Q4']/s8:>9.4f}{st['main']/s8:>9.4f}{st['Vterm']/s8:>8.4f}{st['Cterm']/s8:>9.4f}{st['Hcirc']/s8:>9.4f}"
                  f"{st['Back']/s8:>8.4f}{st['Coll']/s8:>8.4f}{st['Tri']/s8:>8.4f}{(st['varW']-st['SW'])/s8:>9.4f}{g:>9.4f}{l:>9.4f}")
    # A4 coloured
    print("A4 coloured counts: brute-force check (q=5, random family, random colours)")
    q = 5
    fam = fam_random(q, 0.35)
    col = [int(rng.integers(0, 3)) for _ in fam]
    cc = coloured_counts(q, fam, col)
    bf = brute_quads(q, fam, col)
    alt = sum(v for k, v in bf.items() if k == (1, 2, 1, 2))
    pair = sum(v for k, v in bf.items() if k == (1, 1, 2, 2))
    print(f"   |S|={len(fam)}  N_alt: matrix={cc['Nalt']:.0f} brute(R,B,R,B)={alt};  N_pair: matrix={cc['Npair']:.0f} brute(R,R,B,B)={pair}")
    print("A4 colourings; ratios N/main; Fourier biases (generic, large spectrum) of red class")
    print(f"{'colouring':<26}{'q':>3}{'I_RB/q^6':>10}{'N_alt/main':>12}{'N_pair/main':>12}{'genFourR':>10}{'lrgFourR':>10}{'genFourB':>10}")
    for q in (5, 7):
        m = (q + 1) // 4
        famM, labM = fam_monsterA(q)
        famV, labV = fam_v5(q)
        famW, labW = fam_wenger(q)
        TR = set(rng.choice(q, size=q // 2, replace=False).tolist())
        cases = [('A1 MonsterA lin', famM, [1 if x < m else (2 if x < 2 * m else 0) for x in labM]),
                 ('A2 v5 slope', famV, [1 if x < m else (2 if x < 2 * m else 0) for x in labV]),
                 ('A3 Wenger interval', famW, [1 if x < (q - 1) // 2 else (2 if x < q - 1 else 0) for x in labW]),
                 ('A3r Wenger random dirs', famW, [1 if x in TR else 2 for x in labW])]
        famR = fam_random(q, 0.5)
        cases.append(('random S, random col', famR, [int(rng.integers(1, 3)) for _ in famR]))
        for name, fam, col in cases:
            cc = coloured_counts(q, fam, col)
            wR = [1.0 if c == 1 else 0.0 for c in col]
            wB = [1.0 if c == 2 else 0.0 for c in col]
            gR, lR = fourier_bias(q, fam, wR)
            gB, _ = fourier_bias(q, fam, wB)
            print(f"{name:<26}{q:>3}{cc['IRB']/q**6:>10.4f}{cc['Nalt']/max(cc['main_alt'],1e-9):>12.4f}{cc['Npair']/max(cc['main_pair'],1e-9):>12.4f}{gR:>10.4f}{lR:>10.4f}{gB:>10.4f}")


def partA5():
    # A3q (pair-free, T_R = quadratic residues, T_B = non-residues): R = gamma(T_R) x K^3 have hat 1_R(a,b) = [b=0] q^3 sum_{t in T_R} e(a.gamma(t)),
    # so their K^6 Fourier bias equals max_{a != 0} |sum_{t in T_R} e(a.gamma(t))| / |T_R| (gamma = moment curve).
    # For q<=7 any <=3 directions are affinely dependent, so the bias is trivially 1 there.
    out = []
    for q in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        QR = np.array(sorted({t * t % q for t in range(1, q)}))
        NR = np.setdiff1d(np.arange(1, q), QR)
        res = []
        for T in (QR, NR):
            g = np.stack([T, T * T % q, T**3 % q], 1)
            best = 0.0
            for a1 in range(q):
                A = np.array([(a1, a2, a3) for a2 in range(q) for a3 in range(q) if (a1, a2, a3) != (0, 0, 0)])
                ph = (A @ g.T) % q
                best = max(best, np.abs(np.exp(2j * np.pi * ph / q).sum(1)).max())
            res.append(best / len(T))
        out.append(f"q={q}: R={res[0]:.3f} B={res[1]:.3f} (q^-1/2={1/math.sqrt(q):.3f})")
    print("A5 A3q (Wenger, red = directions t in QR, blue = t in non-residues) K^6 Fourier bias of colour classes: " + "; ".join(out))
    for q in (7, 11, 13):
        g = [(t, t * t % q, t**3 % q) for t in range(q)]
        S3 = {tuple((a[i] - b[i] + c[i]) % q for i in range(3)) for a, b, c in itertools.product(g, repeat=3)}
        print(f"A5 q={q}: |gamma-gamma+gamma|/q^3={len(S3)/q**3:.3f}, so |S-S+S|/|S| for the Wenger host is {len(S3)*q**3/q**4:.2f} = {len(S3)/q**3:.3f} q^2")


# ---------------------------------------------------------------- Part B
def v5_line_pts(q, a, b, d, e):
    return [(x, (a * x + b) % q, (a * a * x + d) % q, (b * x + e) % q) for x in range(q)]


def partB():
    print("=" * 100)
    print("PART B: v5 host")
    # B1: enumerate quadrilaterals by the v5 parametrisation and test the parabola statement.
    # The host is invariant under a group acting simply transitively on points, so the per-point count
    # q(q-1)^2(q-3) is checked on a sample of base points X.
    for q in (5, 7):
        inv = lambda z: pow(z % q, q - 2, q)
        def through(P, s):
            x0, y0, z0, w0 = P
            b = (y0 - s * x0) % q; d = (z0 - s * s * x0) % q; e = (w0 - b * x0) % q
            return (s, b, d, e)
        allX = list(itertools.product(range(q), repeat=4))
        sample = allX if q == 5 else random.sample(allX, 40)
        per = set(); bad = 0; badk = 0
        for X in sample:
            u = X[0]; cnt = 0
            for t in range(1, q):
                for l in range(1, q):
                    if l == t or (2 * l - t) % q == 0:
                        continue
                    lp = (t - l) % q
                    for a in range(q):
                        for k in range(1, q):
                            c = (a + k) % q
                            ap = (a + k * (t - 2 * l) * inv(t)) % q
                            cp = (ap + k) % q
                            L1 = through(X, a); L4 = through(X, ap)
                            Y = v5_line_pts(q, *L1)[(u + l) % q]
                            Yp = v5_line_pts(q, *L4)[(u + lp) % q]
                            L2 = through(Y, c); L3 = through(Yp, cp)
                            if len(set(v5_line_pts(q, *L2)) & set(v5_line_pts(q, *L3))) != 1:
                                bad += 1; continue
                            cnt += 1
                            xs = [L1[0], L2[0], L3[0], L4[0]]; bs = [L1[1], L2[1], L3[1], L4[1]]
                            dd1 = (bs[1] - bs[0]) * inv(xs[1] - xs[0]); dd2 = (bs[2] - bs[1]) * inv(xs[2] - xs[1])
                            al = ((dd2 - dd1) * inv(xs[2] - xs[0])) % q
                            be = (dd1 - al * (xs[0] + xs[1])) % q
                            ga = (bs[0] - al * xs[0] ** 2 - be * xs[0]) % q
                            on = (bs[3] - al * xs[3] ** 2 - be * xs[3] - ga) % q == 0
                            if al == 0 or not on or (xs[0] + xs[2] - xs[1] - xs[3]) % q:
                                badk += 1
            per.add(cnt)
        print(f"B1 q={q}: base points={len(sample)}, ordered quadrilaterals per base point={sorted(per)} "
              f"(predicted q(q-1)^2(q-3)={q*(q-1)**2*(q-3)}), non-closing={bad}, failing parabola/additivity={badk}")
    # B2: sheet graph = Cayley graph check (exhaustive on several sheets)
    for q in (7, 11, 13):
        inv3 = pow(3, q - 2, q)
        mism = 0; pairs = 0
        for _ in range(3):
            al = random.randrange(1, q); be = random.randrange(q); ga = random.randrange(q); ka = random.randrange(q)
            L = {}
            for x in range(q):
                for s in range(q):
                    a = x; b = (al * x * x + be * x + ga) % q
                    d = (al * s + al * x**3 + be * x * x) % q
                    e = (ka + al * al * s + al * al * x**3 + 2 * al * be * x * x + be * be * x) % q
                    L[(x, (s - x**3 * inv3) % q)] = set(v5_line_pts(q, a, b, d, e))
            keys = list(L)
            for i in range(len(keys)):
                for j in range(i + 1, len(keys)):
                    (x, t), (y, t2) = keys[i], keys[j]
                    if x == y:
                        continue
                    pairs += 1
                    meet = len(L[keys[i]] & L[keys[j]]) == 1
                    pred = (t2 - t + (y - x)**3 * inv3) % q == 0
                    mism += meet != pred
        print(f"B2 q={q}: sheet pairs tested={pairs}, adjacency != Cayley(C) prediction: {mism}")
    # B3 Weil constant
    out = []
    for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101):
        inv3 = pow(3, q - 2, q)
        u = np.arange(1, q)
        cs = (-(u**3) * inv3) % q
        X1, X2 = np.meshgrid(np.arange(q), np.arange(q), indexing='ij')
        ph = (X1[..., None] * u[None, None, :] + X2[..., None] * cs[None, None, :]) % q
        S = np.abs(np.exp(2j * np.pi * ph / q).sum(-1))
        S[0, 0] = 0
        out.append(f"{q}:{S.max()/(2*math.sqrt(q)+1):.3f}")
    print("B3 M(q)/(2 sqrt q + 1): " + " ".join(out))
    # B4 the inequalities of Theorem 5.3 on random colourings of H_q:
    #   T_a := #{(v,b): v,v+a in R, v+b,v+a+b in B, b in C}  >=  nu |F_a||H_a| - M sqrt(|F_a||H_a|)   (each a in C)
    #   sum_{a in C} r_R(a) r_B(a)  >=  (q-1) q^-4 |R|^2|B|^2 - M |R||B|
    # with the exact M(q); also N_pair = sum_a T_a against the dense-model value nu^2 sum_{a in K^2} r_R r_B.
    for q in (11, 13, 17):
        inv3 = pow(3, q - 2, q)
        C = [(u, (-(u**3) * inv3) % q) for u in range(1, q)]
        X1, X2 = np.meshgrid(np.arange(q), np.arange(q), indexing='ij')
        ph = (X1[..., None] * np.array([c[0] for c in C])[None, None, :] + X2[..., None] * np.array([c[1] for c in C])[None, None, :]) % q
        Sx = np.abs(np.exp(2j * np.pi * ph / q).sum(-1)); Sx[0, 0] = 0; M = Sx.max()
        nu = (q - 1) / q**2
        for dens in (0.15, 0.3):
            col = rng.choice(3, size=(q, q), p=[1 - 2 * dens, dens, dens])
            Rm = (col == 1).astype(float); Bm = (col == 2).astype(float)
            sh = lambda Z, u, s: np.roll(np.roll(Z, -u, 0), -s, 1)
            Np = 0; minslack = 1e18; sumP = 0
            for (u1, s1) in C:
                Fa = Rm * sh(Rm, u1, s1); Ha = Bm * sh(Bm, u1, s1)
                Ta = sum((Fa * sh(Ha, u2, s2)).sum() for (u2, s2) in C)
                X = Fa.sum() * Ha.sum()
                minslack = min(minslack, Ta - (nu * X - M * math.sqrt(X)))
                Np += Ta; sumP += X
            nR, nB = Rm.sum(), Bm.sum()
            lowP = (q - 1) * nR**2 * nB**2 / q**4 - M * nR * nB
            FR = np.abs(np.fft.fft2(Rm))**2; FB = np.abs(np.fft.fft2(Bm))**2
            dense = (FR * FB).sum() / q**2
            print(f"B4 q={q} dens={dens}: N_pair={Np:.0f} (dense model nu^2*sum r_R r_B={nu**2*dense:.1f}); "
                  f"min_a [T_a - (nu X_a - M sqrt X_a)]={minslack:.1f} (>=0 required); "
                  f"sum_C r_R r_B={sumP:.0f} >= bound {lowP:.0f}")
    # B5 local search
    binp = "/tmp/round7_hq_search"
    subprocess.run(["g++", "-O2", "-std=c++17", "-o", binp, os.path.join(HERE, "round7_hq_search.cpp")], check=True)
    for q, secs in ((7, 5), (11, 8), (13, 10), (17, 14), (19, 16), (23, 20)):
        for forb in ("pair", "22"):
            r = subprocess.run([binp, str(q), forb, str(secs), "1"], capture_output=True, text=True, check=True)
            print("B5 " + r.stdout.strip())


if __name__ == "__main__":
    which = sys.argv[1:] or ["A", "B"]
    if "A" in which:
        partA()
        partA5()
    if "A5" in which:
        partA5()
    if "B" in which:
        partB()
