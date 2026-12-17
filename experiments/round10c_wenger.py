"""round10c referee checks for round8 Lemma 2.1 and round9a (Theorem 3.2 chain, Lemma 2.2 spectrum).

All code from scratch.  Usage: python3 round10c_wenger.py
"""
import itertools
import math
import random
import sys
import time
from collections import defaultdict

import numpy as np

from round10c_common import GF, wenger_family, falpha_family, mixed_path_counts, greedy_22free, count_22, Family

out = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    sys.stdout.flush()
    out.append(s)


def quads_index(quads):
    by = defaultdict(list)
    for Qd in quads:
        for l in Qd:
            by[l].append(Qd)
    return by


# ---------------------------------------------------------------- item 1: Lemma 2.1
def lemma21_test(fam, label, rng, trials):
    t0 = time.time()
    tri = fam.count_triangles()
    quads = fam.all_quadrilaterals()
    qi = quads_index(quads)
    log(f"[L2.1] {label}: lines={len(fam.lines)} triangles={tri} quadrilaterals={len(quads)}")
    worst = 0
    viol = 0
    for tr in range(trials):
        p_red = rng.choice([0.5, 0.2, 0.8])
        red, blue = greedy_22free(fam, qi, rng, p_red=p_red)
        assert count_22(quads, red, blue) == 0
        cnt = mixed_path_counts(fam, red, blue)
        m = max(cnt.values()) if cnt else 0
        worst = max(worst, m)
        if m > 1:
            viol += 1
        # also the counting identity (k-1)^2 I_RB = number of mixed 2-paths
        I = sum(sum(1 for l in ls if l in red) * sum(1 for l in ls if l in blue) for ls in fam.pt_lines.values())
        k = len(fam.lines[0])
        assert sum(cnt.values()) == (k - 1) ** 2 * I
    log(f"[L2.1] {label}: {trials} greedy 2+2-free colourings: max mixed 2-paths per pair = {worst}, violations = {viol}  ({time.time()-t0:.1f}s)")
    # contrapositive on random (not 2+2-free) colourings: every pair with >=2 mixed paths yields a genuine 2+2 quad
    bad = 0
    checked = 0
    for tr in range(3):
        red, blue = set(), set()
        for l in range(len(fam.lines)):
            u = rng.random()
            if u < 0.3:
                red.add(l)
            elif u < 0.6:
                blue.add(l)
        # list mixed paths explicitly
        paths = defaultdict(list)
        for Y, ls in fam.pt_lines.items():
            for r in ls:
                if r not in red:
                    continue
                for b in ls:
                    if b not in blue:
                        continue
                    for X in fam.lines[r]:
                        if X == Y:
                            continue
                        for Z in fam.lines[b]:
                            if Z == Y:
                                continue
                            key = (X, Z) if X < Z else (Z, X)
                            paths[key].append((X, Y, Z, r, b))
        for key, ps in paths.items():
            for (X, Y, Z, r, b), (X2, Y2, Z2, r2, b2) in itertools.combinations(ps, 2):
                checked += 1
                # orient second path from X to Z
                if X2 == X:
                    l3, l4 = b2, r2  # Z - Y2 via b2, Y2 - X via r2
                    seq_lines = (r, b, b2, r2)
                else:
                    seq_lines = (r, b, r2, b2)
                    # X2 == Z: path Z -r2- Y2 -b2- X
                Lc = seq_lines
                Pc = (Y, Z, Y2, X)
                ok = fam.is_quadrilateral(Lc, Pc)
                nr = sum(1 for l in Lc if l in red)
                if not ok or nr != 2:
                    bad += 1
    log(f"[L2.1] {label}: contrapositive: {checked} pairs of mixed 2-paths with common endpoints, non-genuine-2+2 = {bad}")


def wenger_N2(F):
    fam, params = wenger_family(F)
    q = F.q
    # W(X,Z) via common neighbours
    nb = [set() for _ in range(fam.npoints)]
    for l in fam.lines:
        for P in l:
            nb[P].update(l)
    for P in range(fam.npoints):
        nb[P].discard(P)
    N2 = 0
    for X in range(fam.npoints):
        for Z in range(X + 1, fam.npoints):
            if Z in nb[X]:
                continue
            if nb[X] & nb[Z]:
                N2 += 1
    pred = q ** 3 * (q + 1) * (q - 1) ** 2 // 2
    log(f"[N2] q={q}: N2 = {N2}, formula q^3(q+1)(q-1)^2/2 = {pred}, match={N2 == pred}")


# ---------------------------------------------------------------- item 2: Lemma 2.1/2.2 of round9a
def cayley_check(F):
    q = F.q
    A, M = F.add, F.mul
    fam, params = wenger_family(F)
    idx = {p: i for i, p in enumerate(params)}
    Q = set()
    for al in range(1, q):
        for be in range(q):
            Q.add((al, be, F.div(M[be][be], al)))
    assert len(Q) == q * (q - 1)
    if q <= 7:
        mism = 0
        for i, j in itertools.combinations(range(len(params)), 2):
            d = tuple(F.sub(params[i][k], params[j][k]) for k in range(3))
            meet = fam.meet(i, j) is not None
            if meet != (d in Q):
                mism += 1
        log(f"[9a L2.1] q={q}: intersect <=> difference in Q : mismatches = {mism}")
    # Fourier transform of 1_Q vs Lemma 2.2 formula
    G = sum(F.psi(M[x][x]) for x in range(q))
    worst = 0.0
    maxabs = 0.0
    four = F.elem(4)
    for x1 in range(q):
        for x2 in range(q):
            for x3 in range(q):
                val = 0
                for (al, be, ga) in Q:
                    val += F.psi(A[A[M[x1][al]][M[x2][be]]][M[x3][ga]])
                if (x1, x2, x3) == (0, 0, 0):
                    pred = q * (q - 1)
                elif x3 == 0 and x2 == 0:
                    pred = -q
                elif x3 == 0:
                    pred = 0
                else:
                    lam = F.sub(x1, F.div(M[x2][x2], M[four][x3]))
                    pred = 0 if lam == 0 else F.eta(M[x3][lam]) * G * G
                worst = max(worst, abs(val - pred))
                if (x1, x2, x3) != (0, 0, 0):
                    maxabs = max(maxabs, abs(val))
    log(f"[9a L2.2] q={q}: max |hat1_Q - formula| = {worst:.2e}; max nontrivial |hat1_Q| = {maxabs:.4f} (q={q})")


def thm32_chain(F, rng, theta_list, seeds):
    """Build 2+2-free colourings with rich points (line-star / fibre-star seeds + greedy), verify
    every inequality in the proof of Theorem 3.2 / Lemma 3.1 with S = S_eps, eps = theta/q."""
    q = F.q
    fam, params = wenger_family(F)
    A, M = F.add, F.mul
    t0 = time.time()
    quads = fam.all_quadrilaterals()
    qi = quads_index(quads)
    idx = {p: i for i, p in enumerate(params)}
    log(f"[9a T3.2] q={q}: quadrilaterals={len(quads)} ({time.time()-t0:.1f}s)")
    Qset = set()
    for al in range(1, q):
        for be in range(q):
            Qset.add((al, be, F.div(M[be][be], al)))
    for seed in range(seeds):
        # preset: line-star on L0 = W(0,0,0) (alternate by slope parity) or fibre-star at (0,0,w)
        preset = {}
        kind = seed % 3
        if kind == 0:
            L0 = idx[(0, 0, 0)]
            for P in fam.lines[L0]:
                ls = [l for l in fam.pt_lines[P] if l != L0]
                for j, l in enumerate(sorted(ls, key=lambda l: params[l][0])):
                    preset[l] = 'R' if j % 2 == 0 else 'B'
        elif kind == 1:
            for w in range(q):
                P = (0 * q + 0) * q + w
                ls = sorted(fam.pt_lines[P], key=lambda l: params[l][0])
                for j, l in enumerate(ls):
                    preset[l] = 'R' if j % 2 == 0 else 'B'
        red, blue = greedy_22free(fam, qi, rng, preset=preset)
        assert count_22(quads, red, blue) == 0
        dR = [sum(1 for l in fam.pt_lines[X] if l in red) for X in range(fam.npoints)]
        dB = [sum(1 for l in fam.pt_lines[X] if l in blue) for X in range(fam.npoints)]
        for theta in theta_list:
            eps = theta / q
            S = [X for X in range(fam.npoints) if min(dR[X], dB[X]) >= theta]
            Sset = set(S)
            nS = len(S)
            if nS == 0:
                continue
            fR = {l: len(Sset.intersection(fam.lines[l])) for l in red}
            fB = {l: len(Sset.intersection(fam.lines[l])) for l in blue}
            FR, FB = sum(fR.values()), sum(fB.values())
            nR2 = sum(v * v for v in fR.values())
            nB2 = sum(v * v for v in fB.values())
            Lam = nR2 + nB2
            # Lemma 3.1 quantities
            nR = {Y: sum(len(Sset.intersection(fam.lines[l])) - 1 for l in fam.pt_lines[Y] if l in red) for Y in S}
            lhs31 = sum(v * (v - 1) for v in fR.values())
            ok31a = lhs31 == sum(nR.values())
            ok31b = sum(nR.values()) <= nS * q * q / (eps * (q - 1)) + 1e-9
            ok31c = sum(nR[Y] * dB[Y] * (q - 1) for Y in S) <= nS * q ** 3
            okLam = Lam <= q * nS * (1 + 2 * q / (eps * (q - 1))) + 1e-9
            # T directly, split by position of Y
            Ta = Tb = Tc = Tbc = 0
            pairs_a = defaultdict(int)
            for l in red:
                if fR[l] == 0:
                    continue
                for m in blue:
                    if fB[m] == 0:
                        continue
                    Y = fam.meet(l, m)
                    if Y is None:
                        continue
                    for X in fam.lines[l]:
                        if X not in Sset:
                            continue
                        for Z in fam.lines[m]:
                            if Z not in Sset:
                                continue
                            if X != Y and Z != Y:
                                Ta += 1
                                key = (X, Z) if X < Z else (Z, X)
                                pairs_a[key] += 1
                            elif X == Y and Z == Y:
                                Tbc += 1
                            elif X == Y:
                                Tb += 1
                            else:
                                Tc += 1
            T = Ta + Tb + Tc + Tbc
            # spectral identity: T = sum f_R(l) f_B(m) 1_Q(l-m)
            T2 = 0
            for l, a in fR.items():
                if a == 0:
                    continue
                for m, b in fB.items():
                    if b == 0:
                        continue
                    d = tuple(F.sub(params[l][k], params[m][k]) for k in range(3))
                    if d in Qset:
                        T2 += a * b
            lower = (q - 1) / q ** 2 * FR * FB - q * math.sqrt(nR2 * nB2)
            lower2 = eps ** 2 * (q - 1) * nS ** 2 - q / 2 * Lam
            upper = nS * nS / 2 + q * Lam
            okA = Ta <= nS * (nS - 1) / 2 and max(pairs_a.values(), default=0) <= 1
            okB = Tb + Tbc <= q * nB2 and Tc + Tbc <= q * nR2
            log(f"  seed={seed} kind={kind} theta={theta} |S|={nS} |R|={len(red)} |B|={len(blue)} T={T} (T==spectral form: {T == T2}) "
                f"lowerSpec={lower:.1f} lower(3.2)={lower2:.1f} upper={upper:.1f} | (a)={Ta}<=C(|S|,2) {okA}; (b),(c) ok {okB}; "
                f"L3.1 identity {ok31a}, bound {ok31b}, triple-count {ok31c}, Lambda {okLam}; chain lower<=T<=upper: {lower <= T + 1e-9 <= upper + 1e-9}")


def main():
    rng = random.Random(20261217)
    log("=== round10c: item 1 (round8 Lemma 2.1) ===")
    for q in (3, 5):
        F = GF(q)
        fam, _ = wenger_family(F)
        lemma21_test(fam, f"Wenger q={q}", rng, trials=20 if q == 3 else 8)
    # F_alpha with random alpha, q=3 (and q=5 small trials)
    for q in (3,):
        F = GF(q)
        alpha = {(a, b, e): rng.randrange(q) for a in range(q) for b in range(q) for e in range(q)}
        fam, _ = falpha_family(F, alpha)
        lemma21_test(fam, f"F_alpha random q={q}", rng, trials=6)
    # negative control: family WITH triangles (all lines of AG(2,3) embedded) -> lemma's conclusion can fail
    F = GF(3)
    pts = {(x, y): i for i, (x, y) in enumerate(itertools.product(range(3), repeat=2))}
    lines = []
    for a in range(3):
        for b in range(3):
            lines.append(tuple(pts[(x, (a * x + b) % 3)] for x in range(3)))
    for c in range(3):
        lines.append(tuple(pts[(c, y)] for y in range(3)))
    fam = Family(lines, 9)
    tri = fam.count_triangles()
    quads = fam.all_quadrilaterals()
    qi = quads_index(quads)
    worst = 0
    for t in range(200):
        red, blue = greedy_22free(fam, qi, rng)
        cnt = mixed_path_counts(fam, red, blue)
        worst = max(worst, max(cnt.values(), default=0))
    log(f"[L2.1 neg. control] AG(2,3) (triangles={tri}): max mixed paths per pair in 2+2-free colourings = {worst} (lemma needs triangle-free)")
    for q in (3, 5, 7):
        wenger_N2(GF(q))

    log("=== round10c: item 2 (round9a) ===")
    for q in (3, 5, 7, 9, 11, 13):
        cayley_check(GF(q))
    for q, thetas, seeds in ((5, (1, 2), 6), (7, (1, 2, 3), 6)):
        thm32_chain(GF(q), rng, thetas, seeds)
    return out


if __name__ == '__main__':
    main()
    with open(sys.argv[1] if len(sys.argv) > 1 else '/dev/null', 'w') as f:
        f.write('\n'.join(out) + '\n')
