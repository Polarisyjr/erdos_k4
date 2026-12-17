#!/usr/bin/env python3
"""Behrend-type probe for Conlon's Conjecture 1 (quadrilateral-free lines in F_p^4).

Sections (all exact, prime p only):
  A. class-2 group hosts W_f: lines sigma=(m, f(m), b), beta=(b, z, w).
     The label variety Z_f (4-tuples of slopes m carrying a quadrilateral in full fibres)
     is computed from the Heisenberg holonomy criterion and cross-checked against
     brute-force quadrilateral counts of actual lines (C++ core).
     For each f: |Z|/|C|, whether Z lies on the alternating hyperplane m1-m2+m3-m4=0,
     the largest fraction of a genus-1 hyperplane V_c contained in Z, and the exact
     largest quadrilateral-free label set compared with Sidon / 3-AP-free sets.
  B. W_q host (f=m^2): full fibres over a Sidon set, over a 3-AP-free (Behrend-type) set,
     and greedy quadrilateral-free subfamilies.
  C. additive hosts (affine subspaces / product boxes of parameter space F_p^6):
     greedy sizes versus q^3(1+|S-S+S|/|S|)-type bounds; dense "Behrend" product selections
     and their quadrilateral counts; numerical check of the inequality chain of Theorem 1.
Usage: python3 behrend_probe.py [--quick]   (writes to stdout)
"""
import itertools
import os
import random
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CORE = os.path.join(HERE, "behrend_c4core")
QUICK = "--quick" in sys.argv


def build_core():
    src = os.path.join(HERE, "behrend_c4core.cpp")
    if (not os.path.exists(CORE)) or os.path.getmtime(CORE) < os.path.getmtime(src):
        subprocess.check_call(["g++", "-O2", "-std=c++17", "-o", CORE, src])


def run_core(p, mode, lines):
    data = "%d %s %d\n" % (p, mode, len(lines)) + "\n".join(" ".join(str(int(v)) for v in L) for L in lines) + "\n"
    out = subprocess.run([CORE], input=data.encode(), stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    if mode == "count":
        tok = out[0].split()
        return int(tok[1]), int(tok[3])
    k = int(out[0])
    idx = [int(t) for t in out[1].split()] if k else []
    return k, idx


def inv(a, p):
    return pow(a % p, p - 2, p)


# ---------------------------------------------------------------- label variety of class-2 hosts
def nullspace_mod(M, p):
    """Nullspace basis of a small integer matrix mod p (rows x cols)."""
    M = [list(r) for r in M]
    rows, cols = len(M), len(M[0])
    piv = []
    r = 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = inv(M[r][c], p)
        M[r] = [(v * iv) % p for v in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == rows:
            break
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * cols
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-M[i][fc]) % p
        basis.append(v)
    return basis


def label_variety(p, fvals, labels):
    """Return dict: tuple(a1..a4) -> True for consecutive-distinct label 4-tuples carrying a quadrilateral.
    Direction of label a: u(a) = (1, a, f(a)) in Lie(H3 x F) (coordinates e1, e2, e4);
    quadrilateral <=> exists s with all s_i != 0, sum s_i u_i = 0 and sum_{i<j} s_i s_j omega(u_i,u_j) = 0,
    omega(u,v) = u1 v2 - u2 v1."""
    labels = list(labels)
    L = np.array(labels, dtype=np.int64)
    n = len(L)
    F = np.array([fvals[a] for a in labels], dtype=np.int64)
    I = np.indices((n, n, n, n)).reshape(4, -1)
    i1, i2, i3, i4 = I
    ok = (i1 != i2) & (i2 != i3) & (i3 != i4) & (i4 != i1)
    i1, i2, i3, i4 = i1[ok], i2[ok], i3[ok], i4[ok]
    a = [L[i1], L[i2], L[i3], L[i4]]
    fv = [F[i1], F[i2], F[i3], F[i4]]

    def det3(j, k, l):  # det of columns (1,a,f) for positions j,k,l
        return ((a[k] * fv[l] - a[l] * fv[k]) - (a[j] * fv[l] - a[l] * fv[j]) + (a[j] * fv[k] - a[k] * fv[j])) % p

    s = [det3(1, 2, 3), (-det3(0, 2, 3)) % p, det3(0, 1, 3), (-det3(0, 1, 2)) % p]
    Q = np.zeros_like(s[0])
    for x in range(4):
        for y in range(x + 1, 4):
            om = (a[y] - a[x]) % p
            Q = (Q + (s[x] * s[y]) % p * om) % p
    rank3 = (s[0] != 0) | (s[1] != 0) | (s[2] != 0) | (s[3] != 0)
    allnz = (s[0] != 0) & (s[1] != 0) & (s[2] != 0) & (s[3] != 0)
    inZ = rank3 & allnz & (Q == 0)
    Z = set()
    for t in np.nonzero(inZ)[0]:
        Z.add((int(a[0][t]), int(a[1][t]), int(a[2][t]), int(a[3][t])))
    # rank <= 2 tuples: enumerate the 2-dim (or larger) solution space projectively
    for t in np.nonzero(~rank3)[0]:
        tup = tuple(int(a[k][t]) for k in range(4))
        us = [(1, x, fvals[x]) for x in tup]
        M = [[us[k][r] for k in range(4)] for r in range(3)]
        B = nullspace_mod(M, p)
        found = False
        if len(B) == 2:
            v, w = B
            for (al, be) in [(1, 0)] + [(x, 1) for x in range(p)]:
                ss = [(al * v[k] + be * w[k]) % p for k in range(4)]
                if all(ss) and quad_form(ss, tup, p) == 0:
                    found = True
                    break
        elif len(B) > 2:
            raise RuntimeError("unexpected nullity")
        if found:
            Z.add(tup)
    ncons = int(ok.sum())
    return Z, ncons


def quad_form(ss, tup, p):
    q = 0
    for x in range(4):
        for y in range(x + 1, 4):
            q += ss[x] * ss[y] * (tup[y] - tup[x])
    return q % p


def max_free_set(p, labels, forbidden_sets, time_limit=60.0):
    """Exact maximum subset of labels containing no forbidden set (sets of distinct labels)."""
    labels = sorted(labels)
    pos = {a: i for i, a in enumerate(labels)}
    by_max = [[] for _ in labels]
    for fs in forbidden_sets:
        idx = sorted(pos[a] for a in fs)
        mask = 0
        for i in idx[:-1]:
            mask |= 1 << i
        by_max[idx[-1]].append(mask)
    for i in range(len(by_max)):
        by_max[i] = list(set(by_max[i]))
    n = len(labels)
    best = [0, 0]
    t0 = time.time()
    timed_out = [False]

    def dfs(i, cur, size):
        if time.time() - t0 > time_limit:
            timed_out[0] = True
            return
        if size + (n - i) <= best[0]:
            return
        if i == n:
            best[0], best[1] = size, cur
            return
        if all((m & cur) != m for m in by_max[i]):
            dfs(i + 1, cur | (1 << i), size + 1)
        dfs(i + 1, cur, size)

    dfs(0, 0, 0)
    chosen = [labels[i] for i in range(n) if best[1] >> i & 1]
    return best[0], chosen, timed_out[0]


def sidon_forbidden(p, weak=True):
    """weak=True: forbid 4 distinct a,b,c,d with a-b+c-d=0 (exactly the W_q label condition);
    weak=False: also forbid 2a=b+c (all consecutive-distinct solutions, i.e. Sidon sets)."""
    fs = set()
    for a, b, c, d in itertools.product(range(p), repeat=4):
        if a != b and b != c and c != d and d != a and (a - b + c - d) % p == 0:
            if weak and len({a, b, c, d}) < 4:
                continue
            fs.add(frozenset((a, b, c, d)))
    return fs


def ap3_forbidden(p):
    fs = set()
    for x in range(p):
        for d in range(1, p):
            fs.add(frozenset((x, (x + d) % p, (x + 2 * d) % p)))
    return fs


def genus1_forms(maxc=3):
    """Integer vectors c (sum 0, gcd 1, not proportional to (1,-1,1,-1), genus 1:
    no splitting into two nonempty zero-sum parts), up to sign."""
    out = []
    seen = set()
    for c in itertools.product(range(-maxc, maxc + 1), repeat=4):
        if sum(c) != 0 or all(x == 0 for x in c):
            continue
        g = 0
        for x in c:
            g = np.gcd(g, abs(x))
        if g != 1:
            continue
        key = max(c, tuple(-x for x in c))
        if key in seen:
            continue
        seen.add(key)
        genus2 = False
        for r in range(1, 4):
            for sub in itertools.combinations(range(4), r):
                if sum(c[i] for i in sub) == 0 and len(sub) < 4:
                    rest = [i for i in range(4) if i not in sub]
                    if rest and any(c[i] for i in sub) and any(c[i] for i in rest):
                        genus2 = True
        nz = [x for x in c if x]
        if len(nz) < 3:
            continue
        if not genus2:
            out.append(c)
    return out


def section_A(out):
    out("== A. class-2 group hosts W_f : label varieties ==")
    out("direction of label m: (1, m, f(m), b) ; lines sigma=(m,f(m),b), beta=(b,z,w)")
    primes = [7, 11, 13] if QUICK else [7, 11, 13, 17, 19]
    forms = genus1_forms(3)
    out("genus-1 test forms (entries in [-3,3], up to sign): %d" % len(forms))
    rng = random.Random(1)
    for p in primes:
        curves = {
            "m^2": {m: m * m % p for m in range(p)},
            "m^3": {m: pow(m, 3, p) for m in range(p)},
            "m^4": {m: pow(m, 4, p) for m in range(p)},
            "m^3+m^2": {m: (pow(m, 3, p) + m * m) % p for m in range(p)},
            "1/m (m!=0)": {m: inv(m, p) for m in range(1, p)},
            "random": {m: rng.randrange(p) for m in range(p)},
        }
        ms, _, _ = max_free_set(p, range(p), sidon_forbidden(p, weak=True))
        ms2, _, _ = max_free_set(p, range(p), sidon_forbidden(p, weak=False))
        ma, _, _ = max_free_set(p, range(p), ap3_forbidden(p))
        out("p=%d  max weak-Sidon set = %d ; max Sidon set = %d ; max 3-AP-free set in Z_p = %d ; sqrt(p)=%.2f"
            % (p, ms, ms2, ma, p ** 0.5))
        for name, fv in curves.items():
            labels = sorted(fv)
            Z, ncons = label_variety(p, fv, labels)
            on_alt = sum(1 for t in Z if (t[0] - t[1] + t[2] - t[3]) % p == 0)
            alt_total = sum(1 for t in itertools.product(labels, repeat=4)
                            if t[0] != t[1] and t[1] != t[2] and t[2] != t[3] and t[3] != t[0]
                            and len(set(t)) == 4 and (t[0] - t[1] + t[2] - t[3]) % p == 0)
            best_frac, best_c = 0.0, None
            for c in forms:
                tot = hit = 0
                for t in itertools.product(labels, repeat=3):
                    # solve c.a = 0 for the last nonzero coefficient position
                    k = max(i for i in range(4) if c[i])
                    rest = [i for i in range(4) if i != k]
                    a = [0] * 4
                    for i, v in zip(rest, t):
                        a[i] = v
                    val = (-sum(c[i] * a[i] for i in rest)) * inv(c[k], p) % p
                    a[k] = val
                    if val not in fv:
                        continue
                    if a[0] == a[1] or a[1] == a[2] or a[2] == a[3] or a[3] == a[0]:
                        continue
                    tot += 1
                    hit += tuple(a) in Z
                if tot and hit / tot > best_frac:
                    best_frac, best_c = hit / tot, c
            forb = set(frozenset(t) for t in Z)
            mz, chosen, to = max_free_set(p, labels, forb, time_limit=20.0)
            out("  f=%-11s |Z|/|C|=%.4f (x p = %.2f)  Z on alt-hyperplane: %d/%d (alt 4-distinct total %d)"
                "  max genus-1 fraction %.3f %s  max free label set %d%s"
                % (name, len(Z) / ncons, p * len(Z) / ncons, on_alt, len(Z), alt_total,
                   best_frac, best_c, mz, " (timeout, lower bound)" if to else ""))
    out("")


def wf_lines(p, fv, labels, fibre=None):
    L = []
    for m in labels:
        for b in range(p):
            for z in range(p):
                for w in range(p):
                    if fibre is None or fibre(m, b, z, w):
                        L.append((m, fv[m], b, b, z, w))
    return L


def section_A_crosscheck(out):
    out("== A'. cross-check of the holonomy criterion against brute-force line counts ==")
    rng = random.Random(7)
    for p in [7, 11]:
        for name, fv in [("m^2", {m: m * m % p for m in range(p)}), ("m^3", {m: pow(m, 3, p) for m in range(p)}),
                         ("random", {m: rng.randrange(p) for m in range(p)})]:
            Z, _ = label_variety(p, fv, range(p))
            for trial in range(5):
                A = sorted(rng.sample(range(p), 4 if trial < 4 else 5))
                predicted = any(set(t) <= set(A) for t in Z)
                cnt, _ = run_core(p, "count", wf_lines(p, fv, A))
                flag = "OK" if predicted == (cnt > 0) else "MISMATCH"
                out("  p=%d f=%-6s labels=%s predicted C4: %-5s  brute-force quadrilaterals=%d  %s"
                    % (p, name, A, predicted, cnt, flag))
    out("")


# ---------------------------------------------------------------- W_q host
def section_B(out):
    out("== B. W_q host (f=m^2): label selections ==")
    primes = [5, 7, 11] if QUICK else [5, 7, 11, 13]
    for p in primes:
        fv = {m: m * m % p for m in range(p)}
        ms, sidset, _ = max_free_set(p, range(p), sidon_forbidden(p, weak=True))
        ma, apset, _ = max_free_set(p, range(p), ap3_forbidden(p))
        c_s, l_s = run_core(p, "count", wf_lines(p, fv, sidset))
        c_a, l_a = run_core(p, "count", wf_lines(p, fv, apset))
        # number of consecutive-distinct alternating solutions inside apset
        nsol = sum(1 for t in itertools.product(apset, repeat=4)
                   if len(set(t)) == 4 and (t[0] - t[1] + t[2] - t[3]) % p == 0)
        out("p=%d weak-Sidon labels %s: %d lines, quadrilaterals=%d" % (p, sidset, len(sidset) * p ** 3, c_s))
        out("     3-AP-free labels %s: %d lines, quadrilaterals=%d, lines on a quadrilateral=%d, 4-distinct alternating label solutions=%d"
            % (apset, len(apset) * p ** 3, c_a, l_a, nsol))
        rng = random.Random(p)
        for tag, labels in [("all labels", list(range(p))), ("3-AP-free labels", apset)]:
            best = 0
            for rep in range(3 if p <= 11 else 1):
                L = wf_lines(p, fv, labels)
                rng.shuffle(L)
                k, _ = run_core(p, "greedy", L)
                best = max(best, k)
            out("     greedy C4-free inside W_q restricted to %-16s: %6d  (= %.3f q^3.5, weak-Sidon full fibres = %.3f q^3.5)"
                % (tag, best, best / p ** 3.5, len(sidset) * p ** 3 / p ** 3.5))
        for name, fv2 in [("m^3", {m: pow(m, 3, p) for m in range(p)}), ("random", {m: rng.randrange(p) for m in range(p)})]:
            L = wf_lines(p, fv2, list(range(p)))
            rng.shuffle(L)
            k, _ = run_core(p, "greedy", L)
            Z, _ = label_variety(p, fv2, range(p))
            mz, _, _ = max_free_set(p, range(p), set(frozenset(t) for t in Z), time_limit=20.0)
            out("     W_f, f=%-6s: greedy C4-free inside full host %6d (= %.3f q^3.5); best full-fibre label set %d -> %d lines (= %.3f q^3.5)"
                % (name, k, k / p ** 3.5, mz, mz * p ** 3, mz * p ** 3 / p ** 3.5))
    out("")


# ---------------------------------------------------------------- additive hosts
def rand_subspace(p, dim, rng):
    while True:
        V = [[rng.randrange(p) for _ in range(6)] for _ in range(dim)]
        if len(nullspace_mod([list(col) for col in zip(*V)], p)) == 0:  # columns independent
            return V


def affine_host(p, dim, rng, coeff_sets=None):
    V = rand_subspace(p, dim, rng)
    P0 = [rng.randrange(p) for _ in range(6)]
    sets = coeff_sets if coeff_sets else [range(p)] * dim
    L = []
    for c in itertools.product(*sets):
        L.append(tuple((P0[k] + sum(ci * V[i][k] for i, ci in enumerate(c))) % p for k in range(6)))
    return L, V


def aligned_host(p, rng, B):
    """4-dim host spanned by v1 in R_0 (beta=0), v2 in R_1 (beta=-sigma), v3, v4 random; coefficients in B^4."""
    while True:
        s1 = [rng.randrange(p) for _ in range(3)]
        s2 = [rng.randrange(p) for _ in range(3)]
        v1 = s1 + [0, 0, 0]
        v2 = s2 + [(-x) % p for x in s2]
        v3 = [rng.randrange(p) for _ in range(6)]
        v4 = [rng.randrange(p) for _ in range(6)]
        V = [v1, v2, v3, v4]
        if any(s1) and any(s2) and len(nullspace_mod([list(col) for col in zip(*V)], p)) == 0:
            break
    P0 = [rng.randrange(p) for _ in range(6)]
    L = []
    for c in itertools.product(B, repeat=4):
        L.append(tuple((P0[k] + sum(ci * V[i][k] for i, ci in enumerate(c))) % p for k in range(6)))
    return L, V


def theorem1_check(p, S):
    """Quantities in the proof of Theorem 1 at time t=0 (R_0 = {beta=0})."""
    from collections import defaultdict
    fib = defaultdict(list)
    for P in S:
        fib[P[3:]].append(P[:3])
    E = len(fib)
    pairs = sum(len(v) * (len(v) - 1) for v in fib.values())
    hcount = defaultdict(int)
    for v in fib.values():
        for x in v:
            for y in v:
                if x != y:
                    hcount[tuple((a - b) % p for a, b in zip(y, x))] += 1
    nh = len(hcount)
    maxB = max(hcount.values()) if hcount else 0
    lhs = len(S) ** 2 / E - len(S)
    return E, pairs, nh, maxB, lhs


def section_C(out):
    out("== C. additive hosts (affine subspaces and boxes in parameter space F_p^6) ==")
    rng = random.Random(2026)
    primes = [5, 7] if QUICK else [5, 7, 11]
    for p in primes:
        for dim in [4, 5]:
            if dim == 5 and p > 11:
                continue
            L, V = affine_host(p, dim, rng)
            rng.shuffle(L)
            k, idx = run_core(p, "greedy", L)
            S = [L[i] for i in idx]
            E, pairs, nh, maxB, lhs = theorem1_check(p, S)
            out("p=%d dim-%d affine host (%d lines): greedy C4-free %d = %.3f q^3.5 ; sqrt(|H| q^3)+q^3 = %.0f"
                % (p, dim, len(L), k, k / p ** 3.5, (p ** dim * p ** 3) ** 0.5 + p ** 3))
            out("     Thm1 chain at t=0: |E_0(S)|=%d, |S|^2/|E_0|-|S|=%.0f <= pairs=%d <= #h(=%d) * max|B_h|(=%d) ; max|B_h|<=q^3=%d"
                % (E, lhs, pairs, nh, maxB, p ** 3))
        # full space baseline
        if p <= 7 or not QUICK:
            if p <= 11:
                L = [tuple(v) for v in itertools.product(range(p), repeat=6)]
                rng.shuffle(L)
                k, idx = run_core(p, "greedy", L)
                out("p=%d all non-vertical lines (%d): greedy C4-free %d = %.3f q^3.5 = %.3f q^4" % (p, len(L), k, k / p ** 3.5, k / p ** 4))
    out("")
    out("-- dense 'Behrend' product selections in a 4-dim additive host: coefficients in B^4 --")
    for p in ([7, 11] if QUICK else [7, 11, 13]):
        ap = ap3_forbidden(p)
        ma, apset, _ = max_free_set(p, range(p), ap)
        # integer-interval 3-AP-free set (no wrap-around): subset of [0, p/2)
        half = list(range((p + 1) // 2))
        apf_half = set()
        for x in half:
            for d in range(1, p):
                tr = (x, x + d, x + 2 * d)
                if all(y in half for y in tr):
                    apf_half.add(frozenset(tr))
        mh, hset, _ = max_free_set(p, half, apf_half)
        for tag, B, aligned in [("3-AP-free in Z_p", apset, False), ("3-AP-free in [0,p/2)", hset, False),
                                ("3-AP-free in [0,p/2)", hset, True), ("full Z_p", list(range(p)), True)]:
            if aligned:
                L, V = aligned_host(p, rng, B)
                tag = tag + ", aligned with R_0,R_1"
            else:
                L, V = affine_host(p, 4, rng, coeff_sets=[B] * 4)
            cnt, onq = run_core(p, "count", L)
            rng.shuffle(L)
            k, _ = run_core(p, "greedy", L)
            out("p=%d B=%s (|B|=%d): |S|=%d, quadrilaterals=%d, lines on a quadrilateral=%d, greedy C4-free subfamily %d"
                % (p, tag, len(B), len(L), cnt, onq, k))
    out("")


def section_D(out):
    out("== D. integer lifting in a box of parameter space: which F_p-intersections are rational? ==")
    out("box: slopes in [0,N1)^3, intercepts in [0,N2)^3 (as residues mod p); |box| ~ p^4.")
    out("for sampled lines P, count lines Q of the box meeting P over F_p, and those meeting over Q (integer cross product 0)")
    rng = np.random.default_rng(5)
    for p, N1, N2 in [(61, 15, 15), (61, 8, 30), (61, 30, 8), (101, 21, 22), (101, 6, 80)]:
        sq = np.array(list(itertools.product(range(N1), repeat=3)), dtype=np.int64)  # candidate slopes
        tot = rat = 0
        samples = 60 if QUICK else 200
        for _ in range(samples):
            sP = rng.integers(0, N1, 3)
            bP = rng.integers(0, N2, 3)
            ds = sq - sP  # integer slope differences
            nz = np.any(ds != 0, axis=1)
            ds = ds[nz]
            for t in range(p):
                bQ = (bP[None, :] - t * ds) % p
                ok = np.all(bQ < N2, axis=1)
                if not ok.any():
                    continue
                d = ds[ok]
                db = bQ[ok] - bP[None, :]
                cr = np.stack([d[:, 1] * db[:, 2] - d[:, 2] * db[:, 1], d[:, 2] * db[:, 0] - d[:, 0] * db[:, 2],
                               d[:, 0] * db[:, 1] - d[:, 1] * db[:, 0]], axis=1)
                tot += int(ok.sum())
                rat += int(np.all(cr == 0, axis=1).sum())
        out("p=%d N1=%d N2=%d |box|=%.2e = p^%.2f : F_p-partners per line %.1f, rational partners %.1f (fraction %.3f); "
            "faithful lifting needs 2*N1*N2<p (here %d)" % (p, N1, N2, (N1 * N2) ** 3, 3 * np.log(N1 * N2) / np.log(p),
                                                          tot / samples, rat / samples, rat / max(tot, 1), 2 * N1 * N2))
    out("")


def main():
    build_core()
    lines_out = []

    def out(s):
        print(s, flush=True)
        lines_out.append(s)

    t0 = time.time()
    out("behrend_probe.py  %s  quick=%s" % (time.strftime("%Y-%m-%d %H:%M"), QUICK))
    section_A_crosscheck(out)
    section_A(out)
    section_B(out)
    section_C(out)
    section_D(out)
    out("total time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
