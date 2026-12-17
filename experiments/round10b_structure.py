#!/usr/bin/env python3
"""Round 10b: structure of the contact hyperplane K_q (prime q).

Checks (labels used in proofs/conlon_round10b_cross_copy.md):
  S1  intersection <=> parameter difference in Gamma (all line pairs, q=3,5)
  S2  spectrum of Cay(K^5,Gamma): dense eig (q=3,5) and character sums (q=7)
      against the closed formula {q^3-q, 2q^2-q, q^2-q, -q} with multiplicities
  S3  cross-class bipartite Cayley graph Cay(K^4,Gamma_gamma): dense SVD (q=5,7)
      against the closed formula; two fixed copies = q^2 disjoint K_{q,q}
  S4  every triangle of K_q lies in one plane Pi_{a,b,e} (q=3 exhaustive)
  S5  endpoint lemma: two cross-plane 2-paths with the same endpoints never
      share a line (q=3,5, all lines)
  S6  common-neighbour (2-path) multiplicity distribution W(X,Z) (q=5)
"""
import itertools, sys, time
from collections import Counter, defaultdict
import numpy as np


def lines_of(q):
    return [(a, b, c, d, e) for a in range(q) for b in range(q) for c in range(q)
            for d in range(q) for e in range(q)]


def pts(q, L):
    a, b, c, d, e = L
    return [(x, (a * x + b) % q, (c * x + d) % q, (b * x + e) % q) for x in range(q)]


def gamma_set(q):
    G = set()
    for al in range(q):
        for ga in range(q):
            if al == 0 and ga == 0:
                continue
            for x in range(q):
                G.add((al, (-al * x) % q, ga, (-ga * x) % q, (al * x * x) % q))
    return G


def S1(q):
    Ls = lines_of(q)
    G = gamma_set(q)
    P = [set(pts(q, L)) for L in Ls]
    bad = 0; meets = 0
    for i in range(len(Ls)):
        for j in range(i + 1, len(Ls)):
            m = len(P[i] & P[j])
            assert m <= 1
            diff = tuple((Ls[j][k] - Ls[i][k]) % q for k in range(5))
            if (m == 1) != (diff in G):
                bad += 1
            meets += m
    return len(G), meets, bad


def char_eigs(q, G, dim):
    """eigenvalues Ghat(xi) for all xi in K^dim, prime q (exact up to fp)."""
    Garr = np.array(sorted(G), dtype=np.int64)          # |G| x dim
    xis = np.array(list(itertools.product(range(q), repeat=dim)), dtype=np.int64)
    w = np.exp(2j * np.pi / q)
    vals = np.empty(len(xis), dtype=complex)
    B = 4096
    for s in range(0, len(xis), B):
        ph = (xis[s:s + B] @ Garr.T) % q
        vals[s:s + B] = (w ** ph).sum(axis=1)
    return xis, vals


def formula_mult_full(q):
    m2 = q * (q - 1) ** 2 // 2
    m1 = q ** 3 * (q - 1) + 2 * q * (q - 1)
    m0 = q ** 5 - 1 - m1 - m2
    return {q ** 3 - q: 1, 2 * q * q - q: m2, q * q - q: m1, -q: m0}


def S2(q, dense):
    G = gamma_set(q)
    xis, vals = char_eigs(q, G, 5)
    assert np.allclose(vals.imag, 0, atol=1e-6)
    got = Counter(int(round(v)) for v in vals.real)
    ok_formula = (got == Counter(formula_mult_full(q)))
    ok_dense = None
    if dense:
        n = q ** 5
        idx = {L: i for i, L in enumerate(lines_of(q))}
        A = np.zeros((n, n))
        Gl = sorted(G)
        for L, i in idx.items():
            for g in Gl:
                M = tuple((L[k] + g[k]) % q for k in range(5))
                A[i, idx[M]] = 1
        ev = np.linalg.eigvalsh(A)
        ok_dense = Counter(int(round(v)) for v in ev) == got
    return got, ok_formula, ok_dense


def gamma_gamma(q, gam):
    return {(al, (-al * x) % q, (-gam * x) % q, (al * x * x) % q)
            for al in range(q) for x in range(q)}


def S3(q, gam=1):
    Gg = gamma_gamma(q, gam)
    assert len(Gg) == q * q
    xis, vals = char_eigs(q, Gg, 4)
    absvals = np.sort(np.abs(vals))
    # closed formula: q * sum_{x: p(x)=0} psi(-gam*xi3*x), p = xi1 - xi2 x + xi4 x^2
    w = np.exp(2j * np.pi / q)
    form = []
    for xi in xis:
        x1, x2, x3, x4 = [int(t) for t in xi]
        roots = [x for x in range(q) if (x1 - x2 * x + x4 * x * x) % q == 0]
        if len(roots) == q:
            form.append(q * sum(w ** ((-gam * x3 * x) % q) for x in range(q)))
        else:
            form.append(q * sum(w ** ((-gam * x3 * x) % q) for x in roots))
    form = np.array(form)
    ok_formula = np.allclose(vals, form, atol=1e-6)
    # dense SVD of the bipartite adjacency
    n = q ** 4
    pts4 = list(itertools.product(range(q), repeat=4))
    idx = {p: i for i, p in enumerate(pts4)}
    B = np.zeros((n, n))
    for p, i in idx.items():
        for g in Gg:
            B[i, idx[tuple((p[k] + g[k]) % q for k in range(4))]] = 1
    sv = np.sort(np.linalg.svd(B, compute_uv=False))
    ok_svd = np.allclose(sv, absvals, atol=1e-6)
    top = sorted(set(np.round(absvals, 4)))[-4:]
    # two fixed copies (c,d)=(0,0) and (gam,d') : q^2 disjoint K_{q,q}
    dprime = 2 % q
    A1 = [(a, b, 0, 0, e) for a in range(q) for b in range(q) for e in range(q)]
    A2 = [(a, b, gam, dprime, e) for a in range(q) for b in range(q) for e in range(q)]
    P2 = {L: set(pts(q, L)) for L in A2}
    comp = defaultdict(lambda: [set(), set()])
    for L in A1:
        for M in A2:
            s = set(pts(q, L)) & P2[M]
            if s:
                X = next(iter(s))
                comp[X][0].add(L); comp[X][1].add(M)
    sizes = Counter((len(v[0]), len(v[1])) for v in comp.values())
    return ok_formula, ok_svd, top, dict(sizes)


def S4(q):
    Ls = lines_of(q)
    P = [set(pts(q, L)) for L in Ls]
    byp = defaultdict(list)
    for i, S in enumerate(P):
        for X in S:
            byp[X].append(i)
    nbr = [set() for _ in Ls]
    for X, ls in byp.items():
        for i in ls:
            nbr[i].update(j for j in ls if j != i)
    tri = 0; bad = 0
    for i in range(len(Ls)):
        for j in nbr[i]:
            if j <= i:
                continue
            for k in nbr[i] & nbr[j]:
                if k <= j:
                    continue
                X1 = P[i] & P[j]; X2 = P[j] & P[k]; X3 = P[i] & P[k]
                if len(X1 | X2 | X3) == 3:
                    tri += 1
                    if not (Ls[i][0] == Ls[j][0] == Ls[k][0] and Ls[i][1] == Ls[j][1] == Ls[k][1]
                            and Ls[i][4] == Ls[j][4] == Ls[k][4]):
                        bad += 1
    formula = q ** 3 * (q * (q - 1) * (q - 2) // 6) * (q ** 3 - q ** 2)
    return tri, formula, bad


def S5(q):
    """For every line l, point X in l: the far ends Z of cross-plane 2-paths
    X-Y-Z with first line l are pairwise distinct (so two cross-plane paths with
    equal endpoints never share their first line; by symmetry, nor the second)."""
    Ls = lines_of(q)
    byp = defaultdict(list)
    for L in Ls:
        for X in pts(q, L):
            byp[X].append(L)
    viol = 0; checked = 0
    for L in Ls:
        P = pts(q, L)
        plane = (L[0], L[1], L[4])
        for X in P:
            seen = set()
            for Y in P:
                if Y == X:
                    continue
                for M in byp[Y]:
                    if (M[0], M[1], M[4]) == plane:
                        continue
                    for Z in pts(q, M):
                        if Z == Y:
                            continue
                        checked += 1
                        if Z in seen:
                            viol += 1
                        seen.add(Z)
    return checked, viol


def S6(q):
    Ls = lines_of(q)
    byp = defaultdict(list)
    for L in Ls:
        for X in pts(q, L):
            byp[X].append(L)
    pts_all = list(byp)
    W = Counter()
    X0 = (0, 0, 0, 0)
    cnt = Counter()
    for L in byp[X0]:
        for Y in pts(q, L):
            if Y == X0:
                continue
            for M in byp[Y]:
                if M == L:
                    continue
                for Z in pts(q, M):
                    if Z != Y:
                        cnt[Z] += 1
    # cnt[Z] = number of 2-paths X0-Y-Z (Y != X0, Z; lines distinct)
    cnt.pop(X0, None)
    dist = Counter(cnt[Z] for Z in pts_all if Z != X0)
    return dict(sorted(dist.items()))


if __name__ == '__main__':
    t0 = time.time()
    for q in (3, 5):
        g, m, bad = S1(q)
        print(f"S1 q={q}: |Gamma|={g} (q^3-q={q**3-q}), meeting pairs={m}, mismatches={bad}")
    for q, dense in ((3, True), (5, True), (7, False)):
        got, okf, okd = S2(q, dense)
        print(f"S2 q={q}: spectrum={dict(sorted(got.items()))} formula_ok={okf} dense_ok={okd}")
    for q in (5, 7):
        okf, oks, top, sizes = S3(q)
        print(f"S3 q={q}: Ghat_gamma formula_ok={okf} svd_ok={oks} top |eig| values={top} "
              f"two-copy components (|A|,|B|)->count: {sizes}")
    tri, form, bad = S4(3)
    print(f"S4 q=3: triangles={tri} formula={form} not-in-one-plane={bad}")
    for q in (3, 5):
        c, v = S5(q)
        print(f"S5 q={q}: cross-plane far-end checks={c}, repeated far ends={v}")
    print(f"S6 q=5: W(X0,Z) distribution over Z!=X0: {S6(5)}")
    print(f"time {time.time()-t0:.1f}s")
