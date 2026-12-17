"""round10c referee checks for round6 v5 (Lemma 3.1 Weil step, Hoffman bound, slices) and
the Behrend probe Theorem 2.1.  From scratch.  Usage: python3 round10c_v5.py OUTFILE
"""
import cmath
import itertools
import math
import random
import sys
import time
from collections import defaultdict

import numpy as np

from round10c_common import GF, falpha_family, greedy_22free, count_22, Family

out = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    sys.stdout.flush()
    out.append(s)


def spectrum_check(q):
    F = GF(q)
    A, M = F.add, F.mul
    p = F.p
    N = q - 1
    # characters of K^x: chi_j(g^k) = exp(2 pi i j k / (q-1))
    logt = F.log
    one = 1
    two = F.add[1][1]
    m1 = F.neg[1]
    deltas = [d for d in range(q) if d not in (0, 1, m1)]
    z = [F.div(A[1][d], F.sub(1, d)) for d in deltas]
    psi = np.array([cmath.exp(2j * math.pi * F.tr[x] / p) for x in range(q)])
    zlog = np.array([logt[x] for x in z])
    Lam = 2 * math.sqrt(q) + 1
    maxnon = 0.0
    minlam = 1e9
    worst_id = 0.0
    maxS = 0.0
    bnd_err = 0.0
    vs = [v for v in range(q) if v not in (0, 1)]
    for a in range(q):
        pa = np.array([psi[M[a][d]] for d in deltas])
        for j in range(N):
            chi_z = np.exp(2j * math.pi * j * zlog / N)
            lam = np.sum(pa * chi_z)
            if a == 0 and j == 0:
                assert abs(lam - (q - 3)) < 1e-9
                continue
            assert abs(lam.imag) < 1e-8
            maxnon = max(maxnon, abs(lam))
            minlam = min(minlam, lam.real)
            if a != 0 and j != 0:
                # identity (3.2) and Weil sum S
                S = 0
                for v in vs:
                    chi1mv = cmath.exp(2j * math.pi * j * logt[F.sub(1, v)] / N)
                    chibv = cmath.exp(-2j * math.pi * j * logt[v] / N)
                    S += psi[F.neg[M[two][M[a][v]]]] * chi1mv * chibv
                worst_id = max(worst_id, abs(lam - (psi[a] * S - 1)))
                maxS = max(maxS, abs(S))
            elif a != 0 and j == 0:
                bnd_err = max(bnd_err, abs(lam - (-1 - psi[a] - psi[F.neg[a]])))
            else:
                chim1 = cmath.exp(2j * math.pi * j * logt[m1] / N)
                bnd_err = max(bnd_err, abs(lam - (-1 - chim1)))
    hoff = q * (q - 1) * Lam / (q - 2 + 2 * math.sqrt(q))
    log(f"[v5 L3.1] q={q}: max|lambda| nontrivial = {maxnon:.4f} <= 2sqrt(q)+1 = {Lam:.4f}: {maxnon <= Lam + 1e-9}; "
        f"min lambda = {minlam:.4f}; max|S_a,chi| = {maxS:.4f} <= 2sqrt(q) = {2*math.sqrt(q):.4f}: {maxS <= 2*math.sqrt(q)+1e-9}; "
        f"identity (3.2) err {worst_id:.1e}; boundary formula err {bnd_err:.1e}; Hoffman (3.4) = {hoff:.2f} < 2q^1.5 = {2*q**1.5:.2f}")
    return minlam


def cayley_graph(q):
    F = GF(q)
    A, M = F.add, F.mul
    m1 = F.neg[1]
    G = [(u, x) for u in range(q) for x in range(1, q)]
    ix = {g: i for i, g in enumerate(G)}
    gens = [(d, F.div(A[1][d], F.sub(1, d))) for d in range(q) if d not in (0, 1, m1)]
    adj = np.zeros((len(G), len(G)), dtype=np.int64)
    for (u, x) in G:
        for (d, r) in gens:
            adj[ix[(u, x)], ix[(A[u][d], M[x][r])]] = 1
    assert (adj == adj.T).all() and adj.trace() == 0
    return F, G, ix, adj, gens


def max_indep(adj):
    n = adj.shape[0]
    nb = [set(np.nonzero(adj[i])[0]) for i in range(n)]
    best = [0]

    def rec(cand, size):
        if size + len(cand) <= best[0]:
            return
        if not cand:
            best[0] = max(best[0], size)
            return
        v = min(cand)
        rec(cand - {v} - nb[v], size + 1)
        rec(cand - {v}, size)
    rec(set(range(n)), 0)
    return best[0]


def closure_check(q):
    """Lemma 2.1 (v5): explicit quadrilateral via Psi, checked in K^4 by direct incidence."""
    F = GF(q)
    A, M = F.add, F.mul
    def line_pts(a, b, d, e):
        return [(x, A[M[a][x]][b], A[M[M[a][a]][x]][d], A[M[b][x]][e]) for x in range(q)]
    def Ls(s, x, m):
        sm = F.sub(s, m)
        return (m, M[sm][x], M[F.sub(M[s][s], M[m][m])][x], F.neg[M[M[sm][x]][x]])
    bad = 0
    n = 0
    two = A[1][1]
    for s1 in range(q):
        for s2 in range(q):
            if s1 == s2:
                continue
            for x4 in range(1, q):
                for m in range(q):
                    if m in (s1, s2, F.sub(M[two][s1], s2)):
                        continue
                    x2 = M[F.div(F.sub(A[m][s2], M[two][s1]), F.sub(m, s2))][x4]
                    m3 = F.sub(A[m][s2], s1)
                    Ls_ = [(s1, 0, 0, 0), (s2, 0, 0, 0), Ls(s2, x2, m3), Ls(s1, x4, m)]
                    pts = [set(line_pts(*L)) for L in Ls_]
                    n += 1
                    ok = len(set(Ls_)) == 4
                    P = []
                    for i in range(4):
                        I = pts[i] & pts[(i + 1) % 4]
                        if len(I) != 1:
                            ok = False
                            break
                        P.append(next(iter(I)))
                    if ok and len(set(P)) != 4:
                        ok = False
                    if not ok:
                        bad += 1
    log(f"[v5 L2.1] q={q}: {n} closure quadruples, non-quadrilaterals = {bad}")


def slices_check(q, rng, ncol):
    """Lemma 1.2 identity and Lemma 2.2 independence on greedy general 2+2-free colourings of v5 (F_alpha, alpha=a^2)."""
    F = GF(q)
    A, M = F.add, F.mul
    alpha = {(a, b, e): M[a][a] for a in range(q) for b in range(q) for e in range(q)}
    fam, params = falpha_family(F, alpha)
    quads = fam.all_quadrilaterals()
    by = defaultdict(list)
    for Qd in quads:
        for l in Qd:
            by[l].append(Qd)
    pid = lambda x, y, z, w: ((x * q + y) * q + z) * q + w
    # line through point with slope: map (point, slope) -> line index
    pl = {}
    for i, l in enumerate(fam.lines):
        a = params[i][0]
        for P in l:
            pl[(P, a)] = i
    _, G, ix, adj, gens = cayley_graph(q)
    for c in range(ncol):
        red, blue = greedy_22free(fam, by, rng, p_red=rng.choice((0.3, 0.5, 0.7)))
        assert count_22(quads, red, blue) == 0
        col = {}
        for l in red:
            col[l] = 'R'
        for l in blue:
            col[l] = 'B'
        I = 0
        for X, ls in fam.pt_lines.items():
            I += sum(1 for l in ls if l in red) * sum(1 for l in ls if l in blue)
        tot = 0
        viol = 0
        maxslice = 0
        for X0 in range(q ** 4):
            x0 = X0 // q ** 3
            Sset = {}
            for s in range(q):
                l = pl[(X0, s)]
                if l not in col:
                    continue
                S = set()
                for x in range(1, q):
                    P = fam.lines[l][(x0 + x) % q]
                    for m in range(q):
                        if m == s:
                            continue
                        L = pl[(P, m)]
                        if L in col and col[L] != col[l]:
                            S.add((x, m))
                Sset[s] = S
            for k in range(1, q):
                Ak = []
                for u in range(q):
                    s = M[k][u]
                    if s not in Sset:
                        continue
                    for x in range(1, q):
                        if (x, A[s][k]) in Sset[s]:
                            Ak.append(ix[(u, x)])
                tot += len(Ak)
                maxslice = max(maxslice, len(Ak))
                for i, j in itertools.combinations(Ak, 2):
                    if adj[i, j]:
                        viol += 1
        log(f"[v5 L1.2/L2.2] q={q} colouring {c}: |R|={len(red)} |B|={len(blue)} I_RB={I}; sum|A^k(X0)|={tot} vs 2(q-1)I={2*(q-1)*I}; "
            f"edges inside slices={viol}; max slice={maxslice}")


# ---------------------------------------------------------------- Behrend probe Theorem 2.1 (q=3)
def behrend_check(rng, trials):
    q = 3
    F = GF(q)
    # non-vertical lines (sigma, beta) in K^3 x K^3: points (x, beta + x sigma)
    params = list(itertools.product(range(q), repeat=6))
    def pts(P):
        s, b = P[:3], P[3:]
        return tuple((x,) + tuple((b[i] + x * s[i]) % q for i in range(3)) for x in range(q))
    pid = {p: i for i, p in enumerate(itertools.product(range(q), repeat=4))}
    lines = [tuple(pid[p] for p in pts(P)) for P in params]
    fam = Family(lines, q ** 4)
    t0 = time.time()
    quads = fam.all_quadrilaterals()
    by = defaultdict(list)
    for Qd in quads:
        for l in Qd:
            by[l].append(Qd)
    log(f"[Behrend 2.1] q=3: all non-vertical lines {len(lines)}, quadrilaterals {len(quads)} ({time.time()-t0:.1f}s)")
    def E(t, P):
        return tuple((P[3 + i] + t * P[i]) % q for i in range(3))
    def sub(P, Q):
        return tuple((a - b) % q for a, b in zip(P, Q))
    def add(P, Q):
        return tuple((a + b) % q for a, b in zip(P, Q))
    allok = True
    for tr in range(trials):
        # greedy quadrilateral-free S, optionally inside a random subspace/coset
        mode = tr % 3
        if mode == 0:
            cand = list(range(len(params)))
        else:
            # random 4- or 5-dim F_3-subspace coset
            dim = 4 if mode == 1 else 5
            basis = [tuple(rng.randrange(q) for _ in range(6)) for _ in range(dim)]
            x0 = tuple(rng.randrange(q) for _ in range(6))
            sp = set()
            for co in itertools.product(range(q), repeat=dim):
                v = x0
                for c, b in zip(co, basis):
                    v = add(v, tuple(c * bi % q for bi in b))
                sp.add(v)
            cand = [i for i, P in enumerate(params) if P in sp]
        rng.shuffle(cand)
        S = set()
        for l in cand:
            ok = True
            for Qd in by[l]:
                if all(m in S for m in Qd if m != l):
                    ok = False
                    break
            if ok:
                S.add(l)
        SP = [params[i] for i in S]
        SPset = set(SP)
        SSS = set()
        for a in SP:
            for b in SP:
                d = sub(a, b)
                for c in SP:
                    SSS.add(add(d, c))
        for t in range(q):
            ES = set(E(t, P) for P in SP)
            rhs1 = len(ES) + q ** 3 * len(SSS) / len(SP)
            # step (a): |B_h| <= q^3 via injectivity of E_u on B_h
            Rt = [(s0, s1, s2, (-t * s0) % q, (-t * s1) % q, (-t * s2) % q) for s0, s1, s2 in itertools.product(range(q), repeat=3)]
            maxB = 0
            inj = True
            for h in Rt:
                if h == (0,) * 6:
                    continue
                Bh = [P for P in SP if add(P, h) in SPset]
                maxB = max(maxB, len(Bh))
                for u in range(q):
                    if u != t and len(set(E(u, P) for P in Bh)) != len(Bh):
                        inj = False
            ok = len(SP) <= rhs1 + 1e-9 and inj
            allok &= ok
            if t == 0:
                log(f"   trial {tr} mode={mode}: |S|={len(SP)} |E_0(S)|={len(ES)} |S-S+S|={len(SSS)} bound={rhs1:.1f} maxB_h={maxB} E_u injective on B_h: {inj} ok={ok}")
    log(f"[Behrend 2.1] all trials/all t satisfy Theorem 2.1 and step (a): {allok}")


def main():
    rng = random.Random(171217)
    outfile = sys.argv[1] if len(sys.argv) > 1 else '/dev/null'
    log("=== round10c: item 4 (round6 v5) ===")
    for q in (5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73):
        spectrum_check(q)
    for q in (5, 7, 11, 13):
        F, G, ix, adj, gens = cayley_graph(q)
        ev = np.linalg.eigvalsh(adj.astype(float))
        lmin = ev[0]
        n = len(G)
        d = q - 3
        hoff_exact = n * (-lmin) / (d - lmin)
        msg = f"[v5 Hoffman] q={q}: eigen range [{lmin:.4f}, {ev[-1]:.4f}] (2nd largest {ev[-2]:.4f}); exact-spectrum Hoffman {hoff_exact:.2f}"
        if q <= 7:
            msg += f"; exact alpha(G_q) = {max_indep(adj)}"
        log(msg)
    for q in (5, 7, 11):
        closure_check(q)
    slices_check(5, rng, 3)
    # q=3: degree 3, d_R d_B <= 2
    log(f"[v5 q=3] max d_R*d_B with d_R+d_B<=3 is {max(r*b for r in range(4) for b in range(4) if r+b<=3)}; 3^4*2=162 < 3^5.5={3**5.5:.2f}")
    log("=== round10c: item 5 (Behrend probe Theorem 2.1) ===")
    behrend_check(rng, 9)
    with open(outfile, 'w') as f:
        f.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
