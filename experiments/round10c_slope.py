"""round10c referee checks for round9b (slope fields F_alpha). From scratch; prime q only.
Usage: python3 round10c_slope.py OUTFILE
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


def qindex(quads):
    by = defaultdict(list)
    for Qd in quads:
        for l in Qd:
            by[l].append(Qd)
    return by


def pt4(q, x, y, z, w):
    return ((x * q + y) * q + z) * q + w


def unpt4(q, P):
    w = P % q; P //= q
    z = P % q; P //= q
    y = P % q; P //= q
    return P, y, z, w


# ------------------------------------------------------------------ direct G_{X0}
def direct_GX0(fam, params, q, X0):
    """vertices (l, P, L) with l through X0, P in l minus X0, L through P, L != l;
    edges: l != l' and far-end sets (L minus P) intersect.  Returns dict vertex->(s, dx, m) and edge set."""
    x0 = unpt4(q, X0)[0]
    V = []
    for l in fam.pt_lines[X0]:
        for P in fam.lines[l]:
            if P == X0:
                continue
            for L in fam.pt_lines[P]:
                if L == l:
                    continue
                V.append((l, P, L))
    far = defaultdict(list)
    for i, (l, P, L) in enumerate(V):
        for X3 in fam.lines[L]:
            if X3 != P:
                far[X3].append(i)
    E = set()
    for X3, vs in far.items():
        for i, j in itertools.combinations(vs, 2):
            if V[i][0] != V[j][0]:
                E.add((min(i, j), max(i, j)))
    lab = []
    for (l, P, L) in V:
        s = params[l][0]
        dx = (unpt4(q, P)[0] - x0) % q
        m = params[L][0]
        lab.append((s, dx, m))
    return V, lab, E, far


# ------------------------------------------------------------------ Wenger closure graph at origin
def wenger_closure_graph(F):
    q = F.q
    A, M = F.add, F.mul
    fam, params = wenger_family(F)
    idx = {p: i for i, p in enumerate(params)}
    pid = lambda x, y, w: (x * q + y) * q + w
    O = pid(0, 0, 0)
    V = []  # (s, x4, m), line index of Lbar(v)
    Lbar = []
    for s in range(q):
        l = idx[(s, 0, 0)]
        for P in fam.lines[l]:
            if P == O:
                continue
            x4 = P // (q * q)
            for L in fam.pt_lines[P]:
                if L == l:
                    continue
                V.append((s, x4, params[L][0], P))
                Lbar.append(L)
    far = defaultdict(list)
    for i, L in enumerate(Lbar):
        P = V[i][3]
        for X3 in fam.lines[L]:
            if X3 != P:
                far[X3].append(i)
    E = {}
    for X3, vs in far.items():
        for i, j in itertools.combinations(vs, 2):
            if V[i][0] != V[j][0]:
                E[(min(i, j), max(i, j))] = X3
    return fam, params, V, Lbar, E


def check_C1(F):
    q = F.q
    fam, params, V, Lbar, E = wenger_closure_graph(F)
    n = len(V)
    # injectivity of v -> Lbar(v), and formula Lbar(v) = W(m,(s-m)x4,-(s-m)x4^2)
    inj = len(set(Lbar)) == n
    star = {i for i, p in enumerate(params) if p[1] == 0 and p[2] == 0}
    disjoint_star = not (set(Lbar) & star)
    fml = all(params[Lbar[i]] == (m, F.mul[F.sub(s, m)][x4], F.neg[F.mul[F.mul[F.sub(s, m)][x4]][x4]]) for i, (s, x4, m, P) in enumerate(V))
    # cliques by time-0 point of Lbar(v)
    pid0 = lambda L: fam.lines[L][0]  # x=0 point (lines list points by x in order)
    clique = defaultdict(list)
    for i in range(n):
        clique[pid0(Lbar[i])].append(i)
    sizes = set(len(c) for c in clique.values())
    within_ok = True
    for c in clique.values():
        if len(set(V[i][1] for i in c)) != 1 or len(set(V[i][0] for i in c)) != len(c):
            within_ok = False
        for i, j in itertools.combinations(c, 2):
            if (min(i, j), max(i, j)) not in E:
                within_ok = False
    cid = {}
    for k, c in enumerate(clique.values()):
        for i in c:
            cid[i] = k
    between = defaultdict(list)
    for (i, j), X3 in E.items():
        if cid[i] != cid[j]:
            between[(min(cid[i], cid[j]), max(cid[i], cid[j]))].append((i, j))
    ck = list(clique.values())
    star_time = [V[c[0]][1] for c in ck]
    match_ok = True
    same_time_edges = 0
    for (a, b), es in between.items():
        if star_time[a] == star_time[b]:
            same_time_edges += len(es)
        ia = [i if cid[i] == a else j for i, j in es]
        ib = [j if cid[j] == b else i for i, j in es]
        if not (len(es) == q and len(set(ia)) == q and len(set(ib)) == q):
            match_ok = False
    n_matched = len(between)
    two_time = sum(1 for (i, j) in E if cid[i] == cid[j])
    four_time = len(E) - two_time
    pairs_diff_time = sum(1 for a, b in itertools.combinations(range(len(ck)), 2) if star_time[a] != star_time[b])
    log(f"[C1] q={q}: |V|={n} (q(q-1)^2={q*(q-1)**2}); v->Lbar injective {inj}, disjoint from star {disjoint_star}, formula {fml}; "
        f"#cliques={len(clique)} (=(q-1)^2: {len(clique)==(q-1)**2}), sizes={sizes}, within-clique complete & x4 const & s distinct: {within_ok}")
    log(f"[C1] q={q}: edges={len(E)} formula q(q-1)^2(q^2-4q+5)/2={q*(q-1)**2*(q*q-4*q+5)//2}; two-time={two_time} (=(q-1)^2 C(q,2)={(q-1)**2*q*(q-1)//2}); "
        f"four-time={four_time} (={q*(q-1)**2*(q-2)*(q-3)//2}); clique pairs with edges={n_matched} (=(q-1)^2(q-2)(q-3)/2={(q-1)**2*(q-2)*(q-3)//2}); "
        f"all perfect matchings: {match_ok}; edges between same-star-time cliques: {same_time_edges}; fraction={n_matched/pairs_diff_time:.4f} vs (q-3)/(q-1)={(q-3)/(q-1):.4f}")
    return fam, params, V, Lbar, E


def check_label_model(F, rng, nalpha, nX0):
    """Theorem C / D: G_{X0} computed directly in K^4 equals the retained subgraph of Gbar under H=0,
    with labels from alpha composed with the inverse Heisenberg translation."""
    q = F.q
    A, M = F.add, F.mul
    famW, paramsW, Vb, Lbar, Eb = wenger_closure_graph(F)
    key = {(s, x4, m): i for i, (s, x4, m, P) in enumerate(Vb)}
    tot_mis = 0
    tot_edges = 0
    for ai in range(nalpha):
        if ai == 0:
            alpha = {(a, b, e): M[a][a] for a in range(q) for b in range(q) for e in range(q)}
            name = 'a^2'
        elif ai == 1:
            alpha = {(a, b, e): rng.choice((0, 1)) for a in range(q) for b in range(q) for e in range(q)}
            name = 'two-valued'
        else:
            alpha = {(a, b, e): rng.randrange(q) for a in range(q) for b in range(q) for e in range(q)}
            name = 'random'
        fam, params = falpha_family(F, alpha)
        mis = 0
        for _ in range(nX0):
            X0 = rng.randrange(q ** 4)
            x0, y0, z0, w0 = unpt4(q, X0)
            V, lab, E, far = direct_GX0(fam, params, q, X0)

            def alpha_t(a, bp, ep):
                b = A[F.sub(bp, M[a][x0])][y0]
                e = A[F.sub(F.sub(ep, M[bp][x0]), M[x0][b])][w0]
                return alpha[(a, b, e)]
            b0 = {s: alpha_t(s, 0, 0) for s in range(q)}
            # retained edges of Gbar
            Eret = set()
            for (i, j), X3 in Eb.items():
                s1, x4, m1, _ = Vb[i]
                s2, x2, m2, _ = Vb[j]
                x3 = X3 // (q * q)
                B1 = alpha_t(*paramsW[Lbar[i]])
                B2 = alpha_t(*paramsW[Lbar[j]])
                H = A[A[F.sub(M[b0[s1]][x4], M[b0[s2]][x2])][M[B1][F.sub(x3, x4)]]][M[B2][F.sub(x2, x3)]]
                if H == 0:
                    Eret.add((i, j))
            Edir = set()
            for (i, j) in E:
                a_, b_ = key[lab[i]], key[lab[j]]
                Edir.add((min(a_, b_), max(a_, b_)))
            if Edir != Eret or len(set(lab)) != len(lab):
                mis += 1
            tot_edges += len(Edir)
            # Theorem C(d): e(G_X0) = sum_X3 C(W(X0,X3),2)
            W = defaultdict(int)
            for (l, P, L) in V:
                for X3 in fam.lines[L]:
                    if X3 != P:
                        W[X3] += 1
            if sum(w * (w - 1) // 2 for w in W.values()) != len(E):
                mis += 1
        tot_mis += mis
        log(f"[C/D label model] q={q} alpha={name}: {nX0} base points, mismatches (edge sets or C(d) identity) = {mis}")
    return tot_mis


def falpha_tests(F, rng, alphas, ncol):
    """Triangle-freeness, Lemma 2.1, Theorem A (geometric block count), Theorem C(a),(b) on greedy 2+2-free colourings."""
    q = F.q
    A, M = F.add, F.mul
    for name, alpha in alphas:
        t0 = time.time()
        fam, params = falpha_family(F, alpha)
        tri = fam.count_triangles()
        quads = fam.all_quadrilaterals()
        qi = qindex(quads)
        log(f"[F_alpha] q={q} alpha={name}: lines={len(fam.lines)} triangles={tri} quadrilaterals={len(quads)} ({time.time()-t0:.1f}s)")
        # precompute: for each pair of times t != u, the set of unordered pairs of time-u points having a common
        # neighbour at time t (geometric), and q*S(t,u) via the block formula
        byx = defaultdict(list)
        for P in range(q ** 4):
            byx[unpt4(q, P)[0]].append(P)
        cn = {}
        for t in range(q):
            for u in range(q):
                if t == u:
                    continue
                prs = set()
                for X in byx[t]:
                    ends = []
                    for l in fam.pt_lines[X]:
                        Y = next(P for P in fam.lines[l] if unpt4(q, P)[0] == u)
                        ends.append(Y)
                    for Y, Y2 in itertools.combinations(ends, 2):
                        prs.add((min(Y, Y2), max(Y, Y2)))
                cn[(t, u)] = len(prs)
        # block formula: phi(y,y') = (u-t) alpha(line through (t,y,g-u y) and (u,y',g-t y'))
        qS = {}
        for t in range(q):
            for u in range(q):
                if t == u:
                    continue
                S = 0
                for g in range(q):
                    phi = {}
                    for y in range(q):
                        wt = F.sub(g, M[u][y])
                        for y2 in range(q):
                            a = F.div(F.sub(y2, y), F.sub(u, t))
                            b = F.sub(y, M[a][t])
                            e = F.sub(wt, M[b][t])
                            phi[(y, y2)] = M[F.sub(u, t)][alpha[(a, b, e)]]
                    for y1, y2 in itertools.combinations(range(q), 2):
                        S += len(set(F.sub(phi[(y, y2)], phi[(y, y1)]) for y in range(q)))
                qS[(t, u)] = q * S
        geo_ok = all(cn[k] == qS[k] for k in cn)
        log(f"[Thm A] q={q} alpha={name}: geometric #(time-u pairs with common time-t neighbour) == q*S(t,u) for all t!=u: {geo_ok}")
        worstA = 0
        viol = 0
        for c in range(ncol):
            red, blue = greedy_22free(fam, qi, rng, p_red=rng.choice((0.3, 0.5, 0.7)))
            assert count_22(quads, red, blue) == 0
            mp = mixed_path_counts(fam, red, blue)
            mx = max(mp.values(), default=0)
            I_t = defaultdict(int)
            I = 0
            for X, ls in fam.pt_lines.items():
                r = sum(1 for l in ls if l in red)
                b = sum(1 for l in ls if l in blue)
                I_t[unpt4(q, X)[0]] += r * b
                I += r * b
            for (t, u), v in qS.items():
                if I_t[t] > v:
                    viol += 1
            # Theorem C(a),(b)
            sumU = 0
            indep_viol = 0
            for X0 in range(q ** 4):
                V, lab, E, far = direct_GX0(fam, params, q, X0)
                U = set()
                for i, (l, P, L) in enumerate(V):
                    cl = 'R' if l in red else ('B' if l in blue else None)
                    cL = 'R' if L in red else ('B' if L in blue else None)
                    if cl and cL and cl != cL:
                        U.add(i)
                sumU += len(U)
                for (i, j) in E:
                    if i in U and j in U:
                        indep_viol += 1
            log(f"   colouring {c}: |R|={len(red)} |B|={len(blue)} I_RB={I}; max mixed paths/pair={mx}; Thm A violations={viol}; "
                f"sum|U_X0|={sumU} vs 2(q-1)I={2*(q-1)*I}; U independent violations={indep_viol}")


def check_A1(F, rng):
    """Corollary A1: alpha = F(l(u0)) + lambda(a,b,e) + beta, beta in A; |D| <= |A-A| for u=u0 (t!=u0) / any u (t=u0)."""
    q = F.q
    A, M = F.add, F.mul
    u0 = rng.randrange(q)
    Fr = {(y, w): rng.randrange(q) for y in range(q) for w in range(q)}
    co = [rng.randrange(q) for _ in range(4)]
    Aset = [0, rng.randrange(1, q)]
    alpha = {}
    for a in range(q):
        for b in range(q):
            for e in range(q):
                y = A[M[a][u0]][b]
                w = A[M[b][u0]][e]
                lam = A[A[A[M[co[0]][a]][M[co[1]][b]]][M[co[2]][e]]][co[3]]
                alpha[(a, b, e)] = A[A[Fr[(y, w)]][lam]][rng.choice(Aset)]
    AA = len(set(F.sub(x, y) for x in Aset for y in Aset))
    worst = 0
    for t in range(q):
        us = [u0] if t != u0 else [u for u in range(q) if u != t]
        for u in us:
            for g in range(q):
                phi = {}
                for y in range(q):
                    wt = F.sub(g, M[u][y])
                    for y2 in range(q):
                        a = F.div(F.sub(y2, y), F.sub(u, t))
                        b = F.sub(y, M[a][t])
                        e = F.sub(wt, M[b][t])
                        phi[(y, y2)] = M[F.sub(u, t)][alpha[(a, b, e)]]
                for y1, y2 in itertools.combinations(range(q), 2):
                    worst = max(worst, len(set(F.sub(phi[(y, y2)], phi[(y, y1)]) for y in range(q))))
    log(f"[A1] q={q} u0={u0}: max |D| over the blocks used = {worst}, |A-A| = {AA}, ok={worst <= AA}")


def rank_mod_p(rows, ncols, p):
    Mx = np.array(rows, dtype=np.int64) % p
    r = 0
    for c in range(ncols):
        piv = None
        nz = np.nonzero(Mx[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        Mx[[r, piv]] = Mx[[piv, r]]
        inv = pow(int(Mx[r, c]), p - 2, p)
        Mx[r] = (Mx[r] * inv) % p
        col = Mx[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            Mx[nzr] = (Mx[nzr] - np.outer(col[nzr], Mx[r])) % p
        r += 1
        if r == Mx.shape[0]:
            break
    return r


def check_A3(q):
    """dimension of {alpha: all blocks additively separable} = q^3 - rank of the mixed-difference system."""
    F = GF(q)
    A, M = F.add, F.mul
    idx = {(a, b, e): (a * q + b) * q + e for a in range(q) for b in range(q) for e in range(q)}
    def v(t):
        return (1, F.neg[t], M[t][t])
    def addv(l, lam, vv):
        return tuple(A[l[k]][M[lam][vv[k]]] for k in range(3))
    rows = []
    for t in range(q):
        for u in range(t + 1, q):
            vt, vu = v(t), v(u)
            for l in idx:
                row = [0] * q ** 3
                l1 = addv(l, 1, vt)
                l2 = addv(l, 1, vu)
                l12 = addv(l1, 1, vu)
                row[idx[l]] += 1
                row[idx[l1]] -= 1
                row[idx[l2]] -= 1
                row[idx[l12]] += 1
                rows.append(row)
    rk = rank_mod_p(rows, q ** 3, q)
    log(f"[A3] q={q}: solution space of all-blocks-separable system has dimension {q**3 - rk} (F_p-affine: 3r+1 = 4)")


def main():
    rng = random.Random(1217)
    outfile = sys.argv[1] if len(sys.argv) > 1 else '/dev/null'
    log("=== round10c: item 3 (round9b) ===")
    for q in (5, 7, 11):
        check_C1(GF(q))
    for q, na, nx in ((5, 4, 40), (7, 3, 15)):
        check_label_model(GF(q), rng, na, nx)
    F = GF(5)
    q = 5
    alphas = [('a^2', {(a, b, e): (a * a) % q for a in range(q) for b in range(q) for e in range(q)}),
              ('random', {(a, b, e): rng.randrange(q) for a in range(q) for b in range(q) for e in range(q)}),
              ('two-valued', {(a, b, e): rng.choice((0, 1)) for a in range(q) for b in range(q) for e in range(q)})]
    falpha_tests(F, rng, alphas, ncol=2)
    # triangle-freeness for q=7 random alpha
    F7 = GF(7)
    al7 = {(a, b, e): rng.randrange(7) for a in range(7) for b in range(7) for e in range(7)}
    fam7, _ = falpha_family(F7, al7)
    log(f"[F_alpha] q=7 random alpha: triangles = {fam7.count_triangles()}")
    for q in (5, 7):
        for _ in range(3):
            check_A1(GF(q), rng)
    for q in (5, 7):
        check_A3(q)
    with open(outfile, 'w') as f:
        f.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
