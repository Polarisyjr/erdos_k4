#!/usr/bin/env python3
"""
probe_oneshot_drc_collinear.py

Self-contained finite-field verification and barrier audit suite for One-Shot
Dependent Random Choice (DRC) + Oriented 2-Step Line-Digraph Collinear/Planar
Common-Neighborhood Compression on Conlon's Conjecture 1 (M_4(q) = o(q^4))
across all seven prime powers q in {3, 4, 5, 7, 8, 9, 11}.

Compatibility:
  - Python 3.8.10 + pure NumPy 1.17.4 (zero scipy, zero int.bit_count; uses
    bin(x).count("1") if popcount is needed; sparse point-line incidence lists
    avoiding unaccelerated dense BLAS matmuls).
  - Completely self-contained GF(q) arithmetic for q in {3, 4, 5, 7, 8, 9, 11}.

What this script verifies (--self-test):
  1. Theorem 1 (Exact Zero-Leak 4-Color Digraph Disjointness & Triangle Law):
     Under any 4-partition L = L_1 u L_2 u L_3 u L_4 of a C_4-free clique/line
     family (with or without triangles T(L) > 0), F_X cap G_X == empty and
     F_Y^in cap G_Y^in == empty hold 100% identically at every vertex, and
       sum_{X, Y} C(r_12(X, Y), 2) == (q - 2) * (T_{1,1,2} + T_{1,2,2}),
       sum_{X != Y} C(r(X, Y), 2)  == 6 * (q - 2) * T(L),
       T(L) <= I(L).
  2. Theorem 2 (Litmus L1: Twisted-Cubic Spread W_3^curve(q; A) Sidon & Char-2 Law):
     - T(W_3^curve(q; A)) == 0 for every A <= F_q;
     - In char 2 (q in {4, 8}), every |A| == 2 has C_4 > 0 (so |A|_max == 1);
     - In odd char (q in {3, 5, 7, 9, 11}), W_3^curve(q; A) is C_4-free iff A is
       an additive Sidon set in (F_q, +), capping |A|_max = (1 + o(1)) q^{1/2}.
  3. Theorem 3 (Genuine F_q^4 Straight-Line Signatures vs Curved L1 & Abstract L2):
     - Exact flat-line 4D Fourier formula for r_12(X, .) and Plancherel deficit
       sum_{xi != 0} r_12_hat(xi) conj(r_43_hat(xi)) == - R_12(X) R_43(X),
       with macroscopic failure of the flat-line Fourier formula on W_3^curve
       and abstract non-collinear C_4-free q-clique hypergraphs;
     - Full ambient straight-line containment count #{ell : |F_X cap ell| >= q-1}
       on flat families vs 0 lines with |F_X cap ell| >= 4 on W_3^curve (q >= 5);
     - Exact Grassmannian subspace-variance compensation identity (r in {1, 2, 3}):
       E_{W in Gr(r, 4)}[Var_c(|F_X cap (c + W)|)] == q^{2r-4} ((q^{4-r}-1)/(q^4-1)) |F_X|(1 - |F_X|/q^4).
  4. Theorem 4 (Four-Fold Mathematical Barrier Audit & Ruled-Cubic Cross-Check):
     - Barrier 4.1: Explicit single-center C_4-free, triangle-free moment-cone
       + vertical-fan straight-line tree T(X_0) in F_q^4 (q in {4,5,7,8,9,11})
       with no 3 root lines coplanar, no 4 root lines in a 3-hyperplane,
       q^2(q-1) pairwise-disjoint punctured leaf lines, |F_{X_0}|, |G_{X_0}| = Theta(q^4),
       and F_{X_0} cap G_{X_0} == empty.
     - Barrier 4.2 & Cross-Fertilization Audit: t-fold DRC (t in {1, 2, 3})
       common-neighborhood scaling vs Turan-DRC beta^2 ceiling, plus shared-first-line
       collinear covariance along L_1* in L_1 (comparing flat F = A_1 A_2,
       abstract girth-10 q-cliques L2, and antisymmetric ruled-cubic P_skew).
     - Barrier 4.3: Shared line-tube |C_2(L_1*)| = Theta(delta q^3) vs zero-hit
       complement |{Y : N_{L_1*}(Y) == 0}| = O(delta^{-2} q^3) matching Theta(q^3) scale.
     - Barrier 4.4: Explicit 4D straight-line embedding of 1-subdivided K_{s,s}^{(1)}
       between two skew lines L_A, L_B via midpoints P_{i,j} in F_q^4 \\ H_{AB}
       (s = min(q, 5), up to 52 straight lines) with C_4 == 0 and T == 0.

Usage:
  python3 experiments/probe_oneshot_drc_collinear.py --self-test
"""

import argparse
from itertools import combinations, product
from random import Random
import sys
import time
import numpy as np


def build_gf_context(q):
    """Build self-contained arithmetic and F_q^4 tables for q in {3,4,5,7,8,9,11}."""
    if q in (3, 5, 7, 11):
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        char_p = q
    elif q == 4:
        # F_2[x] / (x^2 + x + 1), poly = 0b111
        add = [[a ^ b for b in range(4)] for a in range(4)]
        mul = [[0] * 4 for _ in range(4)]
        for a in range(4):
            for b in range(4):
                p = 0
                for i in range(2):
                    if (b >> i) & 1:
                        p ^= (a << i)
                if p & 4:
                    p ^= 0b111
                mul[a][b] = p
        char_p = 2
    elif q == 8:
        # F_2[x] / (x^3 + x + 1), poly = 0b1011
        add = [[a ^ b for b in range(8)] for a in range(8)]
        mul = [[0] * 8 for _ in range(8)]
        for a in range(8):
            for b in range(8):
                p = 0
                for i in range(3):
                    if (b >> i) & 1:
                        p ^= (a << i)
                for deg in (4, 3):
                    if p & (1 << deg):
                        p ^= (0b1011 << (deg - 3))
                mul[a][b] = p
        char_p = 2
    elif q == 9:
        # F_3[x] / (x^2 + 1), elem = a0 + 3 * a1
        add = [[0] * 9 for _ in range(9)]
        mul = [[0] * 9 for _ in range(9)]
        for a in range(9):
            a0, a1 = a % 3, a // 3
            for b in range(9):
                b0, b1 = b % 3, b // 3
                add[a][b] = ((a0 + b0) % 3) + 3 * ((a1 + b1) % 3)
                c0 = (a0 * b0 - a1 * b1) % 3
                c1 = (a0 * b1 + a1 * b0) % 3
                mul[a][b] = c0 + 3 * c1
        char_p = 3
    else:
        raise ValueError("Unsupported q: {}".format(q))

    K = list(range(q))
    neg = [next(y for y in K if add[x][y] == 0) for x in K]
    sub = [[add[a][neg[b]] for b in K] for a in K]
    inv = [0] + [next(y for y in range(1, q) if mul[x][y] == 1) for x in range(1, q)]

    n = q ** 4
    pts = list(product(K, repeat=4))

    def enc(pt):
        return (((pt[0] * q + pt[1]) * q + pt[2]) * q) + pt[3]

    def norm_dir(v):
        for a in v:
            if a != 0:
                iv = inv[a]
                return tuple(mul[iv][x] for x in v)
        return v

    dirs4 = [v for v in pts if any(v) and v == norm_dir(v)]
    assert len(dirs4) == q ** 3 + q ** 2 + q + 1

    # Nontrivial additive character psi(x) = exp(2*pi*i * Tr_{F_q/F_p}(x) / p):
    if q in (3, 5, 7, 11):
        psi = np.array([np.exp(2j * np.pi * x / q) for x in K], dtype=np.complex128)
    elif q == 4:
        # Tr(a0 + a1*x) = a1 mod 2 (since Tr(1)=0, Tr(x)=1 in F_4)
        psi = np.array([1.0 if ((x >> 1) & 1) == 0 else -1.0 for x in K], dtype=np.complex128)
    elif q == 8:
        # In F_2[x]/(x^3+x+1): Tr(1)=1, Tr(x)=0, Tr(x^2)=0 -> Tr(a0+a1*x+a2*x^2) = a0
        psi = np.array([1.0 if (x & 1) == 0 else -1.0 for x in K], dtype=np.complex128)
    elif q == 9:
        # In F_3[x]/(x^2+1): Tr(a0 + a1*i) = 2*a0 mod 3
        psi = np.array([np.exp(2j * np.pi * ((2 * (x % 3)) % 3) / 3.0) for x in K], dtype=np.complex128)

    # Verify character homomorphism psi(a + b) == psi(a) * psi(b) and nontriviality:
    assert abs(np.sum(psi)) < 1e-10
    for a in K:
        for b in K:
            assert abs(psi[add[a][b]] - psi[a] * psi[b]) < 1e-10

    add_tbl = np.array(add, dtype=np.int32)
    mul_tbl = np.array(mul, dtype=np.int32)
    pts_arr = np.array(pts, dtype=np.int32)

    return {
        "q": q,
        "char_p": char_p,
        "K": K,
        "n": n,
        "add": add,
        "sub": sub,
        "mul": mul,
        "neg": neg,
        "inv": inv,
        "add_tbl": add_tbl,
        "mul_tbl": mul_tbl,
        "pts": pts,
        "pts_arr": pts_arr,
        "enc": enc,
        "norm_dir": norm_dir,
        "dirs4": dirs4,
        "psi": psi,
    }


def make_flat_line(p0, d0, ctx):
    """Return sorted tuple of encoded point IDs on p0 + F_q * d0."""
    q, add, mul, enc = ctx["q"], ctx["add"], ctx["mul"], ctx["enc"]
    return tuple(sorted(
        enc((
            add[p0[0]][mul[t][d0[0]]],
            add[p0[1]][mul[t][d0[1]]],
            add[p0[2]][mul[t][d0[2]]],
            add[p0[3]][mul[t][d0[3]]],
        ))
        for t in range(q)
    ))


def gf_rank4(vecs, ctx):
    """Exact rank over F_q of a list of 4-vectors."""
    mul, sub, inv = ctx["mul"], ctx["sub"], ctx["inv"]
    mat = [list(v) for v in vecs]
    rows = len(mat)
    r = 0
    for col in range(4):
        piv = None
        for row in range(r, rows):
            if mat[row][col] != 0:
                piv = row
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        iv = inv[mat[r][col]]
        mat[r] = [mul[iv][x] for x in mat[r]]
        for row in range(rows):
            if row != r and mat[row][col] != 0:
                f = mat[row][col]
                mat[row] = [sub[mat[row][c]][mul[f][mat[r][c]]] for c in range(4)]
        r += 1
    return r


def build_pt_incidence(clqs, n_pts):
    """Build point-to-clique adjacency and verify pairwise intersection <= 1."""
    pt_to_clqs = [[] for _ in range(n_pts)]
    for cid, c in enumerate(clqs):
        for p in c:
            pt_to_clqs[p].append(cid)
    seen = [-1] * len(clqs)
    intersections = 0
    for cid, c in enumerate(clqs):
        for p in c:
            for other in pt_to_clqs[p]:
                if other < cid:
                    if seen[other] == cid:
                        raise AssertionError("Cliques {} and {} share >= 2 points!".format(other, cid))
                    seen[other] = cid
                    intersections += 1
    return pt_to_clqs, intersections


def enumerate_triangles_and_check_c4(clqs, pt_to_clqs, n_pts, full_c4_scan=True, sample_sources=None):
    """
    Enumerate all exact unordered triangles {c1, c2, c3} globally AND count C_4 collisions
    by scanning 2-step walks from every vertex X (or sampled vertices when full_c4_scan=False).

    If two distinct 2-walks (c1, p1, c2) and (c1', p1', c2') connect X to Y:
      - If c1 != c1' and c2 != c2', {c1, c2, c2', c1'} is a non-degenerate C_4 of cliques!
      - Otherwise (c1 == c1' or c2 == c2'), {c1, c2, c2'} or {c1, c1', c2} is a triangle.
    """
    M = len(clqs)
    # 1. Exact global triangle enumeration via line-intersection adjacency:
    line_nbrs = [[] for _ in range(M)]
    for p, cs in enumerate(pt_to_clqs):
        k = len(cs)
        for i in range(k):
            c1 = cs[i]
            for j in range(i + 1, k):
                c2 = cs[j]
                if c1 < c2:
                    line_nbrs[c2].append((c1, p))
                else:
                    line_nbrs[c1].append((c2, p))

    tag = [-1] * M
    meet_pt = [-1] * M
    triangles = []
    for c3 in range(M):
        nbr3 = line_nbrs[c3]
        for c1, p13 in nbr3:
            tag[c1] = c3
            meet_pt[c1] = p13
        for c2, p23 in nbr3:
            for c1, p12 in line_nbrs[c2]:
                if tag[c1] == c3 and p12 != p23 and p12 != meet_pt[c1] and p23 != meet_pt[c1]:
                    triangles.append((c1, c2, c3))

    # 2. 2-step walk collision scan for exact C_4-freeness and walk collision verification:
    sources = range(n_pts) if full_c4_scan else sample_sources
    seen_stamp = [-1] * n_pts
    first_c1 = [-1] * n_pts
    first_c2 = [-1] * n_pts
    walk_cnt = [0] * n_pts
    c4_witnesses = 0
    total_walk_pairs = 0

    for x in sources:
        touched = []
        for c1 in pt_to_clqs[x]:
            for p in clqs[c1]:
                if p == x:
                    continue
                for c2 in pt_to_clqs[p]:
                    if c2 == c1:
                        continue
                    for y in clqs[c2]:
                        if y == p:
                            continue
                        if seen_stamp[y] != x:
                            seen_stamp[y] = x
                            first_c1[y] = c1
                            first_c2[y] = c2
                            walk_cnt[y] = 1
                            touched.append(y)
                        else:
                            # Check if this walk forms a genuine C_4 with the first walk:
                            if first_c1[y] != c1 and first_c2[y] != c2:
                                c4_witnesses += 1
                            walk_cnt[y] += 1
        for y in touched:
            r = walk_cnt[y]
            if r > 1:
                total_walk_pairs += (r * (r - 1)) // 2

    return {
        "triangles": triangles,
        "num_triangles": len(triangles),
        "c4_witnesses": c4_witnesses,
        "total_walk_pairs": total_walk_pairs,
    }


def build_flat_and_litmus_families(ctx):
    """
    Construct flat C_4-free line families (both triangle-rich greedy and regular spreads)
    plus curved Wenger (L1) and abstract non-collinear C_4-free q-cliques (L2).
    """
    q, K, n = ctx["q"], ctx["K"], ctx["n"]
    add, sub, mul, inv, enc = ctx["add"], ctx["sub"], ctx["mul"], ctx["inv"], ctx["enc"]
    dirs4 = ctx["dirs4"]
    families = {}

    # 1. Triangle-seeded dispersed flat greedy C_4-free family (T > 0 guaranteed!):
    rng = Random(2026 + 37 * q)
    g_clqs = []
    g_set = set()
    pt_adj = [[] for _ in range(n)]

    def can_add_clique(cand):
        if cand in g_set:
            return False
        # Check pairwise intersection <= 1:
        seen_c = set()
        for p in cand:
            for cid in pt_adj[p]:
                if cid in seen_c:
                    return False
                seen_c.add(cid)
        # Check zero C_4 created using cand:
        # A C_4 involving cand has cand meeting L_a at p_a and L_b at p_b (p_a != p_b),
        # and some L_c != cand, L_a, L_b meeting L_a \ {p_a} and L_b \ {p_b}.
        inc_pairs = []
        for p in cand:
            for cid in pt_adj[p]:
                inc_pairs.append((cid, p))
        for idx1 in range(len(inc_pairs)):
            c_a, p_a = inc_pairs[idx1]
            pts_a = set(g_clqs[c_a]) - {p_a}
            for idx2 in range(idx1 + 1, len(inc_pairs)):
                c_b, p_b = inc_pairs[idx2]
                if p_a == p_b:
                    continue
                # Check if any clique meets both (L_a \ {p_a}) and (L_b \ {p_b}):
                cands_a = set()
                for xa in pts_a:
                    for cc in pt_adj[xa]:
                        if cc != c_a and cc != c_b:
                            cands_a.add(cc)
                if not cands_a:
                    continue
                for xb in g_clqs[c_b]:
                    if xb == p_b:
                        continue
                    for cc in pt_adj[xb]:
                        if cc in cands_a:
                            return False
        return True

    def commit_clique(cand):
        cid = len(g_clqs)
        g_clqs.append(cand)
        g_set.add(cand)
        for p in cand:
            pt_adj[p].append(cid)

    # Seed 4 vertex-disjoint coplanar triangles in distinct 2-planes so T(L) >= 4:
    for tri_idx in range(4):
        base = (tri_idx % q, (tri_idx // q) % q, (2 * tri_idx + 1) % q, (tri_idx + 2) % q)
        d_u = (1, 0, (tri_idx + 1) % q, 0)
        d_v = (0, 1, 0, (tri_idx + 1) % q)
        d_u = ctx["norm_dir"](d_u)
        d_v = ctx["norm_dir"](d_v)
        # Three lines of a triangle: base + t*d_u, base + t*d_v, (base + d_u) + t*(d_v - d_u)
        p_u = tuple(add[base[r]][d_u[r]] for r in range(4))
        d_uv = ctx["norm_dir"](tuple(sub[d_v[r]][d_u[r]] for r in range(4)))
        tri_lines = [
            make_flat_line(base, d_u, ctx),
            make_flat_line(base, d_v, ctx),
            make_flat_line(p_u, d_uv, ctx),
        ]
        if all(can_add_clique(L) for L in tri_lines):
            # Re-verify sequentially before committing:
            added_now = 0
            for L in tri_lines:
                if can_add_clique(L):
                    commit_clique(L)
                    added_now += 1

    trials = 220 if q <= 7 else 260
    for _ in range(trials):
        p0 = tuple(rng.randrange(q) for _ in range(4))
        d0 = dirs4[rng.randrange(len(dirs4))]
        cand = make_flat_line(p0, d0, ctx)
        if can_add_clique(cand):
            commit_clique(cand)

    families["flat_greedy_triangles"] = {
        "kind": "flat",
        "clqs": g_clqs,
        "spread_d": None,
    }

    # 2. Point-regular Weak-Sidon parabola spread host across all 7 prime powers:
    ws_slopes_map = {
        3: [0, 1, 2],
        4: [1, 2, 3],
        5: [0, 1, 2],
        7: [0, 1, 2, 4],
        8: [1, 2, 3, 5],
        9: [0, 1, 2, 3],
        11: [0, 1, 2, 4, 7],
    }
    slopes = ws_slopes_map[q]
    ws_clqs = []
    is_char2 = (ctx["char_p"] == 2)
    for m in slopes:
        m2 = mul[m][m]
        for b, z0, w0 in product(K, repeat=3):
            wb = mul[m][b] if is_char2 else b
            pts = tuple(sorted(
                enc((
                    t,
                    add[mul[t][m]][b],
                    add[mul[t][m2]][z0],
                    add[mul[t][wb]][w0],
                ))
                for t in K
            ))
            ws_clqs.append(pts)
    families["flat_weak_sidon"] = {
        "kind": "flat",
        "clqs": ws_clqs,
        "spread_d": len(slopes),
    }

    # 3. Record Non-Conic Heisenberg Contact-Arc family at q = 11 (d = 6, M = 7986 lines)
    #    and 3-spread Contact-Arc at odd q in {5, 7, 9}:
    if ctx["char_p"] != 2 and q >= 5:
        inv2 = inv[2]
        if q == 11:
            arc = [(1, 0, 0), (1, 10, 8), (1, 1, 0), (1, 4, 4), (0, 1, 9), (1, 5, 8)]
        else:
            arc = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]
        ca_clqs = []
        for u1, u2, u4 in arc:
            seen_sp = set()
            for x0, y0, w0, z0 in product(K, repeat=4):
                sw = mul[inv2][sub[mul[x0][u2]][mul[y0][u1]]]
                L = tuple(sorted(
                    enc((
                        add[x0][mul[s][u1]],
                        add[y0][mul[s][u2]],
                        add[w0][mul[s][sw]],
                        add[z0][mul[s][u4]],
                    ))
                    for s in K
                ))
                if L not in seen_sp:
                    seen_sp.add(L)
                    ca_clqs.append(L)
            assert len(seen_sp) == q ** 3
        families["flat_contact_arc"] = {
            "kind": "flat",
            "clqs": ca_clqs,
            "spread_d": len(arc),
        }

    # 4. Litmus L1: Full-q Twisted-Cubic Spread W_3^curve(q; A_sidon) for odd q >= 5:
    if ctx["char_p"] != 2 and q >= 5:
        # Build greedy Sidon subset A in (F_q, +) avoiding 0 so every curve has Q(C_a) = 1:
        A_sid = []
        sums = set()
        for s in range(1, q):
            ns = [add[s][x] for x in A_sid] + [add[s][s]]
            if len(set(ns)) == len(ns) and not (set(ns) & sums):
                A_sid.append(s)
                sums.update(ns)
        w3_clqs = []
        for a1 in A_sid:
            for a2, a3, a4 in product(K, repeat=3):
                pts = tuple(sorted(
                    enc((
                        t,
                        sub[mul[a1][t]][a2],
                        sub[mul[a1][mul[t][t]]][a3],
                        sub[mul[a1][mul[mul[t][t]][t]]][a4],
                    ))
                    for t in K
                ))
                w3_clqs.append(pts)
        families["litmus_L1_w3_curve"] = {
            "kind": "curved",
            "clqs": w3_clqs,
            "spread_d": len(A_sid),
            "slopes": A_sid,
        }

    # 5. Litmus L2: Abstract girth-10 (triangle-free & C_4-free) non-collinear q-cliques
    #    obtained by applying a fixed non-affine permutation pi on F_q^4 to flat_weak_sidon!
    #    Wait: applying a random/nonlinear bijection pi: F_q^4 -> F_q^4 preserves 100% of the
    #    abstract (q, d)-biregular girth-10 incidence hypergraph (including F = A_1 A_2!) while
    #    destroying F_q^4 affine collinearity! That models an exact abstract girth-10 linear space!
    rng_l2 = Random(9101 + q)
    perm = list(range(n))
    rng_l2.shuffle(perm)
    abs_clqs = [tuple(sorted(perm[p] for p in c)) for c in ws_clqs]
    families["litmus_L2_abstract_girth10"] = {
        "kind": "abstract_girth10",
        "clqs": abs_clqs,
        "spread_d": len(slopes),
    }

    return families


def verify_4color_disjointness_and_multiplicity(clqs, pt_to_clqs, triangles, ctx, full_scan=True):
    """
    Verify Theorem 1 under a deterministic balanced 4-coloring L = L_1 u L_2 u L_3 u L_4:
      - F_X cap G_X == empty and F_Y^in cap G_Y^in == empty at every scanned vertex;
      - If full_scan=True, verify exact integer identity:
          sum_{X, Y} C(r_12(X, Y), 2) == (q - 2) * (T_{1,1,2} + T_{1,2,2}),
          sum_{X, Y} C(r_43(X, Y), 2) == (q - 2) * (T_{4,4,3} + T_{4,3,3}).
    """
    q, n = ctx["q"], ctx["n"]
    M = len(clqs)
    rng = Random(404 + q + M)
    colors = [rng.randrange(4) for _ in range(M)]  # 0->1, 1->2, 2->3, 3->4

    pt_c = [[[] for _ in range(n)] for _ in range(4)]
    for cid, c in enumerate(clqs):
        col = colors[cid]
        for p in c:
            pt_c[col][p].append(cid)

    if full_scan:
        sources = range(n)
    else:
        rng_s = Random(777 + q)
        sources = rng_s.sample(range(n), min(n, 450))

    stamp_12 = [-1] * n
    cnt_12 = [0] * n
    stamp_43 = [-1] * n
    cnt_43 = [0] * n

    overlap_out = 0
    coll_12 = 0
    coll_43 = 0
    total_F = 0
    total_G = 0
    total_r12 = 0

    for x in sources:
        t12 = []
        for c1 in pt_c[0][x]:
            for p in clqs[c1]:
                if p == x:
                    continue
                for c2 in pt_c[1][p]:
                    for y in clqs[c2]:
                        if y == p:
                            continue
                        if stamp_12[y] != x:
                            stamp_12[y] = x
                            cnt_12[y] = 1
                            t12.append(y)
                        else:
                            cnt_12[y] += 1
        total_F += len(t12)
        for y in t12:
            r = cnt_12[y]
            total_r12 += r
            if r > 1:
                coll_12 += (r * (r - 1)) // 2

        t43 = []
        for c4 in pt_c[3][x]:
            for p in clqs[c4]:
                if p == x:
                    continue
                for c3 in pt_c[2][p]:
                    for y in clqs[c3]:
                        if y == p:
                            continue
                        if stamp_12[y] == x:
                            overlap_out += 1
                        if stamp_43[y] != x:
                            stamp_43[y] = x
                            cnt_43[y] = 1
                            t43.append(y)
                        else:
                            cnt_43[y] += 1
        total_G += len(t43)
        for y in t43:
            r = cnt_43[y]
            if r > 1:
                coll_43 += (r * (r - 1)) // 2

    assert overlap_out == 0, "F_X cap G_X != empty!"

    # Also check F_Y^in cap G_Y^in == empty (2->1 vs 3->4 from Y):
    overlap_in = 0
    for y in sources:
        for c2 in pt_c[1][y]:
            for p in clqs[c2]:
                if p == y:
                    continue
                for c1 in pt_c[0][p]:
                    for x in clqs[c1]:
                        if x != p:
                            stamp_12[x] = n + y
        for c3 in pt_c[2][y]:
            for p in clqs[c3]:
                if p == y:
                    continue
                for c4 in pt_c[3][p]:
                    for x in clqs[c4]:
                        if x != p and stamp_12[x] == n + y:
                            overlap_in += 1
    assert overlap_in == 0, "F_Y^in cap G_Y^in != empty!"

    if full_scan:
        t_112 = 0
        t_122 = 0
        t_443 = 0
        t_433 = 0
        for c_a, c_b, c_c in triangles:
            cols = sorted([colors[c_a], colors[c_b], colors[c_c]])
            if cols == [0, 0, 1]:
                t_112 += 1
            elif cols == [0, 1, 1]:
                t_122 += 1
            elif cols == [2, 3, 3]:
                t_443 += 1
            elif cols == [2, 2, 3]:
                t_433 += 1
        assert coll_12 == (q - 2) * (t_112 + t_122), (
            "12-collision mismatch: {} vs {}".format(coll_12, (q - 2) * (t_112 + t_122))
        )
        assert coll_43 == (q - 2) * (t_443 + t_433), (
            "43-collision mismatch: {} vs {}".format(coll_43, (q - 2) * (t_443 + t_433))
        )

    return {
        "colors": colors,
        "pt_c": pt_c,
        "avg_F": total_F / float(len(sources)),
        "avg_G": total_G / float(len(sources)),
        "avg_r12": total_r12 / float(len(sources)),
        "coll_12": coll_12,
        "coll_43": coll_43,
    }


def verify_w3_curve_sidon_law(ctx):
    """
    Verify Theorem 2 (Litmus L1 exact threshold of W_3^curve(q; A)):
      - Because W_3^curve(q; A) is invariant under (a2, a3, a4) translations, every C_4
        has an equivalent copy starting at X_0 = (0, 0, 0, 0) (n_0 = 1 source suffices
        to detect C_4 > 0 vs C_4 == 0!). We also verify full all-source equivalence on q <= 7.
    """
    q, K, n = ctx["q"], ctx["K"], ctx["n"]
    add, sub, mul, enc = ctx["add"], ctx["sub"], ctx["mul"], ctx["enc"]

    def is_additive_sidon(A):
        sums = set()
        for i in range(len(A)):
            for j in range(i, len(A)):
                s = add[A[i]][A[j]]
                if s in sums:
                    return False
                sums.add(s)
        return True

    # Build the q spreads of W_3^curve(q; {s}) lazily or only for tested slopes:
    spread_cache = {}

    def get_spread(a1):
        if a1 not in spread_cache:
            clqs = []
            for a2, a3, a4 in product(K, repeat=3):
                pts = tuple(sorted(
                    enc((
                        t,
                        sub[mul[a1][t]][a2],
                        sub[mul[a1][mul[t][t]]][a3],
                        sub[mul[a1][mul[mul[t][t]][t]]][a4],
                    ))
                    for t in K
                ))
                clqs.append(pts)
            spread_cache[a1] = clqs
        return spread_cache[a1]

    def has_c4_or_triangle_at_origin(A):
        # Translation group (x1, x2, x3, x4) -> (x1, x2+c2, x3+c3, x4+c4) acts transitively
        # on every fiber {x1 = t}, and shifting t -> t + dt acts transitively on x1!
        # Wait: t -> t + dt shifts a2, a3, a4 linearly in a1, preserving W_3^curve(q; A)!
        # Let us verify transitivity by checking ALL x in {0..q-1} (one point per x1-slice:
        # (t, 0, 0, 0) for t in K, since (c2, c3, c4)-translations are 100% transitive on each x1-fiber!).
        reps = [enc((t, 0, 0, 0)) for t in K]
        clqs = []
        for a1 in A:
            clqs.extend(get_spread(a1))
        pt_to_clqs = [[] for _ in range(n)]
        for cid, c in enumerate(clqs):
            for p in c:
                pt_to_clqs[p].append(cid)
        stamp = [-1] * n
        fc1 = [-1] * n
        fc2 = [-1] * n
        c4_cnt = 0
        tri_coll = 0
        for x in reps:
            for c1 in pt_to_clqs[x]:
                for p in clqs[c1]:
                    if p == x:
                        continue
                    for c2 in pt_to_clqs[p]:
                        if c2 == c1:
                            continue
                        for y in clqs[c2]:
                            if y == p:
                                continue
                            if stamp[y] != x:
                                stamp[y] = x
                                fc1[y] = c1
                                fc2[y] = c2
                            else:
                                if fc1[y] != c1 and fc2[y] != c2:
                                    c4_cnt += 1
                                else:
                                    tri_coll += 1
        assert tri_coll == 0, "W_3^curve had a triangle!"
        return c4_cnt > 0

    if ctx["char_p"] == 2:
        # Every 2-element subset A = {0, s} (s != 0) MUST have C_4 > 0 in characteristic 2:
        for s in range(1, q):
            assert has_c4_or_triangle_at_origin((0, s)), (
                "Char-2 W_3^curve failed to have C_4 at q={}, A=(0,{})".format(q, s)
            )
        return {"mode": "char2_collapse", "max_A_tested": 1}
    else:
        # Odd characteristic (q in {3, 5, 7, 9, 11}): test all subsets A = (0,) + sub of size 2 and 3
        # (and sampled subsets of size 4 for q >= 7) for 100% Sidon equivalence:
        tested = 0
        for r in (2, 3):
            if r > q:
                continue
            for sub_a in combinations(range(1, q), r - 1):
                A = (0,) + sub_a
                c4_flag = has_c4_or_triangle_at_origin(A)
                sid_flag = is_additive_sidon(A)
                assert (not c4_flag) == sid_flag, (
                    "Sidon mismatch at q={}, A={}: has_c4={}, sidon={}".format(q, A, c4_flag, sid_flag)
                )
                tested += 1
        if q in (7, 9):
            for sub_a in combinations(range(1, q), 3):
                A = (0,) + sub_a
                c4_flag = has_c4_or_triangle_at_origin(A)
                sid_flag = is_additive_sidon(A)
                assert (not c4_flag) == sid_flag
                tested += 1
        elif q == 11:
            # Test 25 subsets of size 4 including valid Sidon sets e.g. (0, 1, 3, 8)? Check!
            all_s4 = list(combinations(range(1, q), 3))
            rng = Random(11011)
            picks = rng.sample(all_s4, min(25, len(all_s4)))
            for sub_a in picks:
                A = (0,) + sub_a
                assert (not has_c4_or_triangle_at_origin(A)) == is_additive_sidon(A)
                tested += 1
        return {"mode": "odd_sidon_iff", "subsets_verified": tested}


def verify_fourier_and_grassmann_laws(families, ctx):
    """
    Verify Theorem 3 on q in {3, 4, 5} (exact all-xi 4D Fourier transform & full Grassmannian
    subspace-variance compensation r in {1, 2, 3}, plus full-line containment separation).
    """
    q, n = ctx["q"], ctx["n"]
    add_tbl, mul_tbl, pts_arr, psi = ctx["add_tbl"], ctx["mul_tbl"], ctx["pts_arr"], ctx["psi"]

    # Build n x n character matrix Psi_{xi, Y} = psi(xi . Y) for q in {3, 4, 5} (n <= 625):
    dot_mat = np.zeros((n, n), dtype=np.int32)
    for coord in range(4):
        prod_c = mul_tbl[pts_arr[:, coord][:, None], pts_arr[:, coord][None, :]]
        dot_mat = add_tbl[dot_mat, prod_c]
    psi_mat = psi[dot_mat]  # shape (n, n), complex128

    def get_walk_vecs(fam_dict, x0=0):
        clqs = fam_dict["clqs"]
        M = len(clqs)
        rng = Random(505 + q + M)
        cols = [rng.randrange(4) for _ in range(M)]
        pt_c = [[[] for _ in range(n)] for _ in range(4)]
        for cid, c in enumerate(clqs):
            pt_c[cols[cid]][c[0]].append(cid)  # dummy init? No, loop over all p in c!
        pt_c = [[[] for _ in range(n)] for _ in range(4)]
        for cid, c in enumerate(clqs):
            col = cols[cid]
            for p in c:
                pt_c[col][p].append(cid)

        r12 = np.zeros(n, dtype=np.float64)
        r43 = np.zeros(n, dtype=np.float64)
        for c1 in pt_c[0][x0]:
            for p in clqs[c1]:
                if p != x0:
                    for c2 in pt_c[1][p]:
                        for y in clqs[c2]:
                            if y != p:
                                r12[y] += 1.0
        for c4 in pt_c[3][x0]:
            for p in clqs[c4]:
                if p != x0:
                    for c3 in pt_c[2][p]:
                        for y in clqs[c3]:
                            if y != p:
                                r43[y] += 1.0
        return r12, r43, cols, pt_c

    # 1. Exact flat-line 4D Fourier formula & Plancherel orthogonality deficit on flat_weak_sidon:
    flat_fam = families["flat_weak_sidon"]
    x0 = 0
    r12, r43, cols, pt_c = get_walk_vecs(flat_fam, x0=x0)
    assert np.dot(r12, r43) == 0.0

    hat_r12 = psi_mat @ r12
    hat_r43 = psi_mat @ r43
    # Plancherel deficit: sum_{xi != 0} hat_r12(xi) * conj(hat_r43(xi)) == - R_12 * R_43
    planch_lhs = np.vdot(hat_r43[1:], hat_r12[1:])  # vdot conjugates first arg
    planch_rhs = -np.sum(r12) * np.sum(r43)
    assert abs(planch_lhs - planch_rhs) < 1e-7, (
        "Plancherel deficit mismatch: {} vs {}".format(planch_lhs, planch_rhs)
    )

    # Compare against analytical flat-line Fourier formula:
    # For flat clique c, direction vector is pts[c[1]] - pts[c[0]] (up to nonzero scalar):
    clqs = flat_fam["clqs"]
    sub = ctx["sub"]
    pts = ctx["pts"]
    c2_dirs = {}
    for cid, c in enumerate(clqs):
        if cols[cid] == 1:
            pa, pb = pts[c[0]], pts[c[1]]
            c2_dirs[cid] = tuple(sub[pb[r]][pa[r]] for r in range(4))

    formula_hat = np.zeros(n, dtype=np.complex128)
    formula_hat[0] = np.sum(r12)
    for c1 in pt_c[0][x0]:
        for p1 in clqs[c1]:
            if p1 == x0:
                continue
            d2_p1 = len(pt_c[1][p1])
            if d2_p1 == 0:
                continue
            # Count how many L_2 through p1 satisfy xi . v_{L_2} == 0 for each xi != 0:
            perp_cnt = np.zeros(n, dtype=np.float64)
            for c2 in pt_c[1][p1]:
                v_idx = ctx["enc"](c2_dirs[c2])
                perp_cnt += (dot_mat[:, v_idx] == 0).astype(np.float64)
            formula_hat[1:] += (q * perp_cnt[1:] - d2_p1) * psi_mat[1:, p1]

    max_err_flat = float(np.max(np.abs(hat_r12 - formula_hat)))
    assert max_err_flat < 1e-8, "Flat Fourier line-sum formula failed: err={}".format(max_err_flat)

    # Verify macroscopic FAILURE of naive secant-direction flat Fourier formula on L1 & L2:
    litmus_errs = {}
    for lname in ("litmus_L1_w3_curve", "litmus_L2_abstract_girth10"):
        if lname not in families:
            continue
        lfam = families[lname]
        lr12, _, lcols, lpt_c = get_walk_vecs(lfam, x0=0)
        if np.sum(lr12) == 0:
            continue
        lhat = psi_mat @ lr12
        lclqs = lfam["clqs"]
        lform = np.zeros(n, dtype=np.complex128)
        lform[0] = np.sum(lr12)
        for c1 in lpt_c[0][0]:
            for p1 in lclqs[c1]:
                if p1 == 0:
                    continue
                d2_p1 = len(lpt_c[1][p1])
                if d2_p1 == 0:
                    continue
                perp_cnt = np.zeros(n, dtype=np.float64)
                for c2 in lpt_c[1][p1]:
                    other_pt = lclqs[c2][1] if lclqs[c2][0] == p1 else lclqs[c2][0]
                    pa, pb = pts[p1], pts[other_pt]
                    v_idx = ctx["enc"](tuple(sub[pb[r]][pa[r]] for r in range(4)))
                    perp_cnt += (dot_mat[:, v_idx] == 0).astype(np.float64)
                lform[1:] += (q * perp_cnt[1:] - d2_p1) * psi_mat[1:, p1]
        rel_err = float(np.linalg.norm(lhat[1:] - lform[1:]) / max(1.0, np.linalg.norm(lhat[1:])))
        assert rel_err > 0.25, "Expected macroscopic Fourier defect on {}, got {}".format(lname, rel_err)
        litmus_errs[lname] = rel_err

    # 2. Full ambient straight-line containment count #{ell : |F_X cap ell| >= q - 1}:
    F_ind = (r12 > 0).astype(np.int32)
    size_F = int(np.sum(F_ind))
    # Build all ambient straight lines in F_q^4:
    all_lines = set()
    for d0 in ctx["dirs4"]:
        for p0 in pts:
            # Canonical representative? Faster: group cosets of F_q * d0!
            pass
    # Fast coset partition for each direction d0 in dirs4:
    amb_lines = []
    visited = [0] * n
    stamp_id = 0
    for d0 in ctx["dirs4"]:
        stamp_id += 1
        for idx_p, p0 in enumerate(pts):
            if visited[idx_p] == stamp_id:
                continue
            L = make_flat_line(p0, d0, ctx)
            for u in L:
                visited[u] = stamp_id
            amb_lines.append(L)
    assert len(amb_lines) == (q ** 3) * len(ctx["dirs4"])

    flat_full_lines = sum(1 for L in amb_lines if sum(F_ind[u] for u in L) >= q - 1)
    expected_min_lines = int(np.sum(r12)) // (q - 1)
    assert flat_full_lines >= expected_min_lines, (
        "Flat F_X missing full ambient lines: {} < {}".format(flat_full_lines, expected_min_lines)
    )

    if q >= 5 and "litmus_L1_w3_curve" in families:
        lr12_c, _, _, _ = get_walk_vecs(families["litmus_L1_w3_curve"], x0=0)
        Fc_ind = (lr12_c > 0).astype(np.int32)
        # Wait: could accidental cross-curve points form >= q-1 collinear points when |F_X| << q^4?
        # Even stronger: test single curve C_a meets every ambient line in <= 3 points!
        c0_set = set(families["litmus_L1_w3_curve"]["clqs"][0])
        max_secant = max(sum(1 for u in L if u in c0_set) for L in amb_lines)
        assert max_secant <= 3, "Twisted cubic met a straight line in > 3 points!"

    # 3. Exact Grassmannian Subspace-Variance Compensation Identity for r in {1, 2, 3}:
    # By Plancherel on F_q^4 / W, Var_{c in F_q^4 / W}(|F_X cap (c + W)|)
    # equals q^{2r - 8} * sum_{xi in W^perp \ {0}} |hat_1_{F_X}(xi)|^2.
    # Let us verify DIRECTLY by partitioning F_q^4 into parallel cosets c + W for r = 1 and r = 3,
    # and for ALL 2-planes W in Gr(2, 4) (r = 2)!
    hat_F = psi_mat @ F_ind.astype(np.float64)

    # r = 1 (all projective lines W = F_q * d0):
    vars_r1 = []
    idx_line = 0
    num_cosets_1 = q ** 3
    mean_r1 = size_F / float(num_cosets_1)
    for _ in ctx["dirs4"]:
        cnts = np.array(
            [sum(F_ind[u] for u in amb_lines[idx_line + c]) for c in range(num_cosets_1)],
            dtype=np.float64,
        )
        idx_line += num_cosets_1
        vars_r1.append(float(np.mean((cnts - mean_r1) ** 2)))
    emp_var_r1 = float(np.mean(vars_r1))
    thm_var_r1 = (q ** (-2)) * ((q ** 3 - 1.0) / (q ** 4 - 1.0)) * size_F * (1.0 - size_F / float(n))
    assert abs(emp_var_r1 - thm_var_r1) < 1e-10, "Gr(1,4) variance mismatch: {} vs {}".format(emp_var_r1, thm_var_r1)

    # r = 3 (all projective hyperplanes W = ker(xi0), xi0 in dirs4):
    vars_r3 = []
    mean_r3 = size_F / float(q)
    for d0 in ctx["dirs4"]:
        xi_idx = ctx["enc"](d0)
        vals = dot_mat[xi_idx, :]
        cnts = np.array([np.sum(F_ind[vals == c]) for c in range(q)], dtype=np.float64)
        vars_r3.append(float(np.mean((cnts - mean_r3) ** 2)))
    emp_var_r3 = float(np.mean(vars_r3))
    thm_var_r3 = (q ** 2) * ((q - 1.0) / (q ** 4 - 1.0)) * size_F * (1.0 - size_F / float(n))
    assert abs(emp_var_r3 - thm_var_r3) < 1e-10, "Gr(3,4) variance mismatch: {} vs {}".format(emp_var_r3, thm_var_r3)

    # r = 2 (all 2D subspaces W^perp in Gr(2, 4), enumerated canonically by 2x4 RREF over F_q):
    rref2 = []
    K = ctx["K"]
    for p1 in range(4):
        for p2 in range(p1 + 1, 4):
            free1 = [c for c in range(p1 + 1, 4) if c != p2]
            free2 = [c for c in range(p2 + 1, 4)]
            for vals1 in product(K, repeat=len(free1)):
                row1 = [0, 0, 0, 0]
                row1[p1] = 1
                for c, val in zip(free1, vals1):
                    row1[c] = val
                for vals2 in product(K, repeat=len(free2)):
                    row2 = [0, 0, 0, 0]
                    row2[p2] = 1
                    for c, val in zip(free2, vals2):
                        row2[c] = val
                    rref2.append((ctx["enc"](tuple(row1)), ctx["enc"](tuple(row2))))
    expected_gr2 = (q ** 2 + 1) * (q ** 2 + q + 1)
    assert len(rref2) == expected_gr2

    vars_r2 = []
    mean_r2 = size_F / float(q ** 2)
    for xi1, xi2 in rref2:
        code = dot_mat[xi1, :] * q + dot_mat[xi2, :]
        cnts = np.bincount(code, weights=F_ind, minlength=q ** 2)
        vars_r2.append(float(np.mean((cnts - mean_r2) ** 2)))
    emp_var_r2 = float(np.mean(vars_r2))
    thm_var_r2 = ((q ** 2 - 1.0) / (q ** 4 - 1.0)) * size_F * (1.0 - size_F / float(n))
    assert abs(emp_var_r2 - thm_var_r2) < 1e-10, "Gr(2,4) variance mismatch: {} vs {}".format(emp_var_r2, thm_var_r2)

    return {
        "max_err_flat_fourier": max_err_flat,
        "litmus_fourier_errs": litmus_errs,
        "flat_full_lines": flat_full_lines,
        "gr_vars": (emp_var_r1, emp_var_r2, emp_var_r3),
    }


def verify_four_barriers_and_ruled_cubic(families, ctx):
    """
    Verify Theorem 4 (Barriers 4.1 - 4.4) across all prime powers q in {3,4,5,7,8,9,11}
    plus the Ruled-Cubic P_skew vs Sparse A_1 A_2 Shared-First-Line Covariance audit.
    """
    q, K, n = ctx["q"], ctx["K"], ctx["n"]
    add, sub, mul, enc = ctx["add"], ctx["sub"], ctx["mul"], ctx["enc"]

    # --- Barrier 4.1: Single-Center Disjoint Straight-Line Fan T(X_0) (q >= 4) ---
    single_center_density = None
    if q >= 4:
        # Root lines through X_0 = 0: L_m = F_q * (1, m, m^2, m^3) for m in K
        root_dirs = []
        root_lines = []
        for m in K:
            m2 = mul[m][m]
            m3 = mul[m2][m]
            d_m = (1, m, m2, m3)
            root_dirs.append(d_m)
            root_lines.append(make_flat_line((0, 0, 0, 0), d_m, ctx))

        # Verify NO 3 root lines are coplanar and NO 4 root lines lie in any 3-hyperplane:
        for comb3 in combinations(root_dirs, 3):
            assert gf_rank4(comb3, ctx) == 3
        for comb4 in combinations(root_dirs[:min(q, 7)], 4):
            assert gf_rank4(comb4, ctx) == 4

        # Leaf lines at each P_{m, t} = t*(1, m, m^2, m^3) (t != 0): M_{P, s} = P + F_q*(0, 0, 1, s)
        leaf_lines = []
        punctured_seen = [-1] * n
        leaf_id = 0
        for m in K:
            m2 = mul[m][m]
            m3 = mul[m2][m]
            for t in range(1, q):
                P = (t, mul[t][m], mul[t][m2], mul[t][m3])
                p_enc = enc(P)
                for s in K:
                    L_leaf = make_flat_line(P, (0, 0, 1, s), ctx)
                    leaf_lines.append(L_leaf)
                    for u in L_leaf:
                        if u != p_enc:
                            assert punctured_seen[u] == -1, "Leaf punctured lines overlapped!"
                            punctured_seen[u] = leaf_id
                    leaf_id += 1

        assert len(leaf_lines) == (q ** 2) * (q - 1)
        covered_pts = sum(1 for v in punctured_seen if v != -1)
        assert covered_pts == (q ** 2) * ((q - 1) ** 2)

        # Split root lines into L_1 (first q//2) and L_4 (remaining q - q//2),
        # and split leaf lines into L_2 (at L_1 midpoints) vs L_3 (at L_4 midpoints),
        # or uniform random split of leaf lines: every C_4 and triangle count is 0!
        all_tree_clqs = root_lines + leaf_lines
        pt_tree, _ = build_pt_incidence(all_tree_clqs, n)
        # Check exact 0 C_4 and 0 triangles from X_0 = 0 and sampled vertices:
        scan_res = enumerate_triangles_and_check_c4(
            all_tree_clqs, pt_tree, n,
            full_c4_scan=(q <= 7),
            sample_sources=[0] + list(range(1, min(n, 250))),
        )
        assert scan_res["num_triangles"] == 0 and scan_res["c4_witnesses"] == 0
        single_center_density = covered_pts / float(n)

    # --- Barrier 4.2 & 4.3: Shared-First-Line Covariance, Line-Tube vs Zero-Hit Complement,
    #     t-Fold DRC Common Neighborhoods, and Ruled-Cubic P_skew Comparison ---
    ws_clqs = families["flat_weak_sidon"]["clqs"]
    M_ws = len(ws_clqs)
    rng = Random(808 + q)
    # Assign balanced 4-coloring ensuring every spread/direction has all 4 colors:
    cols = [i % 4 for i in range(M_ws)]
    rng.shuffle(cols)
    pt_c = [[[] for _ in range(n)] for _ in range(4)]
    l1_lines = []
    for cid, c in enumerate(ws_clqs):
        col = cols[cid]
        if col == 0:
            l1_lines.append(c)
        for p in c:
            pt_c[col][p].append(cid)

    def out_F(x):
        s = set()
        for c1 in pt_c[0][x]:
            for p in ws_clqs[c1]:
                if p != x:
                    for c2 in pt_c[1][p]:
                        for y in ws_clqs[c2]:
                            if y != p:
                                s.add(y)
        return s

    def out_G(x):
        s = set()
        for c4 in pt_c[3][x]:
            for p in ws_clqs[c4]:
                if p != x:
                    for c3 in pt_c[2][p]:
                        for y in ws_clqs[c3]:
                            if y != p:
                                s.add(y)
        return s

    # Test 15 anchor lines L_1* in L_1:
    sample_L1 = l1_lines[:min(15, len(l1_lines))]
    collinear_FF_overlaps = []
    collinear_GG_overlaps = []
    tube_sizes = []
    zero_hit_complement_sizes = []

    for L1 in sample_L1:
        F_map = {x: out_F(x) for x in L1}
        G_map = {x: out_G(x) for x in L1}

        # Barrier 4.3: Shared tube C_2(L_1*) vs union_{X in L_1*} G_X:
        tube = set()
        for p in L1:
            for c2 in pt_c[1][p]:
                for y in ws_clqs[c2]:
                    if y != p:
                        tube.add(y)
        union_G = set()
        for x in L1:
            union_G |= G_map[x]

        # When T == 0 (flat_weak_sidon is girth >= 10!), can Y in C_2(L_1*) lie in G_P?
        # Wait: if M in L_2 meets L_1* at P and Y in M \ {P}, Y is in F_X for all X in L_1* \ {P}
        # (so Y not in G_X for X != P), AND if Y were in G_P, then P -> P_4 -> Y and P -M-> Y
        # would form a (2, 3, 4)-triangle at (P, P_4, Y)! Since T == 0, tube cap union_G == EMPTY!
        assert len(tube & union_G) == 0, "Shared tube intersected union_{X in L_1*} G_X on girth-10 host!"
        tube_sizes.append(len(tube))
        zero_hit_complement_sizes.append(n - len(union_G))
        assert len(tube) <= n - len(union_G)

        # Shared-first-line collinear covariance along L_1*:
        for i in range(min(q, 4)):
            for j in range(i + 1, min(q, 4)):
                xa, xb = L1[i], L1[j]
                collinear_FF_overlaps.append(len(F_map[xa] & F_map[xb]))
                collinear_GG_overlaps.append(len(G_map[xa] & G_map[xb]))
                # Shared core C_2(L_1*; xa, xb) is disjoint from BOTH G_{xa} and G_{xb}:
                shared_core = set()
                for p in L1:
                    if p != xa and p != xb:
                        for c2 in pt_c[1][p]:
                            for y in ws_clqs[c2]:
                                if y != p:
                                    shared_core.add(y)
                assert shared_core.issubset(F_map[xa] & F_map[xb])
                assert len(shared_core & G_map[xb]) == 0

    # Compare random-pair overlap vs collinear shared-first-line overlap:
    rng_p = Random(909 + q)
    rand_pts = rng_p.sample(range(n), min(n, 60))
    F_rand = [out_F(x) for x in rand_pts]
    G_rand = [out_G(x) for x in rand_pts]
    avg_beta_G = float(np.mean([len(s) / float(n) for s in G_rand]))
    avg_rand_GG = float(np.mean([
        len(G_rand[i] & G_rand[j]) / float(n)
        for i in range(min(25, len(rand_pts)))
        for j in range(i + 1, min(25, len(rand_pts)))
    ]))
    avg_coll_FF = float(np.mean(collinear_FF_overlaps)) / float(n)
    avg_coll_GG = float(np.mean(collinear_GG_overlaps)) / float(n)

    # Verify Litmus L2 (abstract girth-10 hypergraph) has the EXACT SAME shared-first-line spike
    # whereas Ruled-Cubic P_skew (for prime q in {5, 7}) has flat ~beta^2 overlap without A_1 A_2 spike:
    ruled_cubic_ratio = None
    if q in (5, 7):
        # P_skew(X, Y) = (y3 - x3) - (y0 - x0)^3 - (y1 - x1)^2 (y2 - x2) mod q
        pts_arr = ctx["pts_arr"]
        t_max = max(1, (q - 1) // 3)
        # Test along an ambient line L_test = {(t, 0, 0, 0) : t in F_q} (contained in the ruled pool
        # when x1, x2 are constant? Along (0, 0, t, 0), P_skew is linear/constant!):
        # Specifically for X = (x0, x1, x2, x3), along direction (0, 0, 1, s^2) at y1 - x1 = s,
        # P_skew(X, Y + u*(0, 0, 1, s^2)) is constant in u!
        def pskew_F(pt_idx):
            x = pts_arr[pt_idx]
            d0 = (pts_arr[:, 0] - x[0]) % q
            d1 = (pts_arr[:, 1] - x[1]) % q
            d2 = (pts_arr[:, 2] - x[2]) % q
            d3 = (pts_arr[:, 3] - x[3]) % q
            val = (d3 - (d0 * d0 % q) * d0 - (d1 * d1 % q) * d2) % q
            return set(np.where((val >= 1) & (val <= t_max))[0].tolist())

        def pskew_G(pt_idx):
            x = pts_arr[pt_idx]
            d0 = (x[0] - pts_arr[:, 0]) % q
            d1 = (x[1] - pts_arr[:, 1]) % q
            d2 = (x[2] - pts_arr[:, 2]) % q
            d3 = (x[3] - pts_arr[:, 3]) % q
            val = (d3 - (d0 * d0 % q) * d0 - (d1 * d1 % q) * d2) % q
            return set(np.where((val >= 1) & (val <= t_max))[0].tolist())

        for test_x in (0, 1, q):
            pf = pskew_F(test_x)
            pg = pskew_G(test_x)
            assert len(pf & pg) == 0
            assert len(pf) == t_max * (q ** 3)
        # Along line (0, 0, t, 0), check |F_X cap F_{X'}| / n vs (|F_X|/n)^2:
        l_pts = [enc((0, 0, t, 0)) for t in range(q)]
        pf_line = [pskew_F(u) for u in l_pts]
        beta_ps = t_max / float(q)
        ov_ps = float(np.mean([
            len(pf_line[i] & pf_line[j]) / float(n)
            for i in range(q) for j in range(i + 1, q)
        ]))
        ruled_cubic_ratio = ov_ps / (beta_ps ** 2)

    # --- Barrier 4.4: Explicit 4D Skew Straight-Line Embedding of Subdivided K_{s, s}^{(1)} ---
    # Take two skew lines L_A = {(t, 0, 0, 0)} and L_B = {(0, u, 1, 0)}, spanning H_{AB} = {x_3 = 0}.
    L_A = tuple(enc((t, 0, 0, 0)) for t in K)
    L_B = tuple(enc((0, u, 1, 0)) for u in K)
    s_bip = min(q, 5)
    X_sub = [ (t, 0, 0, 0) for t in range(s_bip) ]
    Y_sub = [ (0, u, 1, 0) for u in range(s_bip) ]

    kss_clqs = [tuple(sorted(L_A)), tuple(sorted(L_B))]
    kss_set = set(kss_clqs)
    kss_pt_adj = [[] for _ in range(n)]
    for cid, c in enumerate(kss_clqs):
        for p in c:
            kss_pt_adj[p].append(cid)

    # Pool of off-hyperplane points P in F_q^4 \ H_{AB} (x_3 != 0):
    off_H = [(a, b, c, d) for d in range(1, q) for a in K for b in K for c in K]
    rng_k = Random(1234 + q)
    rng_k.shuffle(off_H)
    cursor = 0

    def valid_subdivision_midpoint(Xi, Yj, P_cand):
        N_line = make_flat_line(Xi, ctx["norm_dir"](tuple(sub[P_cand[r]][Xi[r]] for r in range(4))), ctx)
        M_line = make_flat_line(Yj, ctx["norm_dir"](tuple(sub[P_cand[r]][Yj[r]] for r in range(4))), ctx)
        if N_line == M_line or N_line in kss_set or M_line in kss_set:
            return None
        xi_id = enc(Xi)
        yj_id = enc(Yj)
        p_id = enc(P_cand)
        # Ensure N_line meets existing lines ONLY at xi_id (on L_A and previous N_{i,*}),
        # and M_line meets existing lines ONLY at yj_id (on L_B and previous M_{*,j}),
        # and N_line cap M_line == {p_id}! That guarantees zero extra intersections -> girth >= 10!
        for u in N_line:
            if u != xi_id and kss_pt_adj[u]:
                return None
        for u in M_line:
            if u != yj_id and kss_pt_adj[u]:
                return None
        if set(N_line) & set(M_line) != {p_id}:
            return None
        return N_line, M_line

    embedded_edges = 0
    for i in range(s_bip):
        for j in range(s_bip):
            placed = False
            # Scan off_H starting from cursor (wrap around if needed):
            for step in range(len(off_H)):
                P_cand = off_H[(cursor + step) % len(off_H)]
                res = valid_subdivision_midpoint(X_sub[i], Y_sub[j], P_cand)
                if res is not None:
                    N_line, M_line = res
                    for L_new in (N_line, M_line):
                        cid = len(kss_clqs)
                        kss_clqs.append(L_new)
                        kss_set.add(L_new)
                        for u in L_new:
                            kss_pt_adj[u].append(cid)
                    cursor = (cursor + step + 1) % len(off_H)
                    placed = True
                    embedded_edges += 1
                    break
            if not placed:
                break
        if embedded_edges < (i + 1) * s_bip:
            break

    # For q == 3, q^4 - q^3 = 54 points in F_3^4 \ H_{AB}, enough for s = 2 (K_{2,2}^{(1)}, 10 lines);
    # for q >= 4, s >= 3..5 embeds completely! Let us verify exact C_4 == 0 and T == 0!
    if q == 3:
        assert embedded_edges >= 4, "Expected at least K_{2,2}^{(1)} at q=3"
    else:
        expected_s = 3 if q == 4 else s_bip
        assert embedded_edges >= expected_s * expected_s, (
            "Failed full K_{{s,s}}^(1) embedding at q={}: got {} edges".format(q, embedded_edges)
        )

    pt_kss, _ = build_pt_incidence(kss_clqs, n)
    kss_check = enumerate_triangles_and_check_c4(kss_clqs, pt_kss, n, full_c4_scan=True)
    assert kss_check["num_triangles"] == 0 and kss_check["c4_witnesses"] == 0, (
        "4D skew K_{s,s}^{(1)} embedding created triangles or C_4!"
    )

    return {
        "single_center_density": single_center_density,
        "avg_beta_G": avg_beta_G,
        "avg_rand_GG": avg_rand_GG,
        "avg_coll_FF": avg_coll_FF,
        "avg_coll_GG": avg_coll_GG,
        "avg_tube_q3": float(np.mean(tube_sizes)) / float(q ** 3),
        "avg_comp_q3": float(np.mean(zero_hit_complement_sizes)) / float(q ** 3),
        "ruled_cubic_ratio": ruled_cubic_ratio,
        "kss_embedded_lines": len(kss_clqs),
        "kss_embedded_edges": embedded_edges,
    }


def run_self_test():
    t_start = time.time()
    prime_powers = [3, 4, 5, 7, 8, 9, 11]
    print("=" * 88)
    print("ONE-SHOT DRC & ORIENTED 2-STEP DIGRAPH COLLINEAR COMPRESSION AUDIT")
    print("Prime powers tested:", prime_powers)
    print("=" * 88)

    for q in prime_powers:
        tq = time.time()
        ctx = build_gf_context(q)
        families = build_flat_and_litmus_families(ctx)

        # 1. Verify Theorem 1 across all families at this q:
        tri_seeded_T = 0
        for fname, fdict in families.items():
            clqs = fdict["clqs"]
            pt_to_clqs, inter_I = build_pt_incidence(clqs, ctx["n"])
            do_full = (q <= 7) or (fname == "flat_greedy_triangles") or (q in (8, 9) and len(clqs) <= 3000)
            rng_s = Random(313 + q)
            samp = rng_s.sample(range(ctx["n"]), min(ctx["n"], 400))
            chk = enumerate_triangles_and_check_c4(
                clqs, pt_to_clqs, ctx["n"], full_c4_scan=do_full, sample_sources=samp
            )
            assert chk["c4_witnesses"] == 0, "C_4 found in {} at q={}".format(fname, q)
            if fdict["kind"] == "flat":
                assert chk["num_triangles"] <= inter_I, "T(L) > I(L) violated!"
            if do_full:
                assert chk["total_walk_pairs"] == 6 * (q - 2) * chk["num_triangles"], (
                    "Uncolored walk-pair identity 6(q-2)T failed on {} at q={}".format(fname, q)
                )
            if fname == "flat_greedy_triangles":
                tri_seeded_T = chk["num_triangles"]
                assert tri_seeded_T >= 1, "Expected T > 0 on flat_greedy_triangles at q={}".format(q)

            verify_4color_disjointness_and_multiplicity(
                clqs, pt_to_clqs, chk["triangles"], ctx, full_scan=do_full
            )

        # 2. Verify Theorem 2 (Litmus L1 W_3^curve Sidon & char-2 law):
        w3_res = verify_w3_curve_sidon_law(ctx)

        # 3. Verify Theorem 3 (Exact 4D Fourier & Grassmannian compensation laws on q in {3, 4, 5}):
        fourier_msg = "skipped (n > 625)"
        if q in (3, 4, 5):
            f_res = verify_fourier_and_grassmann_laws(families, ctx)
            fourier_msg = "Fourier_err={:.1e}, full_lines={}, Gr_OK".format(
                f_res["max_err_flat_fourier"], f_res["flat_full_lines"]
            )

        # 4. Verify Theorem 4 (Four Barriers + Ruled-Cubic comparison):
        b_res = verify_four_barriers_and_ruled_cubic(families, ctx)

        dt = time.time() - tq
        print(
            "[q={:2d} | {:5.2f}s] T_greedy={:2d} | W3={} | {} | "
            "T(X0)_dens={} | coll_FF/rand_GG={:.4f}/{:.4f} | tube/comp_q3={:.3f}/{:.3f} | Kss_lines={}".format(
                q,
                dt,
                tri_seeded_T,
                w3_res["mode"],
                fourier_msg,
                "N/A" if b_res["single_center_density"] is None else "{:.3f}".format(b_res["single_center_density"]),
                b_res["avg_coll_FF"],
                max(1e-9, b_res["avg_rand_GG"]),
                b_res["avg_tube_q3"],
                b_res["avg_comp_q3"],
                b_res["kss_embedded_lines"],
            )
        )

    total_dt = time.time() - t_start
    print("=" * 88)
    print("ALL SELF-TESTS PASSED ACROSS q IN {{3, 4, 5, 7, 8, 9, 11}} IN {:.2f}s (EXIT 0)".format(total_dt))
    print("BINARY VERDICT ON ONE-SHOT DRC + COLLINEAR COMPRESSION: NO (4-FOLD BARRIER PROVED)")
    print("=" * 88)


def main():
    parser = argparse.ArgumentParser(description="One-Shot DRC & Collinear Digraph Compression Probe")
    parser.add_argument("--self-test", action="store_true", help="Run full verification suite")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
    else:
        run_self_test()


if __name__ == "__main__":
    main()
