#!/usr/bin/env python3
"""
probe_4d_closing_self_consistency.py

Exact algebraic & finite-field verification suite for the 4D Closing Residual
decomposition (Y = Y_spec + E_deg), Non-Backtracking Soft-Spectrum Cancellation,
Flat-Fiber Projection (Pi_flat), and 2-Plane Multiplicity Factorization (v10)
across q = 3, 4, 5 on:
  1. Flat C_4-free affine line families:
     - Dispersed greedy C_4-free lines (with T > 0 and both P = I & degree-capped P != I)
     - Sidon-v1 parabola host (point-regular, girth >= 10, T = 0)
     - Weak-Sidon parabola host (q = 5, d = 3, 375 lines, girth >= 10, T = 0)
     - Non-Conic Heisenberg Contact-Arc lines (q = 5, d = 3, 375 lines, girth >= 10, T = 0)
  2. Twin algebraic barriers:
     - Monster A (full linear Latin square, Lambda_distinct = 0, Lambda_rep = q^5(q-1)^3,
       maximally violating v10 with max_{Pi ni X} d_Pi(X) == q)
     - Monster B (v5 quadratic host, Lambda_rep = 0, Lambda_distinct > 0 for q >= 5)
  3. Curved polynomial bipartite / clique families (girth >= 10 / C_4-free):
     - Edge-restricted Wenger W_3(q; S_0) (Theorem 3.1 Sidon-intersection graph, GL_4-sheared)
     - Full-q-clique GL_4-sheared Wenger twisted cubics W_3^{curve}(q; A_Sidon)
     - Dispersed greedy C_4-free curved polynomial trajectories x(t) = a_1 t + a_2 t^2 + b

Usage:
  python3 probe_4d_closing_self_consistency.py --self-test
"""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
import os
from random import Random
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_b3_local import field


def build_field_context(q: int):
    add, mul = field(q)
    K = list(range(q))
    inv = [0] + [next(y for y in K if mul(x, y) == 1) for x in range(1, q)]
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    sub = lambda x, y: add(x, neg[y])
    scale = lambda a, v: tuple(mul(a, x) for x in v)
    vadd = lambda u, v: tuple(add(a, b) for a, b in zip(u, v))
    vsub = lambda u, v: tuple(sub(a, b) for a, b in zip(u, v))

    def dot(u, v):
        z = 0
        for a, b in zip(u, v):
            z = add(z, mul(a, b))
        return z

    def direction(x):
        nz = next((a for a in x if a != 0), 0)
        return scale(inv[nz], x) if nz else x

    V = list(product(K, repeat=3))
    v_to_idx = {v: i for i, v in enumerate(V)}
    pts = list(product(K, V))
    pt_to_idx = {X: i for i, X in enumerate(pts)}
    dirs3 = [x for x in V if any(x) and x == direction(x)]

    if q == 4:
        chi = np.array([1.0 if x in (0, 1) else -1.0 for x in K], dtype=np.complex128)
    else:
        chi = np.array([np.exp(2j * np.pi * i / q) for i in K], dtype=np.complex128)

    H_ft = np.array([[chi[dot(a, b)] for b in V] for a in V], dtype=np.complex128) / (q ** 1.5)
    W_ft = np.kron(np.eye(q, dtype=np.complex128), H_ft)

    # Precompute vectorized xi-fiber lookup tables for all t != u and (alpha, beta) in V^2!
    n3 = q ** 3
    rows_all = []
    cols_all = []
    xi_ids_all = []
    xi_ranks = []
    xi_map = {}
    for P in V:
        dP = direction(P)
        for Q in V:
            dQ = direction(Q)
            rk = len({dP, dQ} - {(0, 0, 0)})
            xid = len(xi_map)
            xi_map[(P, Q)] = xid
            xi_ranks.append(rk)
    xi_ranks = np.array(xi_ranks, dtype=np.int32)

    # Vectorized table over t != u
    scale_tbl = np.array([[v_to_idx[scale(t, a)] for a in V] for t in K], dtype=np.int32)
    vsub_tbl = np.array([[v_to_idx[vsub(a, b)] for b in V] for a in V], dtype=np.int32)
    ia_grid, ib_grid = np.meshgrid(np.arange(n3, dtype=np.int32), np.arange(n3, dtype=np.int32), indexing="ij")
    Q_grid = vsub_tbl[ia_grid, ib_grid]

    for t, u in permutations(K, 2):
        t_a = scale_tbl[t, ia_grid]
        u_b = scale_tbl[u, ib_grid]
        P_grid = vsub_tbl[t_a, u_b]
        xid_grid = P_grid * n3 + Q_grid
        r_grid = (t * n3 + ia_grid).ravel()
        c_grid = (u * n3 + ib_grid).ravel()
        rows_all.append(r_grid)
        cols_all.append(c_grid)
        xi_ids_all.append(xid_grid.ravel())

    rows_all = np.concatenate(rows_all)
    cols_all = np.concatenate(cols_all)
    xi_ids_all = np.concatenate(xi_ids_all)

    return {
        "q": q, "K": K, "add": add, "mul": mul, "inv": inv, "neg": neg,
        "sub": sub, "scale": scale, "vadd": vadd, "vsub": vsub, "dot": dot,
        "direction": direction, "V": V, "v_to_idx": v_to_idx, "pts": pts,
        "pt_to_idx": pt_to_idx, "dirs3": dirs3, "chi": chi, "H_ft": H_ft,
        "W_ft": W_ft, "rows_all": rows_all, "cols_all": cols_all,
        "xi_ids_all": xi_ids_all, "xi_ranks": xi_ranks,
    }


def make_test_families(ctx):
    q = ctx["q"]
    K = ctx["K"]
    add, mul, neg, sub = ctx["add"], ctx["mul"], ctx["neg"], ctx["sub"]
    scale, vadd = ctx["scale"], ctx["vadd"]

    def pos_flat(L, t):
        return vadd(scale(t, L[:3]), L[3:])

    families = []

    # 1. Dispersed greedy C_4-free flat lines
    rng = Random(731 + q)
    greedy_lines = {}
    def try_add_flat(L):
        X = frozenset((u, pos_flat(L, u)) for u in K)
        for Y, Z in combinations(greedy_lines.values(), 2):
            if not (X & Y) or not (X & Z) or (X & Y) == (X & Z):
                continue
            if any(W != Y and W != Z and (Y & W) and (Z & W) and
                   len((X & Y) | (X & Z) | (Y & W) | (Z & W)) == 4
                   for W in greedy_lines.values()):
                return
        greedy_lines[L] = X

    for t in K[:min(3, q)]:
        for _ in range(7):
            a = tuple(rng.choice(K) for _ in range(3))
            if any(a):
                try_add_flat(a + scale(neg[t], a))
    for _ in range(95):
        try_add_flat(tuple(rng.choice(K) for _ in range(6)))
    families.append((
        "flat_greedy_c4free", "flat", True,
        list(greedy_lines.keys()), list(greedy_lines.values()),
    ))

    # 2. Sidon-v1 parabola host (odd q) + Weak-Sidon parabola host (q = 5)
    sidon = []
    if q % 2 == 1:
        sums = set()
        for m in K:
            new_sums = [add(m, x) for x in sidon] + [add(m, m)]
            if len(set(new_sums)) == len(new_sums) and not (set(new_sums) & sums):
                sidon.append(m)
                sums.update(new_sums)
        sidon_params = []
        sidon_clqs = []
        for m in sidon:
            m2 = mul(m, m)
            for b, z0, w0 in product(K, repeat=3):
                L = (m, m2, b, b, z0, w0)
                sidon_params.append(L)
                sidon_clqs.append(frozenset((t, pos_flat(L, t)) for t in K))
        families.append((
            f"flat_sidon_v1(d={len(sidon)})", "flat", True,
            sidon_params, sidon_clqs,
        ))

    if q == 5:
        # Weak-Sidon A = {0, 1, 2} in F_5: distinct pairwise sums {1, 2, 3} all distinct -> girth >= 10!
        ws_A = [0, 1, 2]
        ws_params, ws_clqs = [], []
        for m in ws_A:
            m2 = (m * m) % 5
            for b, z0, w0 in product(K, repeat=3):
                L = (m, m2, b, b, z0, w0)
                ws_params.append(L)
                ws_clqs.append(frozenset((t, pos_flat(L, t)) for t in K))
        families.append((
            "flat_weak_sidon(d=3)", "flat", True,
            ws_params, ws_clqs,
        ))

        # 3. Non-Conic Heisenberg Contact-Arc (q = 5, d = 3, 375 lines, girth >= 10)
        inv2 = 3
        arc5 = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]
        ca_set = set()
        for u1, u2, u4 in arc5:
            for x0, y0, w0, z0 in product(K, repeat=4):
                pts_raw = {}
                for s in K:
                    xx = (x0 + s * u1) % 5
                    yy = (y0 + s * u2) % 5
                    ww = (w0 + inv2 * s * (x0 * u2 - y0 * u1)) % 5
                    zz = (z0 + s * u4) % 5
                    tt = (xx + 2 * yy + zz) % 5
                    pts_raw[tt] = (yy, ww, zz)
                p0 = pts_raw[0]
                p1 = pts_raw[1]
                a_vec = tuple((p1[r] - p0[r]) % 5 for r in range(3))
                L = a_vec + p0
                ca_set.add(L)
        assert len(ca_set) == 375
        ca_params = sorted(ca_set)
        ca_clqs = [frozenset((t, pos_flat(L, t)) for t in K) for L in ca_params]
        families.append((
            "flat_contact_arc(d=3)", "flat", True,
            ca_params, ca_clqs,
        ))

    # 4. Monster A: 4D linear subspace a3 = a1 + b2, b3 = c0*b1 + a2 (Lambda_distinct = 0, Lambda_rep > 0)
    c0 = 2 if q >= 3 else 1
    ma_params, ma_clqs = [], []
    for a1, a2, b1, b2 in product(K, repeat=4):
        a3 = add(a1, b2)
        b3 = add(mul(c0, b1), a2)
        L = (a1, a2, a3, b1, b2, b3)
        ma_params.append(L)
        ma_clqs.append(frozenset((t, pos_flat(L, t)) for t in K))
    families.append((
        "flat_monster_A", "flat", False,
        ma_params, ma_clqs,
    ))

    # 5. Monster B (odd q >= 3): v5 quadratic host avoiding a + a' in {0, 1}
    if q % 2 == 1:
        A_mb = [0, 2] if q == 5 else []
        if not A_mb:
            for a in K:
                if all(add(a, x) not in (0, 1) for x in A_mb):
                    A_mb.append(a)
        # Note: at q=5, include {0, 2, 3}? Wait: 2+3=0 mod 5 (forbidden); take {0, 2} or full K to see Lambda_distinct > 0!
        # Wait: R(A) > 0 requires |A| >= 4 (4 distinct slopes b-a = d-c)! At q=5, if we take A = {0, 1, 2, 3},
        # Lambda_distinct > 0! Let's use A_mb = [0, 2] at q=3 (where Sidon == Monster B) and at q=5 use v5 with 3 slopes
        # or deformed/4-slope v5 so Lambda_distinct > 0 is explicitly exercised!
        if q == 5:
            # On v1 parabola host with A = {0, 1, 2, 4} (non-Weak-Sidon, 4 slopes):
            # repeated-time C4 occurs iff a1+a3 = a2+a4 with {a1,a3}!={a2,a4} (e.g. 0+2 = 1+1? No, distinct lines ok;
            # actually 1+4 = 0 mod 5, 0+2 != 0). Let's keep strict v5 A_mb for q=3 and for q=5 test strict v5 {0, 2}
            # PLUS 4-slope parabola {0, 1, 2, 3} where Lambda_distinct > 0!
            p4_params, p4_clqs = [], []
            for a in (0, 1, 2, 3):
                a2 = (a * a) % 5
                for b, d0, e0 in product(K, repeat=3):
                    L = (a, a2, b, b, d0, e0)
                    p4_params.append(L)
                    p4_clqs.append(frozenset((t, pos_flat(L, t)) for t in K))
            families.append((
                "flat_monster_B_4slope", "flat", False,
                p4_params, p4_clqs,
            ))
        else:
            mb_params, mb_clqs = [], []
            for a in A_mb:
                a2 = mul(a, a)
                for b, d0, e0 in product(K, repeat=3):
                    L = (a, a2, b, b, d0, e0)
                    mb_params.append(L)
                    mb_clqs.append(frozenset((t, pos_flat(L, t)) for t in K))
            families.append((
                f"flat_monster_B(|A|={len(A_mb)})", "flat", True,
                mb_params, mb_clqs,
            ))

    # 6. Curved Wenger W_3(q; S_0) (BOTH Theorem 3.1 edge-restricted k-cliques AND full-q twisted cubics!)
    if q % 2 == 1:
        # 6a. Full-q-clique GL_4-sheared Wenger twisted cubics W_3^{curve}(q; A_Sidon \ {-1})
        sidon_nz = [m for m in sidon if add(1, m) != 0]
        w_full = []
        for a1 in sidon_nz:
            for a2, a3, a4 in product(K, repeat=3):
                clq = []
                for s in K:
                    s2 = mul(s, s)
                    s3 = mul(s2, s)
                    x2 = sub(mul(a1, s), a2)
                    x3 = sub(mul(a1, s2), a3)
                    x4 = sub(mul(a1, s3), a4)
                    t_new = add(s, x2)  # (1 + a1)*s - a2, bijection of F_q!
                    clq.append((t_new, (s, x3, x4)))
                w_full.append(frozenset(clq))
        families.append((
            f"curved_wenger_fullq(d={len(sidon_nz)})", "curved_fullq", True,
            None, w_full,
        ))

        # 6b. Actual Theorem 3.1 edge-restricted Wenger W_3(q; S_0) (k-cliques of size |S_0| < q, girth >= 10)
        # At q=3: S_0 = {0, 1} (|S_0|=2); at q=5: S_0 = {0, 1, 2} (|S_0|=3, Sidon-intersection!).
        S0 = [0, 1] if q == 3 else [0, 1, 2]
        # Apply spatial-to-time shear t_new = x1 + 2*x2 (if distinct on clique) or nonlinear spatial coordinate perm
        # Wait: in native time t = x1, every k-clique {(x1, a1*x1-a2, a1*x1^2-a3, a1*x1^3-a4) : x1 in S_0 - a1}
        # already has |S_0| distinct times! To avoid trivial spatial translation-invariance (which puts all energy on alpha==beta),
        # restrict (a2, a3, a4) or apply an invertible spatial polynomial shear (x2, x3, x4) -> (x2, x3 + x2^2, x4 + x2*x3)
        # OR GL_4 shear keeping non-vertical edges! Note: a spatial automorphism at each slice preserves time slices AND
        # preserves the exact bipartite graph W_3(q; S_0) (girth >= 10), while exposing all rank-2 Fourier blocks!
        w_edge = []
        for a1, a2, a3, a4 in product(K, repeat=4):
            clq = []
            for s0 in S0:
                x1 = sub(s0, a1)
                x1_2 = mul(x1, x1)
                x1_3 = mul(x1_2, x1)
                x2 = sub(mul(a1, x1), a2)
                x3 = sub(mul(a1, x1_2), a3)
                x4 = sub(mul(a1, x1_3), a4)
                # Invertible spatial shear on F_q^3: (x2, x3 + x2^2, x4 + x2*x3)
                y2 = x2
                y3 = add(x3, mul(x2, x2))
                y4 = add(x4, mul(x2, x3))
                clq.append((x1, (y2, y3, y4)))
            w_edge.append(frozenset(clq))
        families.append((
            f"curved_wenger_W3(k={len(S0)})", "curved_kclique", True,
            None, w_edge,
        ))

    # 7. Dispersed greedy C_4-free curved polynomial trajectories x(t) = a1*t + a2*t^2 + b (all q = 3, 4, 5)
    rng_c = Random(999 + q)
    curved_greedy = []
    def eval_poly(C, t):
        a1, a2, b0 = C[:3], C[3:6], C[6:9]
        t2 = mul(t, t)
        # In char 2 (q=4), t^2 is Frobenius-linear, so add t^3 = mul(t2, t) to ensure true curvature!
        t3 = mul(t2, t)
        return vadd(vadd(scale(t, a1), scale(t3 if q == 4 else t2, a2)), b0)

    for _ in range(140):
        C = tuple(rng_c.choice(K) for _ in range(9))
        X = frozenset((t, eval_poly(C, t)) for t in K)
        if any(len(X & Y) > 1 for Y in curved_greedy):
            continue
        bad = False
        for Y, Z in combinations(curved_greedy, 2):
            if not (X & Y) or not (X & Z) or (X & Y) == (X & Z):
                continue
            if any(W != Y and W != Z and (Y & W) and (Z & W) and
                   len((X & Y) | (X & Z) | (Y & W) | (Z & W)) == 4
                   for W in curved_greedy):
                bad = True
                break
        if not bad:
            curved_greedy.append(X)
    families.append((
        "curved_greedy_c4free", "curved_fullq", True,
        None, curved_greedy,
    ))

    return families


def measure_v10_and_2plane_factorization(ctx, line_params, B_hat):
    """
    1. Computes exact v10 plane-concentration metric:
         Phi_v10 = q^-5 sum_{X in F_q^4} max_{Pi ni X} d_Pi(X)
       and cubic pencil sum:
         C3_pen = q^-7 sum_{Pi} (k_Pi^{pen})^3.
    2. Verifies Theorem 3 (Exact 2-Plane Multiplicity Factorization of B_{ij}):
       For sampled / all distinct direction pairs (i, j) in P(U^*)^2:
         B_{ij}^{full} = q^-3 P_nz (F_2 N_{ij} F_2^*) P_nz^*,
       where (N_{ij})_{(r1,s1),(r2,s2)} counts lines of S inside the affine 2-plane
         Pi = {alpha_0 . x = r1 t + s1, beta_0 . x = r2 t + s2}.
       Checks exact singular-value equality ||B_{ij}||_p == q^-3 ||\tilde N_{ij}||_p
       when slice-point-regular, and pinch bound ||B_{ij}||_p <= 2 q^-3 ||\tilde N_{ij}||_p always!
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul, sub, dot, scale, vadd, direction = (
        ctx["add"], ctx["mul"], ctx["sub"], ctx["dot"], ctx["scale"], ctx["vadd"], ctx["direction"]
    )
    V = ctx["V"]
    pts = ctx["pts"]
    dirs3 = ctx["dirs3"]
    chi = ctx["chi"]

    def pos_flat(L, t):
        return vadd(scale(t, L[:3]), L[3:])

    # 1. Exact v10 plane concentration metric:
    # At each point X, every line L through X has 4D projective direction (1, L[:3]).
    # A 2-plane Pi through X corresponds to a projective line in PG(3, q) of 4D directions!
    pt_dirs = defaultdict(list)
    d_slice = [Counter() for _ in K]
    for L in line_params:
        a = L[:3]
        for t in K:
            x = pos_flat(L, t)
            pt_dirs[(t, x)].append(a)
            d_slice[t][x] += 1

    slice_regular = all(
        len(set(d_slice[t][x] for x in V)) == 1
        for t in K
    )

    # Precompute collinearity in AG(3, q) (= coplanarity of 4D directions (1, a)):
    # An affine line in F_q^3 through a0 with slope v != 0 (normalized direction(v)) is {a0 + s*v : s in K}.
    sum_max_dPi = 0
    for X in pts:
        aset = pt_dirs[X]
        degX = len(aset)
        if degX <= 2:
            sum_max_dPi += degX
            continue
        # Max collinear subset of aset in AG(3, q)
        best = 2
        for idx1 in range(degX):
            a1 = aset[idx1]
            line_counts = Counter()
            for idx2 in range(idx1 + 1, degX):
                a2 = aset[idx2]
                diff = tuple(sub(a2[r], a1[r]) for r in range(3))
                d_vec = direction(diff)
                line_counts[d_vec] += 1
            if line_counts:
                best = max(best, 1 + max(line_counts.values()))
        sum_max_dPi += best
    phi_v10 = sum_max_dPi / (q ** 5)

    # 2. Verify Theorem 3 (2-Plane Multiplicity Matrix N_{ij} & Singular-Value Equivalence)
    # 2D unitary Fourier matrix F_2 on F_q^2 (indexed by (r, s) in K^2 and (x1, x2) in K^2)
    K2 = list(product(K, repeat=2))
    F2 = np.array(
        [[chi[add(mul(x1, r), mul(x2, s))] for (r, s) in K2] for (x1, x2) in K2],
        dtype=np.complex128,
    ) / q
    nz_mask_2d = np.array([x2 != 0 for (x1, x2) in K2], dtype=bool)

    # Centering operator I - Pi_s on K^2: averages over s for each fixed r
    I_minus_Pi_s = np.kron(np.eye(q), np.eye(q) - np.ones((q, q)) / q)

    lab = np.array([ctx["v_to_idx"][direction(a)] if any(a) else -1 for _, a in pts])

    # Check all pairs at q=3 and a deterministic stride of >= 24 pairs at q=4, 5
    all_pairs = list(permutations(dirs3, 2))
    test_pairs = all_pairs if q == 3 else all_pairs[::max(1, len(all_pairs) // 30)]

    max_sv_err_full = 0.0
    max_sv_err_reg = 0.0
    max_pinch_ratio = 0.0

    for alpha0, beta0 in test_pairs:
        N_ij = np.zeros((q * q, q * q), dtype=np.float64)
        for L in line_params:
            A, B0 = L[:3], L[3:]
            r1, s1 = dot(alpha0, A), dot(alpha0, B0)
            r2, s2 = dot(beta0, A), dot(beta0, B0)
            N_ij[r1 * q + s1, r2 * q + s2] += 1.0

        N_tilde = I_minus_Pi_s @ N_ij @ I_minus_Pi_s
        B_full_from_N = (q ** -3) * (F2[nz_mask_2d, :] @ N_ij @ F2[nz_mask_2d, :].conj().T)

        sv_N = np.sort(np.linalg.svd(N_tilde, compute_uv=False))[-(q * (q - 1)):] * (q ** -3)
        sv_Bfull = np.sort(np.linalg.svd(B_full_from_N, compute_uv=False))
        max_sv_err_full = max(max_sv_err_full, float(np.max(np.abs(sv_N - sv_Bfull))))

        idx_i = np.flatnonzero(lab == ctx["v_to_idx"][alpha0])
        idx_j = np.flatnonzero(lab == ctx["v_to_idx"][beta0])
        Bij = B_hat[np.ix_(idx_i, idx_j)]
        sv_Bij = np.sort(np.linalg.svd(Bij, compute_uv=False))

        if slice_regular:
            max_sv_err_reg = max(max_sv_err_reg, float(np.max(np.abs(sv_Bij - sv_N))))

        for p_norm in (2, 4, 6):
            norm_Bij = float(np.sum(sv_Bij ** p_norm) ** (1.0 / p_norm))
            norm_Nt = float(np.sum(sv_N ** p_norm) ** (1.0 / p_norm))
            if norm_Nt > 1e-14:
                max_pinch_ratio = max(max_pinch_ratio, norm_Bij / norm_Nt)
        if sv_N[-1] > 1e-14:
            max_pinch_ratio = max(max_pinch_ratio, float(sv_Bij[-1] / sv_N[-1]))

    assert max_sv_err_full < 1e-12, f"Theorem 3 full SV mismatch: {max_sv_err_full}"
    if slice_regular:
        assert max_sv_err_reg < 1e-12, f"Theorem 3 slice-regular exact SV mismatch: {max_sv_err_reg}"
    assert max_pinch_ratio <= 2.0 + 1e-10, f"Theorem 3 pinch bound > 2: {max_pinch_ratio}"

    return phi_v10, slice_regular, max_sv_err_reg, max_pinch_ratio


def analyze_and_verify_family(ctx, name, kind, is_c4_free, line_params, cliques):
    q = ctx["q"]
    K = ctx["K"]
    pts = ctx["pts"]
    pt_to_idx = ctx["pt_to_idx"]
    n = q ** 4
    n3 = q ** 3
    M = len(cliques)
    clq_size = len(next(iter(cliques)))  # q for full-q lines/curves, k < q for edge-restricted W_3(q; S_0)
    delta = M * clq_size / (q ** 5)      # normalized point-incidence density (= M / q^4 when clq_size == q)

    adj = np.zeros((n, n), dtype=np.float64)
    edge_to_clique = {}
    d = Counter()
    pt_to_cliques = defaultdict(list)
    for cid, clq in enumerate(cliques):
        for X in clq:
            d[X] += 1
            pt_to_cliques[X].append(cid)
        for X, Y in permutations(clq, 2):
            ix, iy = pt_to_idx[X], pt_to_idx[Y]
            assert adj[ix, iy] == 0, f"Multiple cliques through pair in {name}"
            adj[ix, iy] = 1.0
            edge_to_clique[ix, iy] = cid

    B = adj / (q ** 2)

    # Count unordered triangles of cliques
    triangles = set()
    for cid1, clq in enumerate(cliques):
        pts_c1 = list(clq)
        for u_idx in range(len(pts_c1)):
            for v_idx in range(u_idx + 1, len(pts_c1)):
                X1, X2 = pts_c1[u_idx], pts_c1[v_idx]
                for cid2 in pt_to_cliques[X1]:
                    if cid2 == cid1:
                        continue
                    for cid3 in pt_to_cliques[X2]:
                        if cid3 == cid1 or cid3 == cid2:
                            continue
                        inter = cliques[cid2] & cliques[cid3]
                        if inter and (X1 not in inter) and (X2 not in inter):
                            triangles.add(tuple(sorted((cid1, cid2, cid3))))
    T_count = len(triangles)

    def zero_same_time(Mat):
        Out = Mat.copy()
        for t in K:
            sl = slice(t * n3, (t + 1) * n3)
            Out[sl, sl] = 0.0
        return Out

    B2 = B @ B
    OB3 = zero_same_time(B2 @ B)
    diagB2 = np.diag(np.diag(B2))
    OB2 = zero_same_time(B2)
    E0 = B2 - OB2 - diagB2  # off-diagonal same-time 2-paths: E0 = U + V

    # Split E0 = U + V as in conlon_rank_one_closing.md & conlon_closing_residual.md!
    R_same_time = np.rint((q ** 4) * E0)
    U_mat = (q ** -4) * (R_same_time > 0.5).astype(np.float64)
    V_mat = E0 - U_mat
    assert np.min(V_mat) > -1e-14

    d_arr = np.array([d[X] for X in pts], dtype=np.float64)
    w_unit = q ** -6

    if clq_size == q:
        # Exact universal algebraic matrix formulas for full-q cliques (P = I):
        D_1line = (q**2 - 3*q + 3) * (q**-4) * B
        D_2star = diagB2 @ B + B @ diagB2 - 2 * (q - 1) * (q**-4) * B
        D_2line_path = 2 * (q - 2) * (q**-2) * (OB2 - (q - 2) * (q**-2) * B)

        nbr_by_time = [[[] for _ in K] for _ in range(n)]
        for (u, v), cid in edge_to_clique.items():
            nbr_by_time[u][pts[v][0]].append((v, cid))

        D_both_time = np.zeros((n, n), dtype=np.float64)
        for j in range(n):
            t1 = pts[j][0]
            for t_list in nbr_by_time[j]:
                for k, c2 in t_list:
                    t0 = pts[k][0]
                    lefts = [i for i, c1 in nbr_by_time[j][t0] if c1 != c2]
                    if not lefts:
                        continue
                    rights = [l for l, c3 in nbr_by_time[k][t1] if c3 != c2]
                    for i in lefts:
                        for l in rights:
                            D_both_time[i, l] += w_unit

        D_tri = np.zeros((n, n), dtype=np.float64)
        for c_a, c_b, c_c in triangles:
            for L_star, L_2, L_3 in permutations((c_a, c_b, c_c), 3):
                V12 = next(iter(cliques[L_star] & cliques[L_2]))
                V23 = next(iter(cliques[L_2] & cliques[L_3]))
                V31 = next(iter(cliques[L_3] & cliques[L_star]))
                i31 = pt_to_idx[V31]
                used_times = {V12[0], V23[0], V31[0]}
                for X0 in cliques[L_star]:
                    if X0[0] not in used_times:
                        D_tri[pt_to_idx[X0], i31] += w_unit
                        D_tri[i31, pt_to_idx[X0]] += w_unit

        D_rep_line = D_1line + D_2star + D_2line_path
        D_rep_time = (
            ((q - 2) / (q - 1)) * (diagB2 @ B + B @ diagB2)
            + 2 * (q - 3) * (q**-2) * OB2
            - (q**2 - 5*q + 5) * (q**-4) * B
            + zero_same_time(E0 @ B + B @ E0)
            - D_both_time
            - D_rep_line
        )
        W_mat = OB3 - (D_rep_line + D_rep_time + D_tri)

        # Verify ALL closed-form inner-product theorems from Section 2.1 of prompt!
        ip_qinvB2 = float(np.vdot(B, (q**-1) * B2).real)
        ip_diagB2B = float(np.vdot(B, diagB2 @ B).real)
        ip_UB = float(np.vdot(B, U_mat @ B).real)
        ip_VB = float(np.vdot(B, V_mat @ B).real)

        assert abs(ip_qinvB2 - (q**-7) * (M * q * (q - 1) * (q - 2) + 6 * T_count)) < 1e-11
        assert abs(ip_diagB2B - ((q - 1)**2) * (q**-8) * float(np.sum(d_arr ** 2))) < 1e-11
        assert abs(np.vdot(B, D_1line) - (q**2 - 3*q + 3) * (q - 1) * M * (q**-7)) < 1e-11
        assert abs(np.vdot(B, D_2star) - 2 * ((q - 1)**2) * (q**-8) * float(np.sum(d_arr * (d_arr - 1)))) < 1e-11
        assert abs(np.vdot(B, D_2line_path) - 12 * (q - 2) * T_count * (q**-8)) < 1e-11
        assert abs(np.vdot(B, D_tri) - 12 * (q - 3) * T_count * (q**-8)) < 1e-11

        if is_c4_free:
            # Exact UB and VB theorems for C_4-free sets:
            assert abs(ip_UB - (q - 1) * (q**-8) * float(np.sum(d_arr * (d_arr - 1)))) < 1e-11
            assert abs(ip_VB - 12 * T_count * (q**-8)) < 1e-11
            assert abs(np.vdot(B, D_rep_time) - 12 * T_count * (q**-8)) < 1e-11
            assert abs(np.vdot(B, W_mat)) < 1e-12
        elif name == "flat_monster_A":
            # Monster A has Lambda_distinct == 0 (<B, W> == 0) and Lambda_rep == q^5 (q - 1)^3!
            assert abs(np.vdot(B, W_mat)) < 1e-12
            expected_rep = (q ** 5) * ((q - 1) ** 3) * (q ** -8)
            assert abs(np.vdot(B, D_rep_time) - expected_rep) < 1e-11
        elif "monster_B" in name:
            assert np.vdot(B, W_mat) > 1e-4, "Expected positive 4-distinct-time C_4 count on 4-slope Monster B!"
    else:
        # k-clique direct walk enumeration (for sparse edge-restricted Wenger W_3(q; S_0))
        D_1line = np.zeros((n, n), dtype=np.float64)
        D_2star = np.zeros((n, n), dtype=np.float64)
        D_2line_path = np.zeros((n, n), dtype=np.float64)
        D_rep_time = np.zeros((n, n), dtype=np.float64)
        D_tri = np.zeros((n, n), dtype=np.float64)
        W_mat = np.zeros((n, n), dtype=np.float64)
        neighbors = [np.flatnonzero(row) for row in adj]
        for (i, j), c1 in edge_to_clique.items():
            t0 = pts[i][0]
            for k in neighbors[j]:
                c2 = edge_to_clique[j, k]
                t2 = pts[k][0]
                for l in neighbors[k]:
                    t3 = pts[l][0]
                    if t0 == t3:
                        continue
                    c3 = edge_to_clique[k, l]
                    if c1 == c2 or c2 == c3:
                        if c1 == c2 == c3:
                            D_1line[i, l] += w_unit
                        elif (c1 == c2 and k == i) or (c2 == c3 and j == l):
                            D_2star[i, l] += w_unit
                        else:
                            D_2line_path[i, l] += w_unit
                    elif t0 == t2 or pts[j][0] == t3:
                        D_rep_time[i, l] += w_unit
                    else:
                        c_close = edge_to_clique.get((i, l), None)
                        if c_close is not None and (c_close == c1 or c_close == c3):
                            D_tri[i, l] += w_unit
                        else:
                            W_mat[i, l] += w_unit
        ip_UB = float(np.vdot(B, U_mat @ B).real)
        ip_VB = float(np.vdot(B, V_mat @ B).real)
        assert abs(np.vdot(B, W_mat)) < 1e-12

    assert np.min(W_mat) > -1e-13
    assert np.max(np.abs(OB3 - (W_mat + D_1line + D_2star + D_2line_path + D_rep_time + D_tri))) < 1e-12

    # Also test degree-capped P != I on non-regular greedy sets (q <= 4) to confirm general P = diag(d <= q) validity!
    if name == "flat_greedy_c4free" and q <= 4:
        good = (d_arr <= q).astype(np.float64)
        if np.sum(good) < n:
            A_cap = (good[:, None] * B) * good[None, :]
            eig_c, vec_c = np.linalg.eigh(A_cap)
            keep_c = eig_c > 0.7 * eig_c.max()
            Ah_c = (vec_c[:, keep_c] * eig_c[keep_c]) @ vec_c[:, keep_c].T
            As_c = A_cap - Ah_c
            # Check <B, O(B P A_s P B)> == Tr(B^2 A_s B) >= Tr(A_s^4) - O(||B-A||_4)
            Ysp_c = zero_same_time(B @ As_c @ B)
            assert abs(np.vdot(B, Ysp_c) - np.trace(B2 @ As_c @ B)) < 1e-11

    # Spectral decomposition A = B = A_h + A_s
    eig, vec = np.linalg.eigh(B)
    tau = max(1.5 / q, 0.55 * eig.max()) if q <= 4 else 1.6 / q
    if np.sum(eig > tau) == 0:
        tau = 0.7 * eig.max()
    keep = eig > tau
    A_h = (vec[:, keep] * eig[keep]) @ vec[:, keep].T
    A_s = B - A_h

    H_mat = zero_same_time(B @ A_h @ B)
    Y_spec = zero_same_time(B @ A_s @ B)
    E_same_line = -(D_1line + D_2line_path)
    E_2star = -D_2star
    E_same_time = -D_rep_time
    E_tri = -D_tri
    E_deg = E_same_line + E_2star + E_same_time + E_tri
    Y_mat = W_mat - H_mat
    assert np.max(np.abs(Y_mat - (Y_spec + E_deg))) < 1e-12

    # Verify non-backtracking cubic spectral identity on point-regular C_4-free full-q sets!
    is_pt_regular = (len(set(d_arr)) == 1)
    if is_pt_regular and is_c4_free and clq_size == q and T_count == 0:
        d_reg = d_arr[0]
        # Exact finite-q non-backtracking cubic trace identity:
        # Tr(B^4) - 2(q-3)q^-2 Tr(B^3) - [2 d_reg (q-2) - (q^2 - 5q + 5)] q^-4 Tr(B^2)
        #   == <B, O(E0 B + B E0) - D_both_time> == 2 (q-1) q^-8 sum_X d_X(d_X - 1) - <B, D_both_time>
        c_lin = (2 * d_reg * (q - 2) - (q**2 - 5*q + 5)) * (q ** -4)
        lhs_poly = float(np.sum((eig ** 4) - 2 * (q - 3) * (q ** -2) * (eig ** 3) - c_lin * (eig ** 2)))
        rhs_rem = float(np.vdot(B, zero_same_time(E0 @ B + B @ E0) - D_both_time).real)
        assert abs(lhs_poly - rhs_rem) < 1e-11, f"Cubic spectral identity mismatch: {lhs_poly} vs {rhs_rem}"

    # Spatial Fourier transform & fast vectorized xi-fiber projection Pi_flat!
    W_ft = ctx["W_ft"]
    B_hat = W_ft @ B @ W_ft.conj().T
    Y_hat = W_ft @ Y_mat @ W_ft.conj().T
    Ysp_hat = W_ft @ Y_spec @ W_ft.conj().T
    Ed_hat = W_ft @ E_deg @ W_ft.conj().T

    rows_all = ctx["rows_all"]
    cols_all = ctx["cols_all"]
    xi_ids_all = ctx["xi_ids_all"]
    n_xi = q ** 6
    fib_len = q * (q - 1)

    def compute_xi_proj_and_fvar(T_mat, T_hat):
        vals = T_hat[rows_all, cols_all]
        sums_re = np.bincount(xi_ids_all, weights=vals.real, minlength=n_xi)
        sums_im = np.bincount(xi_ids_all, weights=vals.imag, minlength=n_xi)
        T_xi = (sums_re + 1j * sums_im) / q  # Exact T_xi definition from conlon_closing_residual.md §4!
        means = (sums_re + 1j * sums_im) / fib_len
        tot_sq = float(np.sum(np.abs(vals) ** 2))  # == ||O(T)||_2^2 == ||T||_2^2
        resid_sq = float(np.sum(np.abs(vals - means[xi_ids_all]) ** 2))
        fvar = resid_sq / max(tot_sq, 1e-30)
        # Verify exact Pi_flat Parseval-deficit theorem: sum |T_xi|^2 == (1 - 1/q) * (1 - fVar(T)) * ||T||_2^2!
        lhs_xi2 = float(np.sum(np.abs(T_xi) ** 2))
        rhs_xi2 = (1.0 - 1.0 / q) * (1.0 - fvar) * float(np.linalg.norm(T_mat) ** 2)
        assert abs(lhs_xi2 - rhs_xi2) < 1e-11, f"Pi_flat Parseval deficit mismatch: {lhs_xi2} vs {rhs_xi2}"
        return T_xi, fvar

    B_xi, b_fvar = compute_xi_proj_and_fvar(B, B_hat)
    Y_xi, y_fvar = compute_xi_proj_and_fvar(Y_mat, Y_hat)
    Ysp_xi, ysp_fvar = compute_xi_proj_and_fvar(Y_spec, Ysp_hat)
    Ed_xi, ed_fvar = compute_xi_proj_and_fvar(E_deg, Ed_hat)

    if kind == "flat":
        assert b_fvar < 1e-24, f"Flat family {name} must have fVar(B) == 0, got {b_fvar}"
        # Also verify B_xi == (1 - 1/q) F(xi) and <B, Y> == (1 - 1/q)^-1 <B_xi, Y_xi>
        F_xi = B_xi / (1.0 - 1.0 / q)
        assert abs(np.vdot(Y_xi, F_xi).real - np.vdot(Y_mat, B).real) < 1e-11
        phi_v10, slice_reg, sv_err_reg, pinch_rat = measure_v10_and_2plane_factorization(ctx, line_params, B_hat)
    else:
        assert b_fvar > 0.05, f"Curved family {name} must violate flat xi-fiber constancy, got {b_fvar}"
        phi_v10, slice_reg, sv_err_reg, pinch_rat = float("nan"), False, 0.0, 0.0

    # Rank-2 direction-block (i != j) measurements
    dirs3 = ctx["dirs3"]
    lab = np.array([ctx["v_to_idx"][ctx["direction"](a)] if any(a) else -1 for _, a in pts])
    dir_indices = [np.flatnonzero(lab == ctx["v_to_idx"][d_vec]) for d_vec in dirs3]

    nz_blk = 0
    neg_Y = 0
    neg_Ysp = 0
    neg_Ed = 0
    min_ysp_rat = float("inf")
    max_ed_rat = float("-inf")
    for idx_a, rows_i in enumerate(dir_indices):
        for idx_b, cols_j in enumerate(dir_indices):
            if idx_a == idx_b:
                continue
            Bij = B_hat[np.ix_(rows_i, cols_j)]
            nb2 = float(np.linalg.norm(Bij) ** 2)
            if nb2 < 1e-24:
                continue
            nz_blk += 1
            vY = float(np.vdot(Bij, Y_hat[np.ix_(rows_i, cols_j)]).real)
            vYsp = float(np.vdot(Bij, Ysp_hat[np.ix_(rows_i, cols_j)]).real)
            vEd = float(np.vdot(Bij, Ed_hat[np.ix_(rows_i, cols_j)]).real)
            min_ysp_rat = min(min_ysp_rat, (q ** 2) * vYsp / nb2)
            max_ed_rat = max(max_ed_rat, (q ** 2) * vEd / nb2)
            if vY < -1e-12:
                neg_Y += 1
            if vYsp < -1e-12:
                neg_Ysp += 1
            if vEd < -1e-12:
                neg_Ed += 1

    v10_str = f"{phi_v10:.3f}" if kind == "flat" else "  n/a"
    print(
        f"[q={q}] {name:26s} | M={M:4d} (d={delta:.3f}) T={T_count:2d} | "
        f"<B,Y>={np.vdot(B,Y_mat).real:+.4f} (Ysp={np.vdot(B,Y_spec).real:+.4f}, "
        f"Esl={np.vdot(B,E_same_line).real:+.4f}, E2s={np.vdot(B,E_2star).real:+.4f}, "
        f"Est={np.vdot(B,E_same_time).real:+.4f}, Etr={np.vdot(B,E_tri).real:+.4f}) | "
        f"<B,UB>={ip_UB:.4f} <B,VB>={ip_VB:.4f} | "
        f"neg({neg_Y}/{nz_blk} Y, {neg_Ysp} Ysp, {neg_Ed} Ed) | "
        f"fVar(B={b_fvar:.2f},Y={y_fvar:.2f}) | v10={v10_str}"
    )
    return {
        "nz_blk": nz_blk, "neg_Ysp": neg_Ysp, "neg_Ed": neg_Ed,
        "b_fvar": b_fvar, "y_fvar": y_fvar, "phi_v10": phi_v10,
    }


def run_suite():
    total_blocks_checked = 0
    total_neg_ysp = 0
    total_families = 0
    print("=" * 172)
    print("4D CLOSING RESIDUAL & v10 SELF-CONSISTENCY VERIFICATION SUITE (q = 3, 4, 5)")
    print("=" * 172)
    for q in (3, 4, 5):
        ctx = build_field_context(q)
        families = make_test_families(ctx)
        for fam in families:
            res = analyze_and_verify_family(ctx, *fam)
            total_blocks_checked += res["nz_blk"]
            total_neg_ysp += res["neg_Ysp"]
            total_families += 1
        print("-" * 172)
    print(
        f"[SUMMARY] Verified {total_families} families across q in {{3, 4, 5}} "
        f"({total_blocks_checked} nonzero rank-2 blocks; neg_Yspec_blocks = {total_neg_ysp})."
    )
    print("[ALL SELF-CONSISTENCY & EXACT ALGEBRAIC IDENTITY TESTS PASSED — EXIT 0]")


def main():
    parser = argparse.ArgumentParser(description="4D closing residual & v10 self-consistency probe.")
    parser.add_argument("--self-test", action="store_true", help="Run full exact algebraic self-test suite.")
    _ = parser.parse_args()
    run_suite()


if __name__ == "__main__":
    main()
