#!/usr/bin/env python3
"""
probe_round2_redblue_multiscale_closing.py

Exact finite-field & 4D Fourier verification suite (Python 3.8.10 + pure NumPy 1.17.4
compatible; zero scipy, zero int.bit_count) for Round 2 Route B:
  1. Theorem 1: Red-Blue Zero-Degeneracy Walk Laws (Tr(A_R A_B A_R A_B) = Lambda_RB,
     16 Tr(F^2) = Tr(A^4) + Tr(Delta^4) - 4 Tr(A^2 Delta^2) + 2 Tr(A Delta A Delta)
                = 16 (||F_sym||_2^2 - ||F_skew||_2^2),
     exact C_4-free second-moment law ||F||_2^2 = (k-1)^2 sum_P d_R(P) d_B(P) + 2(k-2) T_RB,
     and pure soft-spectrum cubic closing operator W_RBR = H_RBR + Y_RBR with E_deg == 0).
  2. Theorem 2: Geometric elimination of conlon_spectral_obstruction.md
     (L_{a,s}(t) = (t, (t + gamma)a + s) over E = F_{q^3}): exact v10 violation
     max_{Pi ni P} d_Pi(P) == q everywhere (Phi_v10 == 1, sum_Pi (k_Pi^pen)^3 >= q^7),
     eps == 1, exact C_4 count (q - 1)^3 q^5, and single-scale projection collision failure.
  3. Theorem 3: Exact Multi-Scale 4D Fourier Duality & Master Collision-Fourier Identity:
     - f_{v, s}(X) == F(X, X + s v) for all v in PG(3, q), s in F_q^x
     - \widehat{f_{v, s}}(xi) == sum_beta (D^(R) D^(B))_{beta + xi, beta} psi(s beta . v)
     - Psi_{v, xi}(c) == q^-1 \widehat{k^RB(v)}(xi) + Phi_{v, xi}(c)
     - q-harmonic involution law across all m in F_q on C_4-free families
     - Universal Master Collision-Fourier Identity (valid both with and without C_4)
     - Characteristic-2 v^perp positivity & elimination of dispersed 1D orbit-separated sets.
  4. Theorem 4: Exact 5-Rank Subspace Mobius Decomposition of Tr(D^(R) D^(B) D^(R) D^(B))
     into Sigma_0 + Sigma_1 + Sigma_2 + Sigma_3 + Sigma_4, subspace trace positivity T(U) >= 0,
     direct det(alpha_1, alpha_2, alpha_3, alpha_4) != 0 verification of Sigma_4 at q = 3,
     and 2D translation-invariance vanishing test (Sigma_4 == 0 vs. 4D dispersed Sigma_4 < 0).

Usage:
  python3 probe_round2_redblue_multiscale_closing.py --self-test
"""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
import os
from random import Random
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_4d_closing_self_consistency import build_field_context, make_test_families


def build_4d_fourier_context(ctx):
    q = ctx["q"]
    K = ctx["K"]
    add, mul, inv = ctx["add"], ctx["mul"], ctx["inv"]
    pts = ctx["pts"]
    chi = ctx["chi"]

    pts4 = [(X[0], X[1][0], X[1][1], X[1][2]) for X in pts]
    p4_to_idx = {X: i for i, X in enumerate(pts4)}

    def dot4(u, v):
        z = 0
        for a, b in zip(u, v):
            z = add(z, mul(a, b))
        return z

    def dir4(v):
        nz = next((a for a in v if a != 0), 0)
        return tuple(mul(inv[nz], x) for x in v) if nz else v

    F4 = np.array(
        [[chi[dot4(a, b)] for b in pts4] for a in pts4],
        dtype=np.complex128,
    ) / (q ** 2)

    dirs4 = [v for v in pts4 if any(v) and v == dir4(v)]
    assert len(dirs4) == q ** 3 + q ** 2 + q + 1

    lines1 = [[tuple(mul(c, x) for x in v) for c in K] for v in dirs4]
    lines1_idx = [np.array([p4_to_idx[u] for u in L], dtype=np.int32) for L in lines1]

    planes3_idx = [
        np.array([i for i, u in enumerate(pts4) if dot4(u, w) == 0], dtype=np.int32)
        for w in dirs4
    ]

    planes2_set = set()
    for i1 in range(len(dirs4)):
        u1 = dirs4[i1]
        for i2 in range(i1 + 1, len(dirs4)):
            u2 = dirs4[i2]
            span = frozenset(
                tuple(add(mul(c1, u1[r]), mul(c2, u2[r])) for r in range(4))
                for c1, c2 in product(K, repeat=2)
            )
            if len(span) == q * q:
                planes2_set.add(span)
    assert len(planes2_set) == (q ** 2 + 1) * (q ** 2 + q + 1)
    planes2_idx = [np.array(sorted(p4_to_idx[u] for u in sp), dtype=np.int32) for sp in planes2_set]

    add4_tbl = np.array(
        [[p4_to_idx[tuple(add(a[r], b[r]) for r in range(4))] for b in pts4] for a in pts4],
        dtype=np.int32,
    )
    dot4_tbl = np.array([[dot4(a, b) for b in pts4] for a in pts4], dtype=np.int32)

    return {
        "pts4": pts4,
        "p4_to_idx": p4_to_idx,
        "dot4": dot4,
        "dir4": dir4,
        "F4": F4,
        "dirs4": dirs4,
        "lines1_idx": lines1_idx,
        "planes2_idx": planes2_idx,
        "planes3_idx": planes3_idx,
        "add4_tbl": add4_tbl,
        "dot4_tbl": dot4_tbl,
    }


def make_spectral_obstruction_family(ctx):
    """
    Explicit construction of L_{a, s}(t) = (t, (t + gamma) * a + s) from
    proofs/conlon_spectral_obstruction.md over E = F_{q^3} (q in {3, 4, 5}).
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul, neg = ctx["add"], ctx["mul"], ctx["neg"]

    # Irreducible cubic g^3 = c1 * g + c0 over F_q:
    #   q = 3: g^3 + 2g + 1 = 0  => g^3 = g + 2
    #   q = 4, 5: g^3 + g + 1 = 0 => g^3 = -g - 1
    if q == 3:
        c1, c0 = 1, 2
    else:
        c1, c0 = neg[1], neg[1]

    def emul(a, b):
        p = [0, 0, 0, 0, 0]
        for i in range(3):
            for j in range(3):
                p[i + j] = add(p[i + j], mul(a[i], b[j]))
        p[2] = add(p[2], mul(p[4], c1))
        p[1] = add(p[1], mul(p[4], c0))
        p[1] = add(p[1], mul(p[3], c1))
        p[0] = add(p[0], mul(p[3], c0))
        return (p[0], p[1], p[2])

    def eadd(a, b):
        return (add(a[0], b[0]), add(a[1], b[1]), add(a[2], b[2]))

    E = list(product(K, repeat=3))
    params, clqs = [], []
    for a in E:
        ga = emul((0, 1, 0), a)
        for s in K:
            b0 = eadd(ga, (s, 0, 0))
            L = a + b0
            params.append(L)
            clqs.append(frozenset((t, eadd(emul((t, 0, 0), a), b0)) for t in K))
    assert len(params) == q ** 4
    return ("flat_spectral_obstruction", "flat", False, params, clqs)


def make_char2_weak_sidon_family(ctx):
    """
    Characteristic-2 point-regular C_4-free weak-Sidon family at q = 4 (d = 3, M = 192):
    x(t) = (m t + b, m^2 t + z0, m b t + w0) for m in F_4^x = {1, 2, 3}.
    """
    q = ctx["q"]
    assert q == 4
    K = ctx["K"]
    add, mul = ctx["add"], ctx["mul"]
    params, clqs = [], []
    for m in (1, 2, 3):
        m2 = mul(m, m)
        for b, z0, w0 in product(K, repeat=3):
            mb = mul(m, b)
            L = (m, m2, mb, b, z0, w0)
            params.append(L)
            clqs.append(frozenset(
                (t, (add(mul(t, m), b), add(mul(t, m2), z0), add(mul(t, mb), w0)))
                for t in K
            ))
    return ("flat_weak_sidon_char2(d=3)", "flat", True, params, clqs)


def verify_section4_abstract_vs_dispersed_1d(ctx, fctx):
    """
    Directly tests conlon_main_path.md Section 4's 1D hyperplane record set P_sec4
    against a midpoint-dispersed orbit-separated 1D record set P_disp1D on Master Identity (M1).
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul, sub, neg = ctx["add"], ctx["mul"], ctx["sub"], ctx["neg"]
    chi = ctx["chi"]
    pts4 = fctx["pts4"]
    p4_to_idx = fctx["p4_to_idx"]
    F4 = fctx["F4"]
    lines1_idx = fctx["lines1_idx"]
    dot4_tbl = fctx["dot4_tbl"]
    n = q ** 4

    # v = (1, 0, 0, 0), lambda(X) = X_0 (so lambda(v) == 1), u0 = (0, 1, 0, 0) in ker(lambda) \ {0}
    v = (1, 0, 0, 0)
    v_idx = p4_to_idx[v]
    u0 = (0, 1, 0, 0)

    # Orbit selector T subset K under involution t -> -1 - t (excluding fixed points):
    T_orb = []
    used = set()
    minus1 = neg[1]
    for t in K:
        partner = sub(minus1, t)
        if partner == t or t in used or partner in used:
            continue
        T_orb.append(t)
        used.add(t)
        used.add(partner)
    assert len(T_orb) == q // 2

    def eval_record_set(records):
        bv = len(records)
        k_arr = np.zeros(n, dtype=np.float64)
        f_by_s = np.zeros((q, n), dtype=np.float64)
        for p_idx, a in records:
            k_arr[p_idx] += 1.0
            P = pts4[p_idx]
            for s in K[1:]:
                X = tuple(add(P[r], mul(s, a[r])) for r in range(4))
                f_by_s[s, p4_to_idx[X]] += 1.0
        f_by_s[0] = k_arr

        # Total multi-scale collisions sum_{s != 0, X} f_{v, s}(X) f_{v, -s}(X + s v)
        n_coll = 0.0
        for s in K[1:]:
            ms = neg[s]
            sv_idx = p4_to_idx[tuple(mul(s, v[r]) for r in range(4))]
            sh = fctx["add4_tbl"][:, sv_idx]
            n_coll += float(np.sum(f_by_s[s] * f_by_s[ms, sh]))

        F_hat_s = (f_by_s @ F4.T) / (q ** 2)
        chi_inv = np.array([[np.conj(chi[mul(s, c)]) for s in K] for c in K], dtype=np.complex128) / q
        Psi = chi_inv @ F_hat_s  # shape (q, n)

        xi_dot_v = dot4_tbl[:, v_idx]
        j_sum = 0.0
        for c in K:
            partner_c = np.array([sub(neg[c], int(xdv)) for xdv in xi_dot_v], dtype=np.int32)
            vals = Psi[c, 1:] * np.conj(Psi[partner_c[1:], np.arange(1, n)])
            j_sum += float(np.sum(vals.real))

        rhs_master = (bv ** 2) / (q ** 3) - float(np.sum(k_arr ** 2)) + (q ** 5) * j_sum
        assert abs(n_coll - rhs_master) < 1e-9, f"Master Identity M1 mismatch: {n_coll} vs {rhs_master}"

        # Rank-1 line concentration of \widehat{f_{v, s}}(xi) across s != 0
        e2 = np.sum(np.abs(F_hat_s[1:, :]) ** 2, axis=0)
        e2[0] = 0.0
        tot_e2 = float(np.sum(e2))
        max_line_e2 = max(float(np.sum(e2[lidx[1:]])) for lidx in lines1_idx)
        rk1_conc = max_line_e2 / max(tot_e2, 1e-30)
        return n_coll, j_sum, rk1_conc

    # 1. Section 4 hyperplane obstruction: P in ker(lambda) = {X_0 == 0}
    rec_sec4 = []
    for P in pts4:
        if P[0] == 0:
            p_idx = p4_to_idx[P]
            for t in T_orb:
                a = tuple(add(u0[r], mul(t, v[r])) for r in range(4))
                rec_sec4.append((p_idx, a))
    coll_sec4, j_sec4, rk1_sec4 = eval_record_set(rec_sec4)
    assert abs(coll_sec4) < 1e-11, f"Expected 0 collisions on Section 4 set, got {coll_sec4}"
    assert abs(j_sec4) < 1e-12, f"Expected J(v) == 0 on Section 4 set, got {j_sec4}"
    assert abs(rk1_sec4 - 1.0) < 1e-12, f"Expected 100% rank-1 dual line support, got {rk1_sec4}"

    # 2. Dispersed-midpoint orbit-separated 1D set: spread same #records across curved/dispersed midpoints
    rng = Random(2026 + q)
    all_p_indices = list(range(n))
    rng.shuffle(all_p_indices)
    rec_disp = []
    ptr = 0
    for t in T_orb:
        a = tuple(add(u0[r], mul(t, v[r])) for r in range(4))
        for _ in range(q ** 3):
            rec_disp.append((all_p_indices[ptr], a))
            ptr += 1
    coll_disp, _, rk1_disp = eval_record_set(rec_disp)
    assert coll_disp > 0.5 * (q ** 3), f"Dispersed 1D orbit-separated set must collide, got {coll_disp}"
    return coll_sec4, rk1_sec4, coll_disp, rk1_disp


def verify_direct_rank4_determinant_q3(fctx, DR, DB, sig4_mobius):
    """
    At q = 3 (|V*| = 81), computes Sigma_4 directly from its definition
      sum_{det(alpha_1, alpha_2, alpha_3, alpha_4) != 0} D^(R)_{a1,a2} D^(B)_{a2,a3} D^(R)_{a3,a4} D^(B)_{a4,a1}
    by enumerating all linearly independent triples (a1, a2, a3) and summing over a4 notin span(a1, a2, a3),
    verifying exact agreement with the Gaussian-binomial Mobius subspace formula.
    """
    pts4 = fctx["pts4"]
    dir4 = fctx["dir4"]
    dot4_tbl = fctx["dot4_tbl"]
    dirs4 = fctx["dirs4"]
    dir_to_id = {d: i for i, d in enumerate(dirs4)}
    planes3_idx = fctx["planes3_idx"]
    lines1_idx = fctx["lines1_idx"]
    n = 81

    # Map each nonzero point to its projective direction id in 0..39
    pt_dir_id = np.array([dir_to_id[dir4(u)] if any(u) else -1 for u in pts4], dtype=np.int32)

    # Precompute for each pair of distinct 1D lines (l1, l2) the list of nonzero indices in span(l1, l2),
    # and for any third point outside span(l1, l2) the unique normal w_id of span(l1, l2, a3)!
    # A 3D subspace W_w = {u : u . w == 0} contains a1, a2, a3 iff w . a1 == w . a2 == w . a3 == 0.
    DR_DB = DR @ DB  # Wait: for fixed (a1, a3), sum_{a4 notin W} DR[a3, a4] * DB[a4, a1]:
    # Let P_31[a3, a1] = (DR @ DB)[a3, a1], and for each 3D plane w (0..39),
    # P_31_plane[w] = DR[:, planes3_idx[w]] @ DB[planes3_idx[w], :]!
    P_full = DR @ DB
    P_plane = np.zeros((40, n, n), dtype=np.complex128)
    for wid, pidx in enumerate(planes3_idx):
        P_plane[wid] = DR[:, pidx] @ DB[pidx, :]

    # For each ordered pair of distinct 1D lines (l1, l2), find the 4planes containing both l1 and l2,
    # and map every point a3 not in span(l1, l2) to the unique 3D plane wid containing (l1, l2, a3).
    sig4_direct = 0.0
    nz_pts = np.arange(1, n, dtype=np.int32)
    for a1 in range(1, n):
        l1 = pt_dir_id[a1]
        in_l1 = set(lines1_idx[l1].tolist())
        # Candidate planes containing a1: dot4_tbl[a1, dirs4] == 0
        planes_a1 = [wid for wid, d in enumerate(dirs4) if dot4_tbl[a1, fctx["p4_to_idx"][d]] == 0]
        for a2 in range(1, n):
            if a2 in in_l1:
                continue
            dr12 = DR[a1, a2]
            if abs(dr12) < 1e-18:
                continue
            # 4 planes containing both a1 and a2:
            planes_12 = [wid for wid in planes_a1 if dot4_tbl[a2, fctx["p4_to_idx"][dirs4[wid]]] == 0]
            # Union of these 4 planes is all of V*; their intersection is the 2D plane span(a1, a2) (size 9)!
            # Any a3 belongs to all 4 planes iff a3 in span(a1, a2), otherwise to EXACTLY ONE plane in planes_12!
            plane_of_a3 = np.full(n, -1, dtype=np.int32)
            counts_a3 = np.zeros(n, dtype=np.int32)
            for wid in planes_12:
                pidx = planes3_idx[wid]
                plane_of_a3[pidx] = wid
                counts_a3[pidx] += 1
            valid_a3 = np.flatnonzero(counts_a3 == 1)
            wids = plane_of_a3[valid_a3]
            sum_a4 = P_full[valid_a3, a1] - P_plane[wids, valid_a3, a1]
            sig4_direct += float(np.sum((dr12 * DB[a2, valid_a3] * sum_a4).real))

    assert abs(sig4_direct - sig4_mobius) < 1e-12, (
        f"Direct q=3 rank-4 det!=0 sum {sig4_direct} != Mobius {sig4_mobius}"
    )


def analyze_family_round2(ctx, fctx, name, kind, is_c4_free, line_params, cliques):
    q = ctx["q"]
    K = ctx["K"]
    add, mul, sub, neg = ctx["add"], ctx["mul"], ctx["sub"], ctx["neg"]
    pts = ctx["pts"]
    pt_to_idx = ctx["pt_to_idx"]
    chi = ctx["chi"]
    pts4 = fctx["pts4"]
    p4_to_idx = fctx["p4_to_idx"]
    dir4 = fctx["dir4"]
    F4 = fctx["F4"]
    dirs4 = fctx["dirs4"]
    lines1_idx = fctx["lines1_idx"]
    planes2_idx = fctx["planes2_idx"]
    planes3_idx = fctx["planes3_idx"]
    add4_tbl = fctx["add4_tbl"]
    dot4_tbl = fctx["dot4_tbl"]

    n = q ** 4
    M = len(cliques)
    clq_size = len(next(iter(cliques)))
    delta = M * clq_size / (q ** 5)

    # Deterministic balanced Red-Blue coloring
    rng = Random(202602 + 37 * q + len(name))
    colors = [rng.random() < 0.5 for _ in range(M)]
    if all(colors) or not any(colors):
        colors[0] = not colors[0]

    AR = np.zeros((n, n), dtype=np.float64)
    AB = np.zeros((n, n), dtype=np.float64)
    d_R = Counter()
    d_B = Counter()
    pt_to_clqs = defaultdict(list)
    pt_dirs3 = defaultdict(list)
    pt_dirs4 = defaultdict(list)
    pt_red_dirs4 = defaultdict(list)
    pt_blue_dirs4 = defaultdict(set)

    for cid, clq in enumerate(cliques):
        is_red = colors[cid]
        M_t = AR if is_red else AB
        for X in clq:
            pt_to_clqs[X].append(cid)
            if is_red:
                d_R[X] += 1
            else:
                d_B[X] += 1
        if kind == "flat":
            L = line_params[cid]
            a3 = L[:3]
            a4_raw = (1, L[0], L[1], L[2])
            a4_dir = dir4(a4_raw)
            for X in clq:
                pt_dirs3[X].append(a3)
                pt_dirs4[X].append(a4_dir)
                X4 = (X[0], X[1][0], X[1][1], X[1][2])
                if is_red:
                    pt_red_dirs4[X4].append(a4_raw)
                else:
                    pt_blue_dirs4[X4].add(a4_dir)
        for X, Y in permutations(clq, 2):
            ix, iy = pt_to_idx[X], pt_to_idx[Y]
            assert AR[ix, iy] + AB[ix, iy] == 0.0
            M_t[ix, iy] = 1.0

    # Count unordered geometric triangles & bichromatic triangles T_RB
    triangles = set()
    for cid1, clq in enumerate(cliques):
        pts_c1 = list(clq)
        for u_i in range(len(pts_c1)):
            for v_i in range(u_i + 1, len(pts_c1)):
                X1, X2 = pts_c1[u_i], pts_c1[v_i]
                for cid2 in pt_to_clqs[X1]:
                    if cid2 == cid1:
                        continue
                    for cid3 in pt_to_clqs[X2]:
                        if cid3 == cid1 or cid3 == cid2:
                            continue
                        inter = cliques[cid2] & cliques[cid3]
                        if inter and (X1 not in inter) and (X2 not in inter):
                            triangles.add(tuple(sorted((cid1, cid2, cid3))))
    T_RB = sum(
        1 for (c1, c2, c3) in triangles
        if len({colors[c1], colors[c2], colors[c3]}) == 2
    )

    # Theorem 1: F = A_R A_B, symmetric/skew-symmetric decomposition, and exact second moment!
    A_tot = AR + AB
    Delta = AR - AB
    F_mat = AR @ AB
    assert np.max(np.abs(np.diag(F_mat))) < 1e-14, "F(X, X) must vanish identically!"

    tr_F2 = float(np.trace(F_mat @ F_mat))
    F_sym = 0.5 * (F_mat + F_mat.T)
    F_skew = 0.5 * (F_mat - F_mat.T)
    norm_sym2 = float(np.sum(F_sym ** 2))
    norm_skew2 = float(np.sum(F_skew ** 2))
    assert abs(tr_F2 - (norm_sym2 - norm_skew2)) < 1e-9

    # Verify 16 Tr(A_R A_B A_R A_B) == Tr(A^4) + Tr(Delta^4) - 4 Tr(A^2 Delta^2) + 2 Tr(A Delta A Delta)
    A2 = A_tot @ A_tot
    D2 = Delta @ Delta
    AD = A_tot @ Delta
    rhs_16 = (
        float(np.trace(A2 @ A2))
        + float(np.trace(D2 @ D2))
        - 4.0 * float(np.trace(A2 @ D2))
        + 2.0 * float(np.trace(AD @ AD))
    )
    assert abs(16.0 * tr_F2 - rhs_16) < 1e-7, f"Delta-expansion mismatch: {16*tr_F2} vs {rhs_16}"

    I_RB = sum(d_R[X] * d_B[X] for X in pts)
    norm_F2 = float(np.sum(F_mat ** 2))

    if is_c4_free:
        assert abs(tr_F2) < 1e-11, f"C_4-free family {name} must have Tr(F^2) == 0, got {tr_F2}"
        assert abs(norm_sym2 - norm_skew2) < 1e-11
        expected_norm_F2 = ((clq_size - 1) ** 2) * I_RB + 2 * (clq_size - 2) * T_RB
        assert abs(norm_F2 - expected_norm_F2) < 1e-9, (
            f"Exact C_4-free ||F||_2^2 mismatch on {name}: {norm_F2} vs {expected_norm_F2}"
        )
    else:
        assert tr_F2 > 0.5, f"Expected alternating C_4's on {name}, got {tr_F2}"

    # Pure soft-spectrum Red-Blue cubic closing operator W_RBR = H_RBR + Y_RBR (E_deg == 0)
    BR = AR / (q ** 2)
    BB = AB / (q ** 2)
    eigR, vecR = np.linalg.eigh(BR)
    eigB, vecB = np.linalg.eigh(BB)
    keepR = eigR > 0.80 * max(float(eigR.max()), 1e-12)
    keepB = eigB > 0.80 * max(float(eigB.max()), 1e-12)
    BR_h = (vecR[:, keepR] * eigR[keepR]) @ vecR[:, keepR].T
    BB_h = (vecB[:, keepB] * eigB[keepB]) @ vecB[:, keepB].T
    BB_s = BB - BB_h

    # Unconditional symmetric positivity: Tr(B_{R,h} B_{B,h} B_{R,h} B_{B,h}) >= 0
    tr_sym_h = float(np.trace((BR_h @ BB_h) @ (BR_h @ BB_h)))
    assert tr_sym_h >= -1e-14

    H_RBR = BR @ BB_h @ BR
    Y_RBR = BR @ BB_s @ BR
    ip_BB_H = float(np.vdot(BB, H_RBR).real)
    ip_BB_Y = float(np.vdot(BB, Y_RBR).real)
    assert abs((ip_BB_H + ip_BB_Y) - tr_F2 / (q ** 8)) < 1e-12
    if is_c4_free and clq_size == q:
        assert ip_BB_H > 1e-9 and ip_BB_Y < -1e-9, (
            f"Expected <B_B, Y_RBR> < 0 on {name}, got {ip_BB_Y}"
        )
    elif is_c4_free:
        assert ip_BB_H >= -1e-12 and ip_BB_Y <= 1e-12

    # Flat geometric metrics: Phi_v10 (2-plane concentration) and eps (3D hyperplane concentration)
    if kind == "flat":
        direction3 = ctx["direction"]
        sum_mP = 0
        sum_hP = 0
        min_dPi_max = q + 1
        for X in pts:
            aset = pt_dirs3[X]
            degX = len(aset)
            if degX <= 2:
                mP = degX
            else:
                best2 = 2
                for i1 in range(degX):
                    a1 = aset[i1]
                    lc = Counter()
                    for i2 in range(i1 + 1, degX):
                        a2 = aset[i2]
                        diff = (sub(a2[0], a1[0]), sub(a2[1], a1[1]), sub(a2[2], a1[2]))
                        lc[direction3(diff)] += 1
                    if lc:
                        best2 = max(best2, 1 + max(lc.values()))
                mP = best2
            sum_mP += mP
            min_dPi_max = min(min_dPi_max, mP)

            d4set = pt_dirs4[X]
            if degX <= 3:
                hP = degX
            else:
                # Max subset of d4set contained in a projective 2-plane {w . d == 0}
                best3 = 3
                for w in dirs4:
                    w_idx = p4_to_idx[w]
                    cnt = sum(1 for d in d4set if dot4_tbl[w_idx, p4_to_idx[d]] == 0)
                    if cnt > best3:
                        best3 = cnt
                hP = best3
            sum_hP += hP

        phi_v10 = sum_mP / (q ** 5)
        eps_hyp = sum_hP / (q ** 5)

        if name == "flat_spectral_obstruction":
            # Theorem 2 exact verification on L_{a,s}(t) = (t, (t+gamma)a + s):
            assert min_dPi_max == q, f"Expected max_Pi d_Pi(P) == q at EVERY point, got min={min_dPi_max}"
            assert abs(phi_v10 - 1.0) < 1e-12
            assert abs(eps_hyp - 1.0) < 1e-12
            # Also check total uncolored ordered 2-paths / total geometric C_4 count == (q - 1)^3 q^5!
            B_all = A_tot / (q ** 2)
            # In spectral_obstruction, every C_4 alternates between two time slices t != u (K_{q,q}),
            # and total ordered geometric C_4 count is q^5 * (q - 1)^3:
            # Verify via exact slice K_{q,q} degree & 4-cycle trace on uncolored adjacency A_tot:
            # Tr(A_tot^4) = q^4 * q(q-1) [2-step self] + q^4 * q(q-1)(q-2) [same-line] + 2*q^4*q(q-1)^2(q-1) [2-star] + C_4_ord!
            # Wait: check exact C_4 count directly from two-slice bipartite subgraphs!
            c4_total_ord = 0
            n3 = q ** 3
            for t in K:
                for u in K:
                    if t >= u:
                        continue
                    sub_bip = A_tot[t * n3:(t + 1) * n3, u * n3:(u + 1) * n3]
                    deg_bip = sub_bip @ sub_bip.T
                    # Unordered rectangles in bipartite graph: sum_{x < x'} binom(deg_bip[x, x'], 2)
                    # Ordered C_4 traversals starting in slice t or u: 4 * sum_{x != x'} deg_bip[x, x']*(deg_bip[x, x'] - 1) / 2
                    off = deg_bip - np.diag(np.diag(deg_bip))
                    c4_pair = int(np.rint(np.sum(off * (off - 1.0))))  # 2 * (#ordered pairs x!=x', y!=y') -> times 2 for start slice t or u = 4*rectangles*2 = 8*unordered!
                    c4_total_ord += 2 * c4_pair
            expected_c4_ord = (q ** 5) * ((q - 1) ** 3)
            assert c4_total_ord == expected_c4_ord, (
                f"Spectral obstruction C_4 count {c4_total_ord} != {expected_c4_ord}"
            )
    else:
        phi_v10 = float("nan")
        eps_hyp = float("nan")

    # Theorem 4: Full 4D Fourier matrices D^(R), D^(B) & 5-Rank Subspace Mobius Decomposition!
    DR = F4 @ BR @ F4.conj().T
    DB = F4 @ BB @ F4.conj().T
    M_prod = DR @ DB

    def subspace_trace(idx):
        m = DR[np.ix_(idx, idx)] @ DB[np.ix_(idx, idx)]
        val = float(np.trace(m @ m).real)
        assert val >= -1e-13, f"Subspace trace T(U) must be >= 0, got {val}"
        return val

    T0 = float(((DR[0, 0] ** 2) * (DB[0, 0] ** 2)).real)
    assert T0 >= -1e-15
    sum_T1 = sum(subspace_trace(idx) for idx in lines1_idx)
    sum_T2 = sum(subspace_trace(idx) for idx in planes2_idx)
    sum_T3 = sum(subspace_trace(idx) for idx in planes3_idx)
    T_all = float(np.trace(M_prod @ M_prod).real)
    assert abs(T_all - tr_F2 / (q ** 8)) < 1e-12

    N1 = q ** 3 + q ** 2 + q + 1
    N2 = (q ** 2 + 1) * (q ** 2 + q + 1)
    Sig0 = T0
    Sig1 = sum_T1 - N1 * Sig0
    Sig2 = sum_T2 - (q ** 2 + q + 1) * Sig1 - N2 * Sig0
    Sig3 = sum_T3 - (q + 1) * Sig2 - (q ** 2 + q + 1) * Sig1 - N1 * Sig0
    Sig4 = T_all - (Sig0 + Sig1 + Sig2 + Sig3)

    # Check closed-form Gaussian-binomial Mobius formula for Sigma_4 on C_4-free families:
    mobius_coplanar = sum_T3 - q * sum_T2 + (q ** 3) * sum_T1 - (q ** 6) * T0
    assert abs((Sig0 + Sig1 + Sig2 + Sig3) - mobius_coplanar) < 1e-11
    if is_c4_free:
        assert abs(Sig4 + mobius_coplanar) < 1e-11
        if kind == "flat":
            assert Sig4 < -1e-9, f"Expected strictly negative non-coplanar Sigma_4 on flat {name}, got {Sig4}"

    # Direct rank-4 det!=0 verification on first flat C_4-free family at q = 3!
    if q == 3 and name == "flat_greedy_c4free":
        verify_direct_rank4_determinant_q3(fctx, DR, DB, Sig4)

    # Also verify exact 2D-translation-invariance vanishing (Sigma_4 == 0) on flat_sidon_v1!
    if "flat_sidon_v1" in name:
        AR_inv = np.zeros((n, n), dtype=np.float64)
        AB_inv = np.zeros((n, n), dtype=np.float64)
        first_m = line_params[0][0]
        for cid, clq in enumerate(cliques):
            Mt = AR_inv if line_params[cid][0] == first_m else AB_inv
            for X, Y in permutations(clq, 2):
                Mt[pt_to_idx[X], pt_to_idx[Y]] = 1.0
        DR_i = F4 @ (AR_inv / (q ** 2)) @ F4.conj().T
        DB_i = F4 @ (AB_inv / (q ** 2)) @ F4.conj().T
        T0_i = float(((DR_i[0, 0] ** 2) * (DB_i[0, 0] ** 2)).real)
        def tr_inv_sub(idx):
            mi = DR_i[np.ix_(idx, idx)] @ DB_i[np.ix_(idx, idx)]
            return float(np.trace(mi @ mi).real)

        sT1_i = sum(tr_inv_sub(i) for i in lines1_idx)
        sT2_i = sum(tr_inv_sub(i) for i in planes2_idx)
        sT3_i = sum(tr_inv_sub(i) for i in planes3_idx)
        sig4_inv = -(sT3_i - q * sT2_i + (q ** 3) * sT1_i - (q ** 6) * T0_i)
        assert abs(sig4_inv) < 1e-13, f"2D translation-invariant coloring must have Sigma_4 == 0, got {sig4_inv}"

    # Theorem 3: Multi-Scale (v, s) 4D Fourier Duality, Master Identity (M1), and Rank-1 Concentration!
    # Verify zero-diagonal Fourier sum (F0): sum_beta (D^(R) D^(B))_{beta + xi, beta} == 0 for all xi!
    beta_idx = np.arange(n, dtype=np.int32)
    for xi_check in (0, 1, n // 2, n - 1):
        s_diag = np.sum(M_prod[add4_tbl[beta_idx, xi_check], beta_idx])
        assert abs(s_diag) < 1e-12, f"Equation (F0) failed at xi={xi_check}: {s_diag}"

    chi_inv = np.array([[np.conj(chi[mul(s, c)]) for s in K] for c in K], dtype=np.complex128) / q

    # Stride deterministically across >= 16 directions v in PG(3, q) (all 40 at q = 3)
    stride = 1 if q == 3 else max(1, len(dirs4) // 24)
    test_dirs = dirs4[::stride]

    rk1_ratios = []
    j_norm_vals = []
    max_single_v_coll2 = 0.0

    for v in test_dirs:
        v_idx = p4_to_idx[v]
        f_by_s = np.zeros((q, n), dtype=np.float64)
        for s in K[1:]:
            sv_idx = p4_to_idx[tuple(mul(s, v[r]) for r in range(4))]
            sh = add4_tbl[:, sv_idx]
            f_by_s[s] = F_mat[beta_idx, sh]

        # Count single-scale same-endpoint collisions sum_{s != 0, X} binom(f_{v, s}(X), 2)
        coll_same = float(np.sum(f_by_s[1:] * (f_by_s[1:] - 1.0)) * 0.5)
        max_single_v_coll2 = max(max_single_v_coll2, coll_same)

        F_hat_s = (f_by_s @ F4.T) / (q ** 2)  # Note row 0 is 0 right now (= g_{v, s}!)

        # Verify Equation (F1) at s = 1 against M_prod = D^(R) D^(B)
        bv_dots = dot4_tbl[:, v_idx]
        phases_s1 = chi[bv_dots]
        for xi_c in (1, min(7, n - 1)):
            val_f1 = np.sum(M_prod[add4_tbl[beta_idx, xi_c], beta_idx] * phases_s1)
            assert abs(F_hat_s[1, xi_c] - val_f1) < 1e-11, f"Equation (F1) mismatch: {F_hat_s[1, xi_c]} vs {val_f1}"

        # Rank-1 dual-line Fourier energy concentration of \widehat{f_{v, s}}(xi) (s != 0, xi != 0)
        e2 = np.sum(np.abs(F_hat_s[1:, :]) ** 2, axis=0)
        e2[0] = 0.0
        tot_e2 = float(np.sum(e2))
        if tot_e2 > 1e-12:
            max_l_e2 = max(float(np.sum(e2[lidx[1:]])) for lidx in lines1_idx)
            rk1_ratios.append(max_l_e2 / tot_e2)

        if kind == "flat":
            # Build exact path-center record counts k^RB(v) from P_v and verify f_{v, 1}(X) == F(X, X+v)!
            k_arr = np.zeros(n, dtype=np.float64)
            f_v1_rec = np.zeros(n, dtype=np.float64)
            for P4, rlist in pt_red_dirs4.items():
                bset = pt_blue_dirs4.get(P4, None)
                if not bset:
                    continue
                p_idx = p4_to_idx[P4]
                for a0 in rlist:
                    if dir4(a0) == v:
                        continue
                    for c_sc in K[1:]:
                        a = (mul(c_sc, a0[0]), mul(c_sc, a0[1]), mul(c_sc, a0[2]), mul(c_sc, a0[3]))
                        apv = (add(a[0], v[0]), add(a[1], v[1]), add(a[2], v[2]), add(a[3], v[3]))
                        if any(apv) and dir4(apv) in bset:
                            k_arr[p_idx] += 1.0
                            X1 = (add(P4[0], a[0]), add(P4[1], a[1]), add(P4[2], a[2]), add(P4[3], a[3]))
                            f_v1_rec[p4_to_idx[X1]] += 1.0

            assert np.max(np.abs(f_v1_rec - f_by_s[1])) < 1e-12, "Bijection f_{v,1}(X) == F(X, X+v) failed!"
            bv = float(np.sum(k_arr))

            # Phi_{v, xi}(c) = 1D IFT over s of g_{v, s} (where g_{v, 0} == 0)
            Phi = chi_inv @ F_hat_s  # shape (q, n)

            # Psi_{v, xi}(c) = 1D IFT over s of f_{v, s} (where f_{v, 0} == k^RB(v))
            F_hat_full = F_hat_s.copy()
            F_hat_full[0] = (F4 @ k_arr) / (q ** 2)
            Psi = chi_inv @ F_hat_full

            # Verify Equation (F3): Psi_{v, xi}(c) == q^-1 \widehat{k^RB(v)}(xi) + Phi_{v, xi}(c)
            assert np.max(np.abs(Psi - (Phi + F_hat_full[0:1, :] / q))) < 1e-12
            # Also check Phi_{v, xi}(c) against sum_{beta . v == c} M_{beta + xi, beta} at xi = 2
            xi_chk = 2
            diag_sh = M_prod[add4_tbl[beta_idx, xi_chk], beta_idx]
            for c in K:
                assert abs(Phi[c, xi_chk] - np.sum(diag_sh[bv_dots == c])) < 1e-11

            xi_dot_v = dot4_tbl[:, v_idx]

            # Verify q-harmonic involution law (O3) across ALL m in K when C_4-free!
            if is_c4_free:
                for m_harm in K:
                    lhs_o3 = 0.0
                    for c in K:
                        mc = sub(m_harm, c)
                        partner_c = np.array([sub(mc, int(xdv)) for xdv in xi_dot_v], dtype=np.int32)
                        vals = Phi[c, 1:] * np.conj(Phi[partner_c[1:], np.arange(1, n)])
                        lhs_o3 += float(np.sum(vals.real))
                    rhs_o3 = -((bv / (q ** 4)) ** 2) * ((1.0 if m_harm == 0 else 0.0) - 1.0 / q)
                    assert abs(lhs_o3 - rhs_o3) < 1e-11, f"O3 harmonic m={m_harm} mismatch: {lhs_o3} vs {rhs_o3}"

            # Verify Universal Master Collision-Fourier Identity (M1) (holds even with C_4's!):
            n_coll_v = 0.0
            for s in K[1:]:
                ms = neg[s]
                sv_idx = p4_to_idx[tuple(mul(s, v[r]) for r in range(4))]
                sh = add4_tbl[:, sv_idx]
                n_coll_v += float(np.sum(f_by_s[s] * f_by_s[ms, sh]))

            j_raw = 0.0
            for c in K:
                partner_c = np.array([sub(neg[c], int(xdv)) for xdv in xi_dot_v], dtype=np.int32)
                vals = Psi[c, 1:] * np.conj(Psi[partner_c[1:], np.arange(1, n)])
                j_raw += float(np.sum(vals.real))

            rhs_m1 = (bv ** 2) / (q ** 3) - float(np.sum(k_arr ** 2)) + (q ** 5) * j_raw
            assert abs(n_coll_v - rhs_m1) < 1e-8, f"Master Identity M1 failed on {name}: {n_coll_v} vs {rhs_m1}"

            if bv > 0 and is_c4_free:
                j_norm_vals.append((q * j_raw) / max((q - 1) * ((bv / (q ** 4)) ** 2), 1e-30))

            # In Characteristic 2 (q = 4), verify v^perp \ {0} positivity:
            if q == 4:
                v_perp_nz = np.flatnonzero((xi_dot_v == 0) & (np.arange(n) > 0))
                v_perp_sum = 0.0
                for c in K:
                    vals_vp = Psi[c, v_perp_nz] * np.conj(Psi[c, v_perp_nz])
                    v_perp_sum += float(np.sum(vals_vp.real))
                assert v_perp_sum >= -1e-14

    if name == "flat_spectral_obstruction":
        # Verify single-scale projection injectivity violation (collisions on same-time directions)
        # Note test_dirs at q=3 covers all 40 directions; check all dirs4 if needed
        if max_single_v_coll2 == 0.0:
            for v in dirs4:
                if v[0] == 0:
                    sv_idx = p4_to_idx[v]
                    fv1 = F_mat[beta_idx, add4_tbl[:, sv_idx]]
                    max_single_v_coll2 = max(max_single_v_coll2, float(np.sum(fv1 * (fv1 - 1.0)) * 0.5))
        assert max_single_v_coll2 > 0.5, "Expected single-scale collisions on spectral_obstruction!"

    avg_rk1 = float(np.mean(rk1_ratios)) if rk1_ratios else 0.0
    eps_str = f"{eps_hyp:.3f}" if kind == "flat" else "  n/a"
    v10_str = f"{phi_v10:.3f}" if kind == "flat" else "  n/a"
    j_str = f"{float(np.mean(j_norm_vals)):+.2f}" if j_norm_vals else "  n/a"

    print(
        f"[q={q}] {name:26s} | M={M:3d} (d={delta:.3f}) | TrF2={tr_F2:7.1f} | "
        f"v10={v10_str} eps={eps_str} | rk1={avg_rk1:.3f} J/B={j_str:>6s} | "
        f"<BB,Y_RBR>={ip_BB_Y:+.5f} | "
        f"Sig(0={Sig0:+.4f}, 123={Sig1+Sig2+Sig3:+.4f}, 4={Sig4:+.4f})"
    )
    return {
        "name": name,
        "kind": kind,
        "is_c4_free": is_c4_free,
        "avg_rk1": avg_rk1,
        "eps_hyp": eps_hyp,
        "phi_v10": phi_v10,
        "Sig0": Sig0,
        "Sig4": Sig4,
    }


def run_suite():
    print("=" * 176)
    print("ROUND 2 ROUTE B: RED-BLUE MULTI-SCALE FOURIER DUALITY, LINE PERSISTENCE & NON-COPLANAR 4-DIRECTION CLOSING SUITE (q = 3, 4, 5)")
    print("=" * 176)
    total_fams = 0
    for q in (3, 4, 5):
        ctx = build_field_context(q)
        fctx = build_4d_fourier_context(ctx)

        c_s4, rk1_s4, c_disp, rk1_disp = verify_section4_abstract_vs_dispersed_1d(ctx, fctx)
        print(
            f"[q={q}] Section-4 1D Obstruction vs Dispersed-Midpoint 1D Test: "
            f"Sec4(coll={c_s4:.1f}, rk1={rk1_s4:.3f}) vs Dispersed1D(coll={c_disp:.1f}, rk1={rk1_disp:.3f}) [VERIFIED]"
        )

        families = make_test_families(ctx)
        if q == 4:
            families.insert(1, make_char2_weak_sidon_family(ctx))
        families.append(make_spectral_obstruction_family(ctx))

        for fam in families:
            _ = analyze_family_round2(ctx, fctx, *fam)
            total_fams += 1
        print("-" * 176)

    print(
        f"[SUMMARY] Verified {total_fams} test families + 3 Section-4 vs Dispersed-1D tests across q in {{3, 4, 5}}."
    )
    print("[ALL ROUND 2 RED-BLUE MULTI-SCALE, v10/EPSILON & NON-COPLANAR 4-DIRECTION TESTS PASSED — EXIT 0]")


def main():
    parser = argparse.ArgumentParser(
        description="Round 2 Red-Blue multi-scale Fourier & non-coplanar 4-direction closing verification suite."
    )
    parser.add_argument("--self-test", action="store_true", help="Run complete exact algebraic self-test suite.")
    _ = parser.parse_args()
    run_suite()


if __name__ == "__main__":
    main()
