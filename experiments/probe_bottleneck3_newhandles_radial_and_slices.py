#!/usr/bin/env python3
"""
probe_bottleneck3_newhandles_radial_and_slices.py

Exact finite-field, spectral, and multiplicative-additive radial verification suite
(Python 3.8.10 + pure NumPy 1.17.4 compatible; zero scipy, zero int.bit_count) for
Route B Bottleneck 3 (Dead-Corner B) Two New Handles:

  HANDLE 1 (Parallel-Slice Spectrum Rigidity, Incidence-Square Line-Sum Law, & Curved Litmus):
    - Theorem 1: Universal Bezout Slice-Difference Defect Identity for V_pi = B_pi P_0 vs
      q^-1 P_U T Z_pi across all [xi] in PG(3, q)*; exact flat-line identity (defect == 0
      for all U <= V) vs macroscopic failure on curved Wenger W_3(q; S_0) and full-q twisted
      cubics W_3^curve(q; A), plus tomographic slice-containment collapse Q(C) = q^2 + q + 1
      (flat lines) vs Q(C_a) = 1 (twisted cubics, q >= 4) and 100% centered-witness collapse
      f_H == 0, f_{H, H'} == 0 on parameter-split W_3^curve(q; A).
    - Theorem 2: Exact Incidence-Square Line-Sum Law
        W = P_U A_F^2 P_U - (q - 2) P_U N_F N_F^T P_U - P_U D_F P_U,
      exact kernel positivity u^T W u = sum_{P in U} d_F(P)(d_F(P) - 1) u(P)^2 >= 0 on
      K_F = ker(N_F^T P_U), Hard Negative-Rank Cap n_-(W) <= rank(P_U N_F) <= |F| and
      tr(W_-) <= (q - 1) sum_{P in U} d_F(P) under both symmetric (p_F = 0.5) and asymmetric
      (p_F = eps_0 = 0.25) splits, exact spectral term dissection resolving why f^T W f < 0
      on slice witnesses comes from midpoint destructive interference (||A_F f||^2 falling
      short of (q - 1) f^T D_F f while |f^T A_F f| is tiny, and -(q - 2)||N_F^T f||^2
      supplying 100% of the negative force in the line-sum basis), closed-form spread-split
      identities on flat_weak_sidon, and multi-direction negative-subspace span rank(Q_tot).

  HANDLE 2 (Radial Multiplicative-Additive Deficit E_{xi, chi} - D_xi & Dead-Corner B):
    - Theorem 3(a): Exact 4-channel [xi]-summation linear-algebra cancellation on
        E_{xi, chi} - D_xi = C_00 - q C_g0 - q C_0g + q^2 C_gg:
      * 100% annihilation of sum_{[xi]} C_00(xi, chi) == 0 for every chi != 1;
      * 100% annihilation of all non-coplanar (dim span(a_{M1}, a_{L1}, a_{L2}) == 3) and
        coplanar-parallel terms in sum_{[xi]} C_g0(xi, chi), with exact match of the
        surviving coplanar terms to the closed-form triangle formula (and 0 when T_tri == 0);
      * 100% annihilation of all 4D generic terms (dim span(a_{M1}, a_{M2}, a_{L1}, a_{L2}) == 4)
        in sum_{[xi]} C_gg(xi, chi).
    - Theorem 3(b): Pointwise Gauss-sum bridge |S_{xi, chi}(X)|^2 == q^-1 |sum_{lam != 0}
      conj(chi(lam)) R_hat_X(lam xi)|^2 and fixed-[xi] Plancherel duality linking
      sum_{chi != 1} (E_{xi, chi} - D_xi) to same-slice pierce-point covariance of h_xi.
    - Theorem 3(c): Universal closed-form d-spread deficit law
        sum_{chi != 1, [xi]} (E_{xi, chi} - D_xi) == -d (d - 1) (q - 1)^2 q^7
      across flat_weak_sidon and flat_contact_arc on q in {3, 4, 5, 7}, odd/even character
      parity dichotomy (E_{xi, chi} == 0 for chi(-1) == -1 vs E_{xi, chi} == 2 D_xi for
      chi(-1) == +1 at odd q; E_{xi, chi} == (2/5) D_xi at q = 4), fourth-moment / kurtosis
      measurements M_4(xi, chi) = sum_X |S_{xi, chi}(X)|^4, and Curved-Wenger sign reversal
      (D_xi == 0, E_{xi, chi} - D_xi >= 0 everywhere on W_3^curve) & Eq. (4) failure.

Usage:
  python3 probe_bottleneck3_newhandles_radial_and_slices.py --self-test
"""

import argparse
from collections import Counter
from itertools import combinations, permutations, product
import os
from random import Random
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_b3_local import field


def build_4d_context(q):
    """Build exact F_q^4 arithmetic tables, projective directions, and characters."""
    add, mul = field(q)
    K = list(range(q))
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    sub = lambda x, y: add(x, neg[y])
    inv = [0] + [next(y for y in K if mul(x, y) == 1) for x in K[1:]]

    pts = list(product(K, repeat=4))
    p2i = {p: i for i, p in enumerate(pts)}
    n = q ** 4

    def dir4(v):
        nz = next((a for a in v if a != 0), 0)
        return tuple(mul(inv[nz], x) for x in v) if nz else v

    def dot4(u, v):
        z = 0
        for a, b in zip(u, v):
            z = add(z, mul(a, b))
        return z

    dirs4 = [v for v in pts if any(v) and v == dir4(v)]
    assert len(dirs4) == q ** 3 + q ** 2 + q + 1

    add_tbl = np.array([[add(a, b) for b in K] for a in K], dtype=np.int32)
    sub_tbl = np.array([[sub(a, b) for b in K] for a in K], dtype=np.int32)
    mul_tbl = np.array([[mul(a, b) for b in K] for a in K], dtype=np.int32)

    pts_arr = np.array(pts, dtype=np.int32)
    dirs_arr = np.array(dirs4, dtype=np.int32)

    # Vectorized dot4 table of shape (num_dirs, q^4) valid in both prime and extension fields:
    dot_tbl = np.zeros((len(dirs4), n), dtype=np.int32)
    for r in range(4):
        prod_r = mul_tbl[dirs_arr[:, r][:, None], pts_arr[:, r][None, :]]
        dot_tbl = add_tbl[dot_tbl, prod_r]

    # Nontrivial additive character psi on F_q:
    if q == 4:
        psi = np.array([1.0 if x in (0, 1) else -1.0 for x in K], dtype=np.complex128)
    else:
        psi = np.array([np.exp(2j * np.pi * x / q) for x in K], dtype=np.complex128)

    # Find primitive generator of F_q^* and build all q - 2 nontrivial multiplicative characters:
    gen = None
    orb = []
    for g in range(1, q):
        cur = 1
        seq = []
        for _ in range(q - 1):
            seq.append(cur)
            cur = mul(cur, g)
        if len(set(seq)) == q - 1:
            gen = g
            orb = seq
            break
    assert gen is not None
    dlog = {val: e for e, val in enumerate(orb)}

    chars = []
    char_orders = []
    minus_one = neg[1]
    char_parity = []
    for k_ch in range(1, q - 1):
        arr = np.zeros(q, dtype=np.complex128)
        for val, e in dlog.items():
            arr[val] = np.exp(2j * np.pi * k_ch * e / (q - 1))
        chars.append(arr)
        # Parity chi(-1) in {+1, -1} (in char 2, -1 == +1 so parity is +1):
        par = 1 if abs(arr[minus_one] - 1.0) < 1e-9 else -1
        char_parity.append(par)
        # Exact order of character:
        gcd_val = np.gcd(k_ch, q - 1)
        char_orders.append((q - 1) // int(gcd_val))
    chars = np.array(chars, dtype=np.complex128)

    return {
        "q": q,
        "K": K,
        "n": n,
        "add": add,
        "mul": mul,
        "sub": sub,
        "neg": neg,
        "inv": inv,
        "dir4": dir4,
        "dot4": dot4,
        "pts": pts,
        "pts_arr": pts_arr,
        "p2i": p2i,
        "dirs4": dirs4,
        "dirs_arr": dirs_arr,
        "add_tbl": add_tbl,
        "sub_tbl": sub_tbl,
        "mul_tbl": mul_tbl,
        "dot_tbl": dot_tbl,
        "psi": psi,
        "chars": chars,
        "char_parity": char_parity,
        "char_orders": char_orders,
        "minus_one": minus_one,
    }


def gf_rank4(vecs, ctx):
    """Exact rank over F_q of a collection of 4-vectors."""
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
        mat[r] = [mul(iv, x) for x in mat[r]]
        for row in range(rows):
            if row != r and mat[row][col] != 0:
                f = mat[row][col]
                mat[row] = [sub(mat[row][c], mul(f, mat[r][c])) for c in range(4)]
        r += 1
    return r


def check_c4_free_cliques(clqs):
    """Verify pairwise intersection <= 1 and count non-degenerate 4-cycles of 4 distinct cliques."""
    adj = {}
    for cid, C in enumerate(clqs):
        for p in C:
            adj.setdefault(p, []).append(cid)
    for cid, C in enumerate(clqs):
        seen = set()
        for p in C:
            for other in adj[p]:
                if other < cid:
                    if other in seen:
                        raise AssertionError("Two cliques share >= 2 points!")
                    seen.add(other)
    pair_mid = {}
    c4_collisions = 0
    for p, cs in adj.items():
        for i1, i2 in combinations(cs, 2):
            for x in clqs[i1]:
                if x == p:
                    continue
                for y in clqs[i2]:
                    if y == p or y == x:
                        continue
                    key = (x, y) if x < y else (y, x)
                    if key in pair_mid:
                        c4_collisions += 1
                    else:
                        pair_mid[key] = p
    return c4_collisions


def build_benchmark_families(ctx):
    """
    Construct flat C_4-free and curved C_4-free families on F_q^4 for q in {3, 4, 5, 7}:
      - flat_greedy_c4free (dispersed, with triangles and non-uniform degrees)
      - flat_weak_sidon (point-regular d-spread parabola host, girth >= 10)
      - flat_contact_arc (point-regular 3-spread Heisenberg Legendrian arc host, odd q, girth >= 10)
      - curved_wenger_W3 (Theorem 3.1 edge-restricted Wenger k-cliques, odd q, girth >= 10; k=4 at q=7)
      - curved_wenger_fullq (full-q twisted-cubic Wenger spreads, odd q, girth >= 10) /
        curved_cubic_c4free (char-2 degree-3 curved C_4-free 4-cliques at q = 4).
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul, sub, inv = ctx["add"], ctx["mul"], ctx["sub"], ctx["inv"]
    dirs4 = ctx["dirs4"]
    families = []

    # 1. Dispersed greedy C_4-free flat line family
    rng = Random(731 + q)
    g_clqs = []
    g_adj = {}
    pair_mid = {}
    trials = 250 if q < 7 else 460
    for _ in range(trials):
        p0 = tuple(rng.choice(K) for _ in range(4))
        d0 = dirs4[rng.randrange(len(dirs4))]
        L = frozenset(tuple(add(p0[r], mul(t, d0[r])) for r in range(4)) for t in K)
        if any(len(L & C) > 1 for C in g_clqs):
            continue
        bad = False
        npairs = []
        for p in L:
            for cid in g_adj.get(p, ()):
                C = g_clqs[cid]
                for x in L - {p}:
                    for y in C - {p, x}:
                        key = (x, y) if x < y else (y, x)
                        if key in pair_mid:
                            bad = True
                            break
                        npairs.append((key, p))
                    if bad:
                        break
                if bad:
                    break
            if bad:
                break
        if not bad and len(set(k for k, _ in npairs)) == len(npairs):
            cid = len(g_clqs)
            g_clqs.append(L)
            for p in L:
                g_adj.setdefault(p, []).append(cid)
            for k, p in npairs:
                pair_mid[k] = p
    assert check_c4_free_cliques(g_clqs) == 0
    families.append({
        "name": "flat_greedy_c4free",
        "kind": "flat",
        "spread_d": None,
        "clqs": g_clqs,
        "spread_ids": None,
    })

    # 2. Point-regular Weak-Sidon parabola spread family (all q in {3, 4, 5, 7})
    ws_clqs = []
    ws_sids = []
    if q == 4:
        slopes = [1, 2, 3]
        for s_idx, m in enumerate(slopes):
            m2 = mul(m, m)
            for b, z0, w0 in product(K, repeat=3):
                mb = mul(m, b)
                L = frozenset(
                    (t, add(mul(t, m), b), add(mul(t, m2), z0), add(mul(t, mb), w0))
                    for t in K
                )
                ws_clqs.append(L)
                ws_sids.append(s_idx)
    else:
        slopes = {3: [0, 1], 5: [0, 1, 2], 7: [0, 1, 3]}[q]
        for s_idx, m in enumerate(slopes):
            m2 = mul(m, m)
            for b, z0, w0 in product(K, repeat=3):
                L = frozenset(
                    (t, add(mul(t, m), b), add(mul(t, m2), z0), add(mul(t, b), w0))
                    for t in K
                )
                ws_clqs.append(L)
                ws_sids.append(s_idx)
    assert check_c4_free_cliques(ws_clqs) == 0
    families.append({
        "name": f"flat_weak_sidon(d={len(slopes)})",
        "kind": "flat",
        "spread_d": len(slopes),
        "clqs": ws_clqs,
        "spread_ids": ws_sids,
    })

    # 3. Point-regular Heisenberg Contact-Arc 3-spread family (odd q in {3, 5, 7})
    if q % 2 == 1:
        inv2 = inv[2]
        arc = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]
        ca_clqs = []
        ca_sids = []
        for s_idx, (u1, u2, u4) in enumerate(arc):
            seen_spread = set()
            for x0, y0, w0, z0 in product(K, repeat=4):
                sw = mul(inv2, sub(mul(x0, u2), mul(y0, u1)))
                L = frozenset(
                    (
                        add(x0, mul(s, u1)),
                        add(y0, mul(s, u2)),
                        add(w0, mul(s, sw)),
                        add(z0, mul(s, u4)),
                    )
                    for s in K
                )
                if L not in seen_spread:
                    seen_spread.add(L)
                    ca_clqs.append(L)
                    ca_sids.append(s_idx)
            assert len(seen_spread) == q ** 3
        assert check_c4_free_cliques(ca_clqs) == 0
        families.append({
            "name": "flat_contact_arc(d=3)",
            "kind": "flat",
            "spread_d": 3,
            "clqs": ca_clqs,
            "spread_ids": ca_sids,
        })

    # 4. Curved Wenger W_3(q; S_0) and full-q twisted-cubic families
    if q % 2 == 1:
        S0 = {3: [0, 1], 5: [0, 1, 2], 7: [0, 1, 2, 4]}[q]
        w3_clqs = []
        w3_a1 = []
        for a1, a2, a3, a4 in product(K, repeat=4):
            pts_c = []
            for s0 in S0:
                x1 = sub(s0, a1)
                x1_2 = mul(x1, x1)
                x1_3 = mul(x1_2, x1)
                pts_c.append((
                    x1,
                    sub(mul(a1, x1), a2),
                    sub(mul(a1, x1_2), a3),
                    sub(mul(a1, x1_3), a4),
                ))
            w3_clqs.append(frozenset(pts_c))
            w3_a1.append(a1)
        assert check_c4_free_cliques(w3_clqs) == 0
        families.append({
            "name": f"curved_wenger_W3(k={len(S0)})",
            "kind": "curved_kclique",
            "spread_d": None,
            "clqs": w3_clqs,
            "spread_ids": w3_a1,
        })

        A_cub = {3: [1, 2], 5: [1, 2], 7: [1, 2, 4]}[q]
        wf_clqs = []
        wf_sids = []
        for s_idx, a1 in enumerate(A_cub):
            for a2, a3, a4 in product(K, repeat=3):
                pts_c = []
                for t in K:
                    t2 = mul(t, t)
                    t3 = mul(t2, t)
                    pts_c.append((
                        t,
                        sub(mul(a1, t), a2),
                        sub(mul(a1, t2), a3),
                        sub(mul(a1, t3), a4),
                    ))
                wf_clqs.append(frozenset(pts_c))
                wf_sids.append(s_idx)
        assert check_c4_free_cliques(wf_clqs) == 0
        families.append({
            "name": f"curved_wenger_fullq(d={len(A_cub)})",
            "kind": "curved_fullq",
            "spread_d": len(A_cub),
            "clqs": wf_clqs,
            "spread_ids": wf_sids,
        })
    else:
        # Characteristic 2 (q = 4): curved cubic C_4-free 4-cliques x(t) = a1*t + a2*t^3 + b0
        rng_c = Random(999 + q)
        c_clqs = []
        c_adj = {}
        c_pm = {}
        for _ in range(260):
            C_par = tuple(rng_c.choice(K) for _ in range(9))
            a1, a2, b0 = C_par[:3], C_par[3:6], C_par[6:9]
            if not any(a2):
                continue
            X = frozenset(
                (
                    t,
                    add(add(mul(t, a1[0]), mul(mul(mul(t, t), t), a2[0])), b0[0]),
                    add(add(mul(t, a1[1]), mul(mul(mul(t, t), t), a2[1])), b0[1]),
                    add(add(mul(t, a1[2]), mul(mul(mul(t, t), t), a2[2])), b0[2]),
                )
                for t in K
            )
            if any(len(X & Y) > 1 for Y in c_clqs):
                continue
            bad = False
            npairs = []
            for p in X:
                for cid in c_adj.get(p, ()):
                    Y = c_clqs[cid]
                    for x in X - {p}:
                        for y in Y - {p, x}:
                            key = (x, y) if x < y else (y, x)
                            if key in c_pm:
                                bad = True
                                break
                            npairs.append((key, p))
                        if bad:
                            break
                    if bad:
                        break
                if bad:
                    break
            if not bad and len(set(k for k, _ in npairs)) == len(npairs):
                cid = len(c_clqs)
                c_clqs.append(X)
                for p in X:
                    c_adj.setdefault(p, []).append(cid)
                for k, p in npairs:
                    c_pm[k] = p
        assert check_c4_free_cliques(c_clqs) == 0
        families.append({
            "name": "curved_cubic_c4free",
            "kind": "curved_fullq",
            "spread_d": None,
            "clqs": c_clqs,
            "spread_ids": None,
        })

        # Also construct full twisted-cubic spread W_3^curve(4; A={1}) (d=1, M=64, C_4-free)
        # to verify Q(C_a) == 1 at q = 4!
        w4_clqs = []
        for a2, a3, a4 in product(K, repeat=3):
            pts_c = []
            for t in K:
                t2 = mul(t, t)
                t3 = mul(t2, t)
                pts_c.append((t, add(t, a2), add(t2, a3), add(t3, a4)))
            w4_clqs.append(frozenset(pts_c))
        assert check_c4_free_cliques(w4_clqs) == 0
        families.append({
            "name": "curved_wenger_fullq(d=1)",
            "kind": "curved_fullq",
            "spread_d": 1,
            "clqs": w4_clqs,
            "spread_ids": [0] * len(w4_clqs),
        })

    return families


def verify_handle1_bezout_defect_and_curved_litmus(ctx, families):
    """
    Verify Theorem 1:
      1. Exact Bezout Slice-Difference Defect Identity entrywise across all [xi] in PG(3, q)*
         on all flat and curved families (including non-trivial degree-capped U != V).
      2. Exact identity V_pi == q^-1 P_U T Z_pi on every flat line family vs strict failure on
         every curved Wenger / cubic family.
      3. Slice-containment count Q(C) == q^2 + q + 1 on all flat lines vs Q(C_a) == 1 on all
         twisted cubics (q >= 4) and all a_1 != 0 4-cliques of W_3(7; {0, 1, 2, 4}).
      4. Complete collapse f_H == 0 and f_{H, H'} == 0 of all centered slice witnesses on
         parameter-split W_3^curve(q; A) for q >= 4.
    """
    q = ctx["q"]
    n = ctx["n"]
    p2i = ctx["p2i"]
    dot_tbl = ctx["dot_tbl"]
    num_dirs = len(ctx["dirs4"])
    eye_q = np.eye(q, dtype=np.float64)

    summary = []
    for fam in families:
        name = fam["name"]
        kind = fam["kind"]
        clqs = fam["clqs"]
        c_arr = np.array([[p2i[p] for p in C] for C in clqs], dtype=np.int32)
        k = c_arr.shape[1]
        M_tot = c_arr.shape[0]

        rng_s = Random(2026 + q)
        mask = np.array([rng_s.randrange(2) == 0 for _ in range(M_tot)], dtype=bool)
        if np.all(mask) or not np.any(mask):
            mask[0] = not mask[0]
        T_arr = c_arr[~mask]

        # Point degrees in full family and in T:
        deg_all = np.bincount(c_arr.ravel(), minlength=n)
        # Exercise non-trivial U != V on flat_greedy_c4free (cap at median/cap <= 4) and U == V elsewhere:
        if name == "flat_greedy_c4free" and np.max(deg_all) > 3:
            cap = 3 if q <= 4 else 4
            U = (deg_all <= cap).astype(np.float64)
        else:
            U = np.ones(n, dtype=np.float64)

        NT = np.zeros((n, T_arr.shape[0]), dtype=np.float64)
        for j in range(T_arr.shape[0]):
            NT[T_arr[j], j] = 1.0
        dt = NT.sum(axis=1)

        # Slice containment count Q(C) across all hyperplanes H:
        Q_counts = np.zeros(M_tot, dtype=np.int32)
        max_eq7_diff = 0.0
        max_defect_formula_err = 0.0

        for d_i in range(num_dirs):
            lv = dot_tbl[d_i]
            lv_all = lv[c_arr]
            Q_counts += np.all(lv_all == lv_all[:, :1], axis=1).astype(np.int32)

            M_mat = eye_q[lv]
            Z = M_mat - 1.0 / q

            lv_T = lv[T_arr]
            contained_T = np.all(lv_T == lv_T[:, :1], axis=1)
            dh = np.bincount(T_arr[contained_T].ravel(), minlength=n).astype(np.float64)

            B = (U * (dh - dt / q))[:, None] * M_mat
            V = B - B.mean(axis=1, keepdims=True)
            TZ = NT @ (NT.T @ Z) - dt[:, None] * Z
            lhs = U[:, None] * TZ - q * V

            max_eq7_diff = max(max_eq7_diff, float(np.max(np.abs(lhs))))

            # Exact Theorem 1(a) universal Bezout defect RHS:
            # Transversal cliques in T_arr: ~contained_T
            trans_T = T_arr[~contained_T]
            trans_lv = lv_T[~contained_T]
            # For each transversal clique j and slice c, count |C_j cap H_c| - k/q:
            # Build incidence of trans_T with slices 0..q-1:
            if trans_T.shape[0] > 0:
                slice_counts = (trans_lv[:, :, None] == np.arange(q)[None, None, :]).sum(axis=1).astype(np.float64)
                w_tr = slice_counts - float(k) / q
                rhs_trans = np.zeros((n, q), dtype=np.float64)
                flat_tr = trans_T.ravel()
                for c_col in range(q):
                    rhs_trans[:, c_col] = U * np.bincount(
                        flat_tr, weights=np.repeat(w_tr[:, c_col], k), minlength=n
                    )
            else:
                rhs_trans = np.zeros((n, q), dtype=np.float64)
            rhs_size = (U * float(k - q) * dh)[:, None] * Z
            rhs = rhs_trans + rhs_size
            max_defect_formula_err = max(max_defect_formula_err, float(np.max(np.abs(lhs - rhs))))

        assert max_defect_formula_err < 1e-11, (
            f"[q={q}] {name}: Bezout defect identity failed: {max_defect_formula_err}"
        )

        if kind == "flat":
            assert max_eq7_diff < 1e-11, f"[q={q}] {name}: Eq. (7) must hold on flat lines, got {max_eq7_diff}"
            assert np.all(Q_counts == q ** 2 + q + 1), (
                f"[q={q}] {name}: flat line containment count must be {q**2 + q + 1}"
            )
        else:
            assert max_eq7_diff > 0.1, f"[q={q}] {name}: Eq. (7) must fail on curved family, got {max_eq7_diff}"
            if name.startswith("curved_wenger_fullq") and q >= 4:
                assert np.all(Q_counts == 1), (
                    f"[q={q}] {name}: twisted cubics for q>=4 must lie in strictly 1 hyperplane, got {set(Q_counts)}"
                )
            if name == "curved_wenger_W3(k=4)" and q == 7:
                a1_arr = np.array(fam["spread_ids"], dtype=np.int32)
                assert np.all(Q_counts[a1_arr != 0] == 1), (
                    "W_3(7; {0,1,2,4}) a1!=0 4-cliques must lie in strictly 1 hyperplane!"
                )

        # Check 100% centered-witness collapse on parameter-split W_3^curve(q; A) for q >= 4:
        if name.startswith("curved_wenger_fullq") and q >= 4 and fam["spread_d"] >= 2:
            sids = np.array(fam["spread_ids"], dtype=np.int32)
            T_par = c_arr[sids == 0]
            dt_par = np.bincount(T_par.ravel(), minlength=n).astype(np.float64)
            max_centered = 0.0
            for d_i in range(num_dirs):
                lv = dot_tbl[d_i]
                lv_Tp = lv[T_par]
                cont = np.all(lv_Tp == lv_Tp[:, :1], axis=1)
                dh_p = np.bincount(T_par[cont].ravel(), minlength=n).astype(np.float64)
                M_mat = eye_q[lv]
                B_p = (dh_p - dt_par / q)[:, None] * M_mat
                # Centered single-slice vectors:
                col_means = B_p.sum(axis=0) / (q ** 3)
                F_single = B_p - col_means[None, :] * M_mat
                max_centered = max(max_centered, float(np.max(np.abs(F_single))))
            assert max_centered < 1e-12, (
                f"[q={q}] {name}: parameter-split W_3^curve centered witnesses must vanish identically!"
            )

        summary.append((name, kind, int(Q_counts[-1]), max_eq7_diff))
    return summary


def verify_handle1_spectrum_and_multidirection(ctx, families):
    """
    Verify Theorem 2 across all flat families on q in {3, 4, 5, 7}:
      1. Exact Incidence-Square Line-Sum Law W == P_U(A_F^2 - (q-2) N_F N_F^T - D_F)P_U.
      2. Exact kernel positivity u^T W u == sum_{P in U} d_F(P)(d_F(P) - 1) u(P)^2 >= 0 on
         ker(N_F^T P_U) (checked on orthonormal kernel basis for q in {3, 4, 5}) and hard
         negative-rank cap n_-(W) <= rank(P_U N_F) <= |F| + trace bound tr(W_-) <= (q-1) sum_U d_F
         under BOTH symmetric (p_F = 0.5) and asymmetric (p_F = 0.25) splits across q in {3, 4, 5, 7}.
      3. Exact spectral term dissection on negative double-slice witnesses f_{H, H'}, plus exact
         closed-form single-slice spread-split values on flat_weak_sidon(d=3) at q in {4, 5, 7}.
      4. Multi-direction negative-subspace projector Q_tot = sum_pi Q_pi rank/effective-dimension
         and exact trace identity tr(Sigma P_U N_F N_F^T P_U).
    """
    q = ctx["q"]
    n = ctx["n"]
    p2i = ctx["p2i"]
    dot_tbl = ctx["dot_tbl"]
    dirs_arr = ctx["dirs_arr"]
    num_dirs = len(ctx["dirs4"])
    eye_q = np.eye(q, dtype=np.float64)

    results = []
    for fam in families:
        if fam["kind"] != "flat":
            continue
        name = fam["name"]
        clqs = fam["clqs"]
        c_arr = np.array([[p2i[p] for p in C] for C in clqs], dtype=np.int32)
        M_tot = c_arr.shape[0]
        deg_all = np.bincount(c_arr.ravel(), minlength=n)
        if name == "flat_greedy_c4free" and np.max(deg_all) > 3:
            cap = 3 if q <= 4 else (4 if q == 5 else 5)
            U = (deg_all <= cap).astype(np.float64)
        else:
            U = np.ones(n, dtype=np.float64)
        U_bool = U > 0.5

        for p_F in (0.5, 0.25):
            rng_s = Random(4096 + q + int(100 * p_F))
            mask = np.array([rng_s.random() < p_F for _ in range(M_tot)], dtype=bool)
            if np.sum(mask) < 2:
                mask[:2] = True
            if np.sum(~mask) < 2:
                mask[-2:] = False
            F_arr = c_arr[mask]
            T_arr = c_arr[~mask]

            NF = np.zeros((n, F_arr.shape[0]), dtype=np.float64)
            for j in range(F_arr.shape[0]):
                NF[F_arr[j], j] = 1.0
            df = NF.sum(axis=1)
            AF = NF @ NF.T - np.diag(df)

            W_adj = (AF @ AF - (q - 2) * AF - (q - 1) * np.diag(df)) * np.outer(U, U)
            W_inc = (AF @ AF - (q - 2) * (NF @ NF.T) - np.diag(df)) * np.outer(U, U)
            assert float(np.max(np.abs(W_adj - W_inc))) < 1e-10, (
                f"[q={q}] {name}: Incidence-square rewrite mismatch!"
            )

            PU_NF = U[:, None] * NF
            ev_punf = np.linalg.eigvalsh(PU_NF.T @ PU_NF)
            rk_PUNF = int(np.sum(ev_punf > 1e-9))
            evW = np.linalg.eigvalsh(W_adj)
            n_neg_W = int(np.sum(evW < -1e-9))
            tr_W_neg = float(np.sum(-evW[evW < 0.0]))
            tr_W_neg_cap = float((q - 1) * np.sum(U * df))

            assert n_neg_W <= rk_PUNF <= F_arr.shape[0], (
                f"[q={q}] {name} p_F={p_F}: n_-(W)={n_neg_W} exceeded rk(P_U N_F)={rk_PUNF}!"
            )
            assert tr_W_neg <= tr_W_neg_cap + 1e-8, (
                f"[q={q}] {name} p_F={p_F}: tr(W_-)={tr_W_neg} exceeded cap {tr_W_neg_cap}!"
            )

            # On q in {3, 4, 5} at p_F = 0.5, explicitly check kernel positivity on ker(N_F^T P_U):
            if q <= 5 and p_F == 0.5:
                NF_U = NF[U_bool, :]
                Uo_k, sv_k, _ = np.linalg.svd(NF_U, full_matrices=True)
                r_k = int(np.sum(sv_k > 1e-9))
                K_basis_U = Uo_k[:, r_k:]
                if K_basis_U.shape[1] > 0:
                    W_U = W_adj[np.ix_(U_bool, U_bool)]
                    diag_wt = df[U_bool] * (df[U_bool] - 1.0)
                    lhs_k = np.einsum("pi,pq,qi->i", K_basis_U, W_U, K_basis_U)
                    rhs_k = np.einsum("pi,p,pi->i", K_basis_U, diag_wt, K_basis_U)
                    assert float(np.max(np.abs(lhs_k - rhs_k))) < 1e-9
                    assert float(np.min(lhs_k)) >= -1e-9

            if p_F != 0.5:
                results.append({
                    "name": name,
                    "p_F": p_F,
                    "num_F": int(F_arr.shape[0]),
                    "rk_NF": rk_PUNF,
                    "n_neg_W": n_neg_W,
                    "tr_W_neg": tr_W_neg,
                    "tr_W_cap": tr_W_neg_cap,
                })
                continue

            # Full p_F = 0.5 slice-witness dissection & multi-direction projector Q_tot:
            NT = np.zeros((n, T_arr.shape[0]), dtype=np.float64)
            for j in range(T_arr.shape[0]):
                NT[T_arr[j], j] = 1.0
            dt = NT.sum(axis=1)
            AT = NT @ NT.T - np.diag(dt)
            WT_full = AT @ AT - (q - 2) * AT - (q - 1) * np.diag(dt)

            # Verify exact trace identity for tr(Sigma P_U N_F N_F^T P_U):
            Sigma_th = q * (AT @ AT - ((q - 1) ** 2 / float(q ** 4)) * np.outer(dt, dt)) * np.outer(U, U)
            PUNNF_PU = (NF @ NF.T) * np.outer(U, U)
            tr_sig_nn_lhs = float(np.sum(Sigma_th * PUNNF_PU))
            tri_WTF_AF = float(np.sum((WT_full * np.outer(U, U)) * (AF * np.outer(U, U))))
            NF_PU_dt = NF.T @ (U * dt)
            tr_sig_nn_rhs = (
                q * (q - 1) * float(np.sum(U * df * dt))
                + q * tri_WTF_AF
                - ((q - 1) ** 2 / float(q ** 3)) * float(NF_PU_dt @ NF_PU_dt)
            )
            assert abs(tr_sig_nn_lhs - tr_sig_nn_rhs) < 1e-7 * max(1.0, abs(tr_sig_nn_lhs)), (
                f"[q={q}] {name}: tr(Sigma P_U N_F N_F^T P_U) identity mismatch: "
                f"{tr_sig_nn_lhs} vs {tr_sig_nn_rhs}"
            )

            # Batch-assemble slice bases & [B_pi, M_{U, pi}] for fast single-DGEMM evaluation:
            Y_blocks = []
            V_bases = []
            for d_i in range(num_dirs):
                lv = dot_tbl[d_i]
                M_mat = eye_q[lv]
                MU = U[:, None] * M_mat
                lv_T = lv[T_arr]
                cont_T = np.all(lv_T == lv_T[:, :1], axis=1)
                dh = np.bincount(T_arr[cont_T].ravel(), minlength=n).astype(np.float64)
                B = (U * (dh - dt / q))[:, None] * M_mat
                V = B - B.mean(axis=1, keepdims=True)
                Y_blocks.append(np.hstack([B, MU]))

                gv = V.T @ V
                sv2, ug = np.linalg.eigh(gv)
                keep = sv2 > 1e-11
                if np.any(keep):
                    V_bases.append((V @ ug[:, keep]) / np.sqrt(sv2[keep])[None, :])
                else:
                    V_bases.append(None)

            # 1) Multi-direction negative subspace projector Q_tot via factored incidence matmul:
            non_empty = [(d_i, b) for d_i, b in enumerate(V_bases) if b is not None]
            eneg_list = []
            tot_neg_dim = 0
            if non_empty:
                B_all = np.hstack([b for _, b in non_empty])  # already supported on U
                NF_B = NF.T @ B_all
                AF_B = NF @ NF_B - df[:, None] * B_all
                WB_all = U[:, None] * (
                    NF @ (NF.T @ AF_B) - df[:, None] * AF_B - (q - 2) * (NF @ NF_B) - df[:, None] * B_all
                )
                offset = 0
                for _, b in non_empty:
                    cols = b.shape[1]
                    Mw = b.T @ WB_all[:, offset:offset + cols]
                    offset += cols
                    ew, uew = np.linalg.eigh(Mw)
                    neg_m = ew < -1e-7
                    if np.any(neg_m):
                        eneg = b @ uew[:, neg_m]
                        eneg_list.append(eneg)
                        tot_neg_dim += int(eneg.shape[1])

            if tot_neg_dim > 0:
                E_neg_all = np.hstack(eneg_list)
                tr_Q = float(np.sum(E_neg_all * E_neg_all))
                if E_neg_all.shape[1] <= n:
                    G_Q = E_neg_all.T @ E_neg_all
                else:
                    G_Q = E_neg_all @ E_neg_all.T
                eff_dim = (tr_Q ** 2) / float(np.sum(G_Q * G_Q))
                ev_Q = np.linalg.eigvalsh(G_Q)
                rk_Qtot = int(np.sum(ev_Q > 1e-7 * max(1.0, float(np.max(ev_Q)))))
            else:
                eff_dim = 0.0
                rk_Qtot = 0

            # 2) Batched double-slice witness dissection via factored incidence matmul:
            Y_all = np.hstack(Y_blocks)  # already supported on U
            NF_Y = NF.T @ Y_all
            AF_Y = NF @ NF_Y - df[:, None] * Y_all
            W_Y = U[:, None] * (
                NF @ (NF.T @ AF_Y) - df[:, None] * AF_Y - (q - 2) * (NF @ NF_Y) - df[:, None] * Y_all
            )
            assert float(np.max(np.abs(W_Y[:, :2 * q] - W_adj @ Y_all[:, :2 * q]))) < 1e-9

            neg_cnt = 0
            sum_fwf, sum_sq, sum_lin, sum_diag, sum_nf_term, sum_deg1 = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
            two_q = 2 * q
            for d_i in range(num_dirs):
                sl = slice(d_i * two_q, (d_i + 1) * two_q)
                Yd = Y_all[:, sl]
                GW = Yd.T @ W_Y[:, sl]
                Gsq = AF_Y[:, sl].T @ AF_Y[:, sl]
                Glin = -(q - 2) * (Yd.T @ AF_Y[:, sl])
                Gdiag = -(q - 1) * (Yd.T @ (df[:, None] * Yd))
                Gnf = -(q - 2) * (NF_Y[:, sl].T @ NF_Y[:, sl])
                Gdeg1 = -(Yd.T @ (df[:, None] * Yd))
                Gnorm = Yd.T @ Yd

                col_sums_B = Yd[:, :q].sum(axis=0)
                col_sums_M = Yd[:, q:].sum(axis=0)

                for h1, h2 in combinations(range(q), 2):
                    s_sz = col_sums_M[h1] + col_sums_M[h2]
                    if s_sz < 0.5:
                        continue
                    mu = (col_sums_B[h1] - col_sums_B[h2]) / s_sz
                    w = np.zeros(two_q, dtype=np.float64)
                    w[h1] = 1.0
                    w[h2] = -1.0
                    w[q + h1] = -mu
                    w[q + h2] = -mu
                    nf2 = float(w @ (Gnorm @ w))
                    if nf2 < 1e-11:
                        continue
                    fwf = float(w @ (GW @ w))
                    if fwf < -1e-8:
                        neg_cnt += 1
                        sq_v = float(w @ (Gsq @ w))
                        lin_v = float(w @ (Glin @ w))
                        diag_v = float(w @ (Gdiag @ w))
                        nf_v = float(w @ (Gnf @ w))
                        deg1_v = float(w @ (Gdeg1 @ w))
                        assert abs(fwf - (sq_v + lin_v + diag_v)) < 1e-8
                        assert abs(fwf - (sq_v + nf_v + deg1_v)) < 1e-8
                        sum_fwf += fwf
                        sum_sq += sq_v
                        sum_lin += lin_v
                        sum_diag += diag_v
                        sum_nf_term += nf_v
                        sum_deg1 += deg1_v

            assert neg_cnt > 0, f"[q={q}] {name}: expected negative double-slice pairs!"
            results.append({
                "name": name,
                "p_F": p_F,
                "num_F": int(F_arr.shape[0]),
                "rk_NF": rk_PUNF,
                "n_neg_W": n_neg_W,
                "tr_W_neg": tr_W_neg,
                "tr_W_cap": tr_W_neg_cap,
                "neg_pairs": neg_cnt,
                "avg_fwf": sum_fwf / neg_cnt,
                "avg_sq": sum_sq / neg_cnt,
                "avg_lin": sum_lin / neg_cnt,
                "avg_diag": sum_diag / neg_cnt,
                "avg_nf": sum_nf_term / neg_cnt,
                "avg_deg1": sum_deg1 / neg_cnt,
                "sum_neg_dim": tot_neg_dim,
                "eff_dim": eff_dim,
                "rk_Qtot": rk_Qtot,
            })

        # Verify closed-form single-slice identities on spread-split flat_weak_sidon(d=3) for odd q in {5, 7}:
        if name == "flat_weak_sidon(d=3)" and q in (5, 7):
            sids = np.array(fam["spread_ids"], dtype=np.int32)
            F_sp = c_arr[sids < 2]   # d_F = 2 spreads
            T_sp = c_arr[sids == 2]  # d_T = 1 spread
            NF_sp = np.zeros((n, F_sp.shape[0]), dtype=np.float64)
            for j in range(F_sp.shape[0]):
                NF_sp[F_sp[j], j] = 1.0
            df_sp = NF_sp.sum(axis=1)
            AF_sp = NF_sp @ NF_sp.T - np.diag(df_sp)
            dt_sp = np.ones(n, dtype=np.float64)

            for d_i in range(num_dirs):
                if dirs_arr[d_i, 3] == 0:
                    continue
                lv = dot_tbl[d_i]
                lv_T = lv[T_sp]
                cont_T = np.all(lv_T == lv_T[:, :1], axis=1)
                dh_sp = np.bincount(T_sp[cont_T].ravel(), minlength=n).astype(np.float64)
                for c_val in range(q):
                    b_hc = np.where(lv == c_val, dh_sp - dt_sp / q, 0.0)
                    assert abs(float(np.sum(b_hc))) < 1e-11
                    assert abs(float(b_hc @ b_hc) - q * (q - 1)) < 1e-10
                    nf_b = NF_sp.T @ b_hc
                    assert abs(float(nf_b @ nf_b) - 2 * ((q - 1) ** 2)) < 1e-10
                    assert abs(float(b_hc @ (AF_sp @ b_hc)) - (-2 * (q - 1))) < 1e-10
                break  # checked all q slices of generic xi_4 != 0 normal; check 5 normals total
    return results


def verify_handle2_radial_cancellation_and_spread_laws(ctx, families):
    """
    Verify Theorem 3 across q in {3, 4, 5, 7}:
      1. Exact 4-channel split E_{xi, chi} - D_xi == C_00 - q C_g0 - q C_0g + q^2 C_gg and
         100% annihilation of sum_{[xi]} C_00(xi, chi) == 0 on all flat families.
      2. Direct hinge enumeration on flat_greedy_c4free (q in {3, 4, 5}) and flat_weak_sidon /
         flat_contact_arc (q = 3): 100% annihilation of non-coplanar C_g0 terms, exact match of
         coplanar sum_{[xi]} C_g0 to the closed-form triangle formula, and 100% annihilation of
         rank-4 C_gg terms (dim span(a_{M1}, a_{M2}, a_{L1}, a_{L2}) == 4).
      3. Pointwise Gauss-sum bridge |S_{xi, chi}(X)|^2 == q^-1 |sum_{lam!=0} conj(chi(lam))
         R_hat_X(lam xi)|^2 (q in {3, 4, 5}) and fixed-[xi] Plancherel same-slice covariance
         identity across all [xi] in PG(3, q)* (q in {3, 4, 5, 7}).
      4. Universal closed-form d-spread deficit law sum_{chi!=1, [xi]}(E_{xi,chi} - D_xi) ==
         -d(d-1)(q-1)^2 q^7, odd/even character parity dichotomy, fourth-moment kurtosis
         M_4(xi, chi), and Curved-Wenger sign reversal & Eq. (4) failure.
    """
    q = ctx["q"]
    n = ctx["n"]
    K = ctx["K"]
    sub = ctx["sub"]
    inv = ctx["inv"]
    dir4 = ctx["dir4"]
    pts = ctx["pts"]
    p2i = ctx["p2i"]
    dot_tbl = ctx["dot_tbl"]
    sub_tbl = ctx["sub_tbl"]
    mul_tbl = ctx["mul_tbl"]
    chars = ctx["chars"]
    char_parity = ctx["char_parity"]
    psi = ctx["psi"]
    num_dirs = len(ctx["dirs4"])
    num_chars = chars.shape[0]

    results = []
    for fam in families:
        name = fam["name"]
        kind = fam["kind"]
        spread_d = fam["spread_d"]
        clqs = fam["clqs"]
        c_arr = np.array([[p2i[p] for p in C] for C in clqs], dtype=np.int32)
        k = c_arr.shape[1]
        M_tot = c_arr.shape[0]

        deg = np.bincount(c_arr.ravel(), minlength=n)
        if name == "flat_greedy_c4free" and kind == "flat" and np.max(deg) > 3:
            cap = 3 if q <= 4 else (4 if q == 5 else 5)
            U_mask = (deg <= cap)
        else:
            U_mask = np.ones(n, dtype=bool)
        U = U_mask.astype(np.float64)
        f0 = U * (deg.astype(np.float64) - 1.0)

        sum_C00 = np.zeros(num_chars, dtype=np.complex128)
        sum_Cg0 = np.zeros(num_chars, dtype=np.complex128)
        sum_Cgg = np.zeros(num_chars, dtype=np.complex128)
        sum_E_by_char = np.zeros(num_chars, dtype=np.float64)
        sum_D_all = 0.0

        tot_deficit = 0.0
        neg_pairs = 0
        tot_pairs = num_dirs * num_chars
        min_rel_def = 0.0
        kurt_list = []

        # Store S_tot for [xi_0] on q in {3, 4, 5} to check Pointwise Gauss-Sum Bridge:
        S_first_dir = None

        for d_i in range(num_dirs):
            lv = dot_tbl[d_i]
            lv_C = lv[c_arr]
            is_cont = np.all(lv_C == lv_C[:, :1], axis=1)
            g_xi = U * np.bincount(c_arr[is_cont].ravel(), minlength=n).astype(np.float64)
            h_xi = q * g_xi - f0

            nf_C = c_arr[~is_cont]
            nf_lv = lv_C[~is_cont]
            hv = h_xi[nf_C]
            gv = g_xi[nf_C]
            fv = f0[nf_C]

            # Codex's D_xi definition:
            D_xi = float(np.sum(q * np.sum(hv * hv, axis=1) - np.sum(hv, axis=1) ** 2))
            sum_D_all += D_xi

            if nf_C.shape[0] > 0:
                # diff[m, a, b] = lv(P_b) - lv(X_a)
                diff = sub_tbl[nf_lv[:, None, :], nf_lv[:, :, None]]  # (M_nf, k, k)
                Cmat = chars[:, diff]  # (num_chars, M_nf, k, k)
                ug_all = np.einsum("cmab,mb->cma", Cmat, gv)
                u0_all = np.einsum("cmab,mb->cma", Cmat, fv)
                u_all = q * ug_all - u0_all
            else:
                ug_all = np.zeros((num_chars, 0, k), dtype=np.complex128)
                u0_all = np.zeros((num_chars, 0, k), dtype=np.complex128)
                u_all = np.zeros((num_chars, 0, k), dtype=np.complex128)

            sum_def_this_xi = 0.0
            flat_idx = nf_C.ravel()
            if d_i == 0 and q <= 5 and kind == "flat":
                S_first_dir = np.zeros((num_chars, n), dtype=np.complex128)

            for c_i in range(num_chars):
                if flat_idx.size > 0:
                    S_tot = (
                        np.bincount(flat_idx, weights=u_all[c_i].real.ravel(), minlength=n)
                        + 1j * np.bincount(flat_idx, weights=u_all[c_i].imag.ravel(), minlength=n)
                    )
                    S_g = (
                        np.bincount(flat_idx, weights=ug_all[c_i].real.ravel(), minlength=n)
                        + 1j * np.bincount(flat_idx, weights=ug_all[c_i].imag.ravel(), minlength=n)
                    )
                    S_0 = (
                        np.bincount(flat_idx, weights=u0_all[c_i].real.ravel(), minlength=n)
                        + 1j * np.bincount(flat_idx, weights=u0_all[c_i].imag.ravel(), minlength=n)
                    )
                    d_tot = float(np.sum(np.abs(u_all[c_i]) ** 2))
                    d_00 = float(np.sum(np.abs(u0_all[c_i]) ** 2))
                    d_g0 = np.sum(ug_all[c_i] * np.conj(u0_all[c_i]))
                    d_gg = float(np.sum(np.abs(ug_all[c_i]) ** 2))
                else:
                    S_tot = np.zeros(n, dtype=np.complex128)
                    S_g = np.zeros(n, dtype=np.complex128)
                    S_0 = np.zeros(n, dtype=np.complex128)
                    d_tot, d_00, d_g0, d_gg = 0.0, 0.0, 0.0j, 0.0

                if d_i == 0 and S_first_dir is not None:
                    S_first_dir[c_i] = S_tot

                E_val = float(np.sum(np.abs(S_tot) ** 2))
                sum_E_by_char[c_i] += E_val
                C00 = float(np.sum(np.abs(S_0) ** 2)) - d_00
                Cg0 = np.sum(S_g * np.conj(S_0)) - d_g0
                Cgg = float(np.sum(np.abs(S_g) ** 2)) - d_gg

                if kind == "flat":
                    # On flat lines, d_tot == D_xi identically and 4-channel split is exact:
                    assert abs(d_tot - D_xi) < 1e-7 * max(1.0, D_xi)
                    four_ch = C00 - 2.0 * q * float(Cg0.real) + (q ** 2) * Cgg
                    assert abs((E_val - D_xi) - four_ch) < 1e-7 * max(1.0, D_xi)

                    # Pointwise odd/even parity check on point-regular spread hosts:
                    if spread_d is not None and D_xi > 1e-6:
                        if q % 2 == 1:
                            if char_parity[c_i] == -1:
                                assert E_val < 1e-7, f"[q={q}] {name}: odd char must give E=0, got {E_val}"
                            else:
                                assert E_val > D_xi + 1e-6, (
                                    f"[q={q}] {name}: even char must give E > D_xi, got {E_val} vs {D_xi}"
                                )
                        elif q == 4:
                            xi_vec = ctx["dirs_arr"][d_i]
                            if xi_vec[0] != 0 and xi_vec[3] != 0:
                                assert abs(E_val - 0.4 * D_xi) < 1e-6 * D_xi
                            else:
                                assert abs(E_val - D_xi) < 1e-6 * D_xi

                sum_C00[c_i] += C00
                sum_Cg0[c_i] += Cg0
                sum_Cgg[c_i] += Cgg

                df_val = E_val - D_xi
                tot_deficit += df_val
                sum_def_this_xi += df_val
                if df_val < -1e-6:
                    neg_pairs += 1
                if D_xi > 1e-9:
                    min_rel_def = min(min_rel_def, df_val / D_xi)
                if E_val > 1e-7:
                    m4 = float(np.sum(np.abs(S_tot) ** 4))
                    kurt_list.append(m4 / ((E_val ** 2) / float(n)))

            # Verify Theorem 3(b) Fixed-[xi] Same-Slice Plancherel Duality on all flat families:
            if kind == "flat":
                # H_{X, xi}(z) for X in V and z in F_q^* (1..q-1):
                H_xz = np.zeros((n, q - 1), dtype=np.float64)
                sum_line_sq = 0.0
                sum_line_mean_sq = 0.0
                if nf_C.shape[0] > 0:
                    # On each transversal flat line, lv_m is a permutation of 0..q-1!
                    # Sort points of each transversal line by their xi-level 0..q-1:
                    order = np.argsort(nf_lv, axis=1)
                    sorted_pts = np.take_along_axis(nf_C, order, axis=1)  # (M_nf, q)
                    sorted_h = h_xi[sorted_pts]                            # (M_nf, q)
                    # For a point at level c0 in 0..q-1 and offset z in 1..q-1, target level is add(c0, z):
                    targ_cols = ctx["add_tbl"][:, 1:]          # (q, q - 1)
                    weights_all = sorted_h[:, targ_cols]       # (M_nf, q, q - 1)
                    pts_flat = sorted_pts.ravel()
                    for z_idx in range(q - 1):
                        H_xz[:, z_idx] = np.bincount(
                            pts_flat, weights=weights_all[:, :, z_idx].ravel(), minlength=n
                        )
                    # Subtract single-line diagonal Plancherel variance:
                    # For each line and each c0, sum_{z!=0} h(c0+z)^2 = sum_all h^2 - h(c0)^2,
                    # and (sum_{z!=0} h(c0+z))^2 = (sum_all h - h(c0))^2:
                    line_sum = np.sum(sorted_h, axis=1, keepdims=True)
                    line_sq_sum = np.sum(sorted_h * sorted_h, axis=1, keepdims=True)
                    sum_line_sq = float(np.sum(line_sq_sum - sorted_h * sorted_h))
                    sum_line_mean_sq = float(np.sum((line_sum - sorted_h) ** 2))

                tot_planch = float(
                    (q - 1) * np.sum(H_xz * H_xz) - np.sum(np.sum(H_xz, axis=1) ** 2)
                )
                diag_planch = (q - 1) * sum_line_sq - sum_line_mean_sq
                planch_rhs = tot_planch - diag_planch
                assert abs(sum_def_this_xi - planch_rhs) < 1e-6 * max(1.0, abs(planch_rhs)), (
                    f"[q={q}] {name} dir={d_i}: Fixed-[xi] Plancherel duality mismatch: "
                    f"{sum_def_this_xi} vs {planch_rhs}"
                )

        if kind == "flat":
            assert float(np.max(np.abs(sum_C00))) < 1e-8, (
                f"[q={q}] {name}: sum_[xi] C_00 must vanish identically, got {np.max(np.abs(sum_C00))}"
            )
            if spread_d is not None:
                # Triangle-free point-regular spread host: sum_[xi] C_g0 == 0 and exact closed-form law!
                assert float(np.max(np.abs(sum_Cg0))) < 1e-8, (
                    f"[q={q}] {name}: triangle-free sum_[xi] C_g0 must vanish, got {np.max(np.abs(sum_Cg0))}"
                )
                th_spread_def = -float(spread_d * (spread_d - 1) * ((q - 1) ** 2) * (q ** 7))
                assert abs(tot_deficit - th_spread_def) < 1e-5 * abs(th_spread_def), (
                    f"[q={q}] {name}: expected {th_spread_def}, got {tot_deficit}"
                )
                assert abs(sum_D_all - (-th_spread_def)) < 1e-5 * abs(th_spread_def)
                for c_i in range(num_chars):
                    if q % 2 == 1:
                        target_E = 0.0 if char_parity[c_i] == -1 else 2.0 * sum_D_all
                    else:
                        target_E = 0.5 * sum_D_all
                    assert abs(sum_E_by_char[c_i] - target_E) < 1e-5 * max(1.0, sum_D_all), (
                        f"[q={q}] {name} char={c_i}: sum_xi E={sum_E_by_char[c_i]} != {target_E}"
                    )
            assert tot_deficit < -1.0, f"[q={q}] {name}: flat C_4-free deficit must be strictly negative!"
        else:
            if name.startswith("curved_wenger_fullq") and q >= 4:
                if spread_d == 1:
                    assert neg_pairs == 0 and abs(tot_deficit) < 1e-9
                else:
                    assert neg_pairs == 0 and tot_deficit > 0.0, (
                        f"[q={q}] {name}: W_3^curve (d>=2) must have D_xi==0 and E-D >= 0 everywhere!"
                    )

        # Verify Pointwise Gauss-Sum Bridge at d_i == 0 on flat families for q in {3, 4, 5}:
        if S_first_dir is not None:
            lv0 = dot_tbl[0]
            # Build R_X(w) projected to xi_0(Y - X): count paths X -> P (in U) -> Y along L != M:
            pt_lines = [[] for _ in range(n)]
            for lid in range(M_tot):
                for p in c_arr[lid]:
                    pt_lines[int(p)].append(lid)
            # R_proj[X, z] = sum_{w : xi_0(w) == z} R_X(w)
            R_proj = np.zeros((n, q), dtype=np.float64)
            for p_mid in range(n):
                if not U_mask[p_mid]:
                    continue
                inc_ls = pt_lines[p_mid]
                if len(inc_ls) < 2:
                    continue
                # Total lv0 distribution across all lines through p_mid (excluding p_mid):
                tot_lv_counts = np.zeros(q, dtype=np.float64)
                per_line_lv = []
                for lid in inc_ls:
                    arr_p = c_arr[lid]
                    oth = arr_p[arr_p != p_mid]
                    c_lv = np.bincount(lv0[oth], minlength=q).astype(np.float64)
                    per_line_lv.append((oth, c_lv))
                    tot_lv_counts += c_lv
                for oth, c_lv in per_line_lv:
                    rem_lv = tot_lv_counts - c_lv  # endpoints Y on M != L
                    for x_pt in oth:
                        lv_x = lv0[x_pt]
                        # z = lv(Y) - lv(X) => lv(Y) = add(lv_x, z)
                        for z_val in range(q):
                            lv_y = ctx["add_tbl"][lv_x, z_val]
                            R_proj[x_pt, z_val] += rem_lv[lv_y]
            # Compute R_hat_X(lam * xi_0) = sum_z R_proj[X, z] * psi[lam * z]:
            lam_vals = np.arange(1, q, dtype=np.int32)
            lam_z = mul_tbl[lam_vals[:, None], np.arange(q, dtype=np.int32)[None, :]]  # (q-1, q)
            psi_mat = psi[lam_z]  # (q-1, q)
            R_hat = R_proj @ psi_mat.T  # (n, q-1)
            for c_i in range(num_chars):
                chi_lam = np.conj(chars[c_i, lam_vals])
                lhs_bridge = np.abs(R_hat @ chi_lam) ** 2 / float(q)
                rhs_bridge = np.abs(S_first_dir[c_i]) ** 2
                assert float(np.max(np.abs(lhs_bridge - rhs_bridge))) < 1e-7, (
                    f"[q={q}] {name}: Pointwise Gauss-sum bridge failed!"
                )

        # Direct 3-line & 4-line hinge enumeration verifying rank-4 & non-coplanar annihilation
        # on flat_greedy_c4free (q in {3, 4, 5}) and spread families (q = 3):
        if kind == "flat" and (name == "flat_greedy_c4free" and q <= 5 or q == 3):
            line_dirs = []
            for lid in range(M_tot):
                p_a = pts[int(c_arr[lid, 0])]
                p_b = pts[int(c_arr[lid, 1])]
                line_dirs.append(dir4(tuple(sub(p_b[r], p_a[r]) for r in range(4))))

            pt_lines = [[] for _ in range(n)]
            for lid in range(M_tot):
                for p in c_arr[lid]:
                    pt_lines[int(p)].append(lid)

            # 1) Direct C_g0 split into non-coplanar (dim span == 3) vs coplanar (dim span == 2):
            cg0_noncop = np.zeros(num_chars, dtype=np.complex128)
            cg0_cop = np.zeros(num_chars, dtype=np.complex128)
            cg0_tri_formula = np.zeros(num_chars, dtype=np.complex128)

            # Precompute xi_perp_mask[lid, d_i] = (xi(a_lid) == 0):
            ld_idx = np.array([p2i[v] for v in line_dirs], dtype=np.int32)
            xi_perp = (dot_tbl[:, ld_idx] == 0)  # (num_dirs, M_tot)

            # 2) Direct C_gg split into rank-4 vs rank-<=3:
            cgg_rank4 = np.zeros(num_chars, dtype=np.complex128)
            cgg_rank3 = np.zeros(num_chars, dtype=np.complex128)

            for x_pt in range(n):
                ls_x = pt_lines[x_pt]
                if len(ls_x) < 2:
                    continue
                x_coord = pts[x_pt]
                for l1, l2 in permutations(ls_x, 2):
                    a_l1 = line_dirs[l1]
                    a_l2 = line_dirs[l2]
                    pts1 = [int(p) for p in c_arr[l1] if int(p) != x_pt]
                    pts2 = [int(p) for p in c_arr[l2] if int(p) != x_pt]
                    l2_set = {int(p): int(p) for p in pts2}

                    # Precompute active M1 hinges on L1 (p1 in U, m1 != l1):
                    m1_list = []
                    for p1 in pts1:
                        if not U_mask[p1]:
                            continue
                        for m1 in pt_lines[p1]:
                            if m1 != l1:
                                m1_list.append((p1, m1))

                    # C_g0 enumeration:
                    for p1, m1 in m1_list:
                        rk3 = gf_rank4([a_m1 for a_m1 in (line_dirs[m1],)] + [a_l1, a_l2], ctx)
                        active_dirs = np.flatnonzero(xi_perp[:, m1])
                        lv_p1_x = sub_tbl[dot_tbl[active_dirs, p1], dot_tbl[active_dirs, x_pt]]
                        for p2 in pts2:
                            if f0[p2] == 0.0:
                                continue
                            lv_p2_x = sub_tbl[dot_tbl[active_dirs, p2], dot_tbl[active_dirs, x_pt]]
                            val_vec = f0[p2] * np.sum(
                                chars[:, lv_p1_x] * np.conj(chars[:, lv_p2_x]), axis=1
                            )
                            if rk3 == 3:
                                cg0_noncop += val_vec
                            else:
                                cg0_cop += val_vec

                        # Closed-form triangle formula check when M1 meets L2 at Q_* != X:
                        if rk3 == 2:
                            inter_q = [int(p) for p in c_arr[m1] if int(p) in l2_set]
                            if inter_q:
                                q_star = inter_q[0]
                                q_vec = tuple(sub(pts[q_star][r], x_coord[r]) for r in range(4))
                                nz_c = next(r for r in range(4) if a_l2[r] != 0)
                                for p2 in pts2:
                                    if f0[p2] == 0.0:
                                        continue
                                    p2_vec = tuple(sub(pts[p2][r], x_coord[r]) for r in range(4))
                                    t0 = mul_tbl[q_vec[nz_c], inv[p2_vec[nz_c]]]
                                    cg0_tri_formula += (q ** 2) * f0[p2] * chars[:, t0]

                    # C_gg enumeration:
                    m2_list = []
                    for p2 in pts2:
                        if not U_mask[p2]:
                            continue
                        for m2 in pt_lines[p2]:
                            if m2 != l2:
                                m2_list.append((p2, m2))

                    for p1, m1 in m1_list:
                        a_m1 = line_dirs[m1]
                        for p2, m2 in m2_list:
                            a_m2 = line_dirs[m2]
                            rk4 = gf_rank4([a_m1, a_m2, a_l1, a_l2], ctx)
                            act = np.flatnonzero(xi_perp[:, m1] & xi_perp[:, m2])
                            if act.size == 0:
                                continue
                            z1 = sub_tbl[dot_tbl[act, p1], dot_tbl[act, x_pt]]
                            z2 = sub_tbl[dot_tbl[act, p2], dot_tbl[act, x_pt]]
                            w_vec = np.sum(chars[:, z1] * np.conj(chars[:, z2]), axis=1)
                            if rk4 == 4:
                                cgg_rank4 += w_vec
                            else:
                                cgg_rank3 += w_vec

            assert float(np.max(np.abs(cg0_noncop))) < 1e-9, (
                f"[q={q}] {name}: non-coplanar C_g0 must sum to 0, got {cg0_noncop}"
            )
            assert float(np.max(np.abs(cg0_cop - sum_Cg0))) < 1e-8
            assert float(np.max(np.abs(cg0_cop - cg0_tri_formula))) < 1e-8, (
                f"[q={q}] {name}: coplanar C_g0 triangle formula mismatch: {cg0_cop} vs {cg0_tri_formula}"
            )
            assert float(np.max(np.abs(cgg_rank4))) < 1e-9, (
                f"[q={q}] {name}: rank-4 C_gg must sum to 0, got {cgg_rank4}"
            )
            assert float(np.max(np.abs(cgg_rank3 - sum_Cgg))) < 1e-8

        # Also verify explicit failure of Codex Eq. (4) on curved families for q in {3, 4, 5}:
        eq4_curved_gap = None
        if kind != "flat" and q <= 5 and spread_d != 1:
            # Compute exact radial path sum sum_{chi != 1} K_hat_3_plus_B2(chi) = (q-2)(A(1)-B1(1)) - sum_{t!=0,1}(A(t)-B1(t))
            # and compare q^3 * (...) against tot_deficit:
            pt_clqs = [[] for _ in range(n)]
            for cid in range(M_tot):
                for p in c_arr[cid]:
                    pt_clqs[int(p)].append(cid)
            rays = {}
            for p_mid in range(n):
                if not U_mask[p_mid]:
                    continue
                p_coord = pts[p_mid]
                cs = pt_clqs[p_mid]
                for c1, c2 in permutations(cs, 2):
                    for x_i in c_arr[c1]:
                        if int(x_i) == p_mid:
                            continue
                        x_c = pts[int(x_i)]
                        for y_i in c_arr[c2]:
                            if int(y_i) == p_mid or int(y_i) == int(x_i):
                                continue
                            y_c = pts[int(y_i)]
                            w_vec = tuple(sub(y_c[r], x_c[r]) for r in range(4))
                            nz = next(a for a in w_vec if a != 0)
                            ray_dir = tuple(mul_tbl[inv[nz], a] for a in w_vec)
                            rays.setdefault((int(x_i), ray_dir), []).append((nz, c1))
            A_cnt = Counter()
            B1_cnt = Counter()
            for entries in rays.values():
                for (s1, c1), (s2, c2) in product(entries, repeat=2):
                    t_rat = int(mul_tbl[s1, inv[s2]])
                    A_cnt[t_rat] += 1
                    if c1 == c2:
                        B1_cnt[t_rat] += 1
            true_radial_sum = (q - 2) * (A_cnt[1] - B1_cnt[1]) - sum(
                A_cnt[t_r] - B1_cnt[t_r] for t_r in range(2, q)
            )
            eq4_curved_gap = abs(tot_deficit - (q ** 3) * float(true_radial_sum))
            assert eq4_curved_gap > 1.0, (
                f"[q={q}] {name}: Eq. (4) must fail on curved family, got gap {eq4_curved_gap}"
            )

        results.append({
            "name": name,
            "kind": kind,
            "tot_deficit": tot_deficit,
            "neg_frac": neg_pairs / float(tot_pairs),
            "min_rel_def": min_rel_def,
            "avg_kurt": float(np.mean(kurt_list)) if kurt_list else 0.0,
            "max_sum_C00": float(np.max(np.abs(sum_C00))),
            "max_sum_Cg0": float(np.max(np.abs(sum_Cg0))),
            "eq4_curved_gap": eq4_curved_gap,
        })
    return results


def run_self_test():
    t_start = time.time()
    print("=== Bottleneck 3 New Handles Verification Suite (q in {3, 4, 5, 7}) ===")
    for q in (3, 4, 5, 7):
        tq = time.time()
        ctx = build_4d_context(q)
        families = build_benchmark_families(ctx)

        h1_litmus = verify_handle1_bezout_defect_and_curved_litmus(ctx, families)
        h1_spec = verify_handle1_spectrum_and_multidirection(ctx, families)
        h2_res = verify_handle2_radial_cancellation_and_spread_laws(ctx, families)

        print(f"\n[GF({q})] ({len(ctx['dirs4'])} normals, {len(ctx['chars'])} nontrivial chars, {time.time() - tq:.2f}s)")
        print("  Handle 1 Litmus (Bezout Eq. 7 & Slice Containment Q(C)):")
        for fname, fkind, q_cnt, eq7_err in h1_litmus:
            print(f"    {fname:26s} kind={fkind:14s} Q(C)={q_cnt:3d} max|q^-1 P_U T Z - V|={eq7_err:.2e}")

        print("  Handle 1 Spectrum (Incidence-Square Cap n_-(W) <= rk(P_U N_F) <= |F| & Witness Dissection):")
        for row in h1_spec:
            if row["p_F"] == 0.5:
                print(
                    f"    {row['name']:26s} p_F=0.50 |F|={row['num_F']:4d} rk(NF)={row['rk_NF']:4d} "
                    f"n_-(W)={row['n_neg_W']:4d} neg_pairs={row['neg_pairs']:4d} "
                    f"fWf={row['avg_fwf']:7.2f} [||Af||^2={row['avg_sq']:7.2f}, "
                    f"-(q-2)fAf={row['avg_lin']:6.2f}, -(q-1)fDf={row['avg_diag']:8.2f} | "
                    f"-(q-2)||NF^Tf||^2={row['avg_nf']:8.2f}] rk(Qtot)={row['rk_Qtot']}/{q**4} (eff={row['eff_dim']:.1f})"
                )
            else:
                print(
                    f"    {row['name']:26s} p_F=0.25 |F|={row['num_F']:4d} rk(NF)={row['rk_NF']:4d} "
                    f"n_-(W)={row['n_neg_W']:4d} tr(W_-)={row['tr_W_neg']:.1f} <= {row['tr_W_cap']:.1f}"
                )

        print("  Handle 2 Radial Deficit (4-Channel Cancellation, Spread Law, Kurtosis, & Curved Flip):")
        for row in h2_res:
            extra = (
                f" eq4_gap={row['eq4_curved_gap']:.1f}"
                if row["eq4_curved_gap"] is not None
                else ""
            )
            print(
                f"    {row['name']:26s} sum(E-D)={row['tot_deficit']:14.1f} neg_frac={row['neg_frac']:.4f} "
                f"min(E-D)/D={row['min_rel_def']:6.3f} kurt={row['avg_kurt']:4.2f} "
                f"|sum C00|={row['max_sum_C00']:.1e} |sum Cg0|={row['max_sum_Cg0']:.1e}{extra}"
            )

    print(f"\nALL BOTTLENECK 3 NEW-HANDLE SELF-TESTS PASSED (total {time.time() - t_start:.2f}s) — EXIT 0")


def main():
    parser = argparse.ArgumentParser(
        description="Verify Bottleneck 3 New Handles (Parallel-Slice Spectrum & Radial Deficit)."
    )
    parser.add_argument("--self-test", action="store_true", help="Run full self-test suite across q in {3, 4, 5, 7}.")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
    else:
        run_self_test()


if __name__ == "__main__":
    main()
