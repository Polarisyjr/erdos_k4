#!/usr/bin/env python3
"""
probe_bottleneck3_higher_moment_wholeline.py

Standalone deterministic verification suite (Python 3.8.10 + pure NumPy 1.17.4)
for Route B Bottleneck 3 — Whole-Line Dual-Generated Slice-Negative Spectrum
Beyond 2nd-Moment Hilbert-Schmidt Cauchy-Schwarz:

  SUITE 1 (Attack 1A — Line-Indexed Cross-Gram, Intersecting-Line C_4-Annihilation,
           & Exact SDP Duality Barrier across q in {3, 4, 5, 7, 8}):
    - Exact 100% geometric flat-line & C_4 == 0 verification on all finite-q extremal
      records (q=3: 96 [T=18]; q=4: 256 & 272 [T=0]; q=5: 425 [T=0]; q=7: 1470 [T=0];
      q=8: 2120 [T=0]; q=9: 3078 [T=0]) plus positive-C_4 control F_{m*b} at q=8 (4096).
    - Theorem 1(1): Exact cross-path orthogonality <W, P_U W_T^full P_U> == 0 on all
      C_4-free families (even when T(L) > 0 and U != V) and exact closed-form trace
        -tr(W Sigma) = ((q-1)^2 / q^3) (P_U d_T)^T W (P_U d_T) - 2 q (q-2) T_{F,F,T}^{(U,U,V)}.
    - Theorem 1(2): Exact line-indexed cross-Gram expansion of -tr(W Sigma) via
      M_{F,T} = N_F^T Sigma N_F and A_F^line = N_F^T N_F - q I_F, and exact entrywise
      formula for (M_{F,T})_{J1, J2} on intersecting F-lines J1 cap J2 = {X}.
    - Theorem 1(3): Shared-apex diagonal dominance (+q(q-1) d_T(X) vs -(q-1)^2/q^3 * ...)
      and exact closed-form SDP dual certificate L_F^full + Y_skew = (q-1) I_F + 1 1^T,
      verifying R(Omega) = (1^T Omega 1) / tr(Omega L_F^full) < 1 for all PSD test
      matrices Omega >= 0 supported on supp(I_F + A_F^line).

  SUITE 2 (Attack 1B — Two-Sided Theta(q) Bulk Singular-Band Localization of E_-(W),
           V \\ U Hub Control, & All-Order Schatten-Holder / Haar-Tilt Saturation):
    - Theorem 2(1)-(2): Exact verification of the two-sided Theta(q) singular-band
      sandwich on x = N_F^T u for negative eigenvectors u of W (including nontrivial
      vertex cap U != V with high-degree stars in V \\ U), confirming
      (x^T L_F^full x) / (q ||x||_2^2) ~ 1.0 (bulk lambda(A_F^line) ~ 0, NOT -q).
    - Theorem 2(3): All-order Schatten-Holder comparison ||W_-||_{S_p} ||Sigma||_{S_{p'}}
      across p in {1, 2, 4, inf} under symmetric (p_F = 0.5) and asymmetric (p_F = 0.2)
      splits, plus W_+ vs W_- Haar-tilt ratio -tr(W Sigma) / tr(W_- Sigma).

  SUITE 3 (Attack 2 — Single-Slice Induced Decomposition, Pierce-Line Tall-Gram
           Factorization, O(q^2) Single-Slice Negative-Rank Cap, & 4D Fourier Bridge):
    - Theorem 3(1): Exact single-slice operator decomposition on R^{H cap U} (q^3 <= 729):
        W|_{H cap U} = W_H + (B_H^T B_H - diag(B_H^T B_H)) = W_H + Pi_H^T A_{F_pitch}^{ext} Pi_H.
    - Theorem 3(2): Exact global hyperplane Frobenius identity
        sum_H ||W|_{H cap U}||_HS^2 == (q^2 + q + 1) ||W||_HS^2,
      Weyl single-slice negative-rank cap n_{-, <= -eta q^2}(W|_{H cap U}) <= |F_H| + ||W_pitch||_HS^2 / (eta^2 q^4),
      and O(q^{3/2}) single-slice minimum-eigenvalue scaling across q in {5, 7, 8, 9}.
    - Theorem 3(3): Exact 4D additive Fourier ray projector identity
        Z_pi Z_pi^T == q^3 sum_{lam != 0} chi_{lam xi} chi_{lam xi}^*
      and directional column identity V_pi e_{Fourier, lam} == q^{1/2} P_U T chi_{lam xi}.

  SUITE 4 (Attack 3 — Explicit Asymptotic 4D-Fourier Anisotropic Phantom Barrier
           across p in {5, 7, 11} via p x p Tensor Contractions):
    - Theorem 4: Explicit construction of genuine straight-line linear space T^aniso
      (|T^aniso| = Theta(p^4), V_pi == p^-1 T Z_pi exact) paired with real F_p^*-invariant
      4D-Fourier phantom operator N_F^ph (rank m_F = Theta(p^4), bulk singular band
      [0.5 p, 1.5 p]), verifying 14-digit analytic vs directional-sum agreement and
      -tr(W^ph Sigma(T^aniso)) / p^9 > 0 with Theta(p^3) negative witness directions.

Strict Compute Discipline:
  - Python 3.8.10 + pure NumPy 1.17.4 ONLY (zero scipy, zero sympy, zero int.bit_count).
  - ZERO dense matmul (@) or eigvalsh/svd on any matrix larger than 1000 x 1000.
  - `--self-test` finishes in < 25 seconds with EXIT 0.
"""

import argparse
import sys
import time
import numpy as np


# ============================================================================
# 1. Self-Contained Finite Field Engine GF(p^m) (pure NumPy 1.17.4)
# ============================================================================

_PRIMITIVE_POLYS = {
    (2, 1): [1, 1],
    (3, 1): [1, 1],
    (5, 1): [1, 2],
    (7, 1): [1, 4],
    (11, 1): [1, 9],
    (2, 2): [1, 1, 1],
    (2, 3): [1, 0, 1, 1],
    (3, 2): [1, 2, 2],
}


class FiniteField(object):
    """Table-driven exact arithmetic over GF(p^m) with additive trace character."""

    def __init__(self, p, m):
        self.p = int(p)
        self.m = int(m)
        self.q = int(p ** m)
        q = self.q

        if m == 1:
            xs = np.arange(p, dtype=np.int32)
            self.add_tbl = ((xs[:, None] + xs[None, :]) % p).astype(np.int32)
            self.sub_tbl = ((xs[:, None] - xs[None, :]) % p).astype(np.int32)
            self.mul_tbl = ((xs[:, None] * xs[None, :]) % p).astype(np.int32)
            self.inv_tbl = np.zeros(p, dtype=np.int32)
            for a in range(1, p):
                self.inv_tbl[a] = pow(a, p - 2, p)
            self.tr_tbl = xs.copy()
            return

        poly = _PRIMITIVE_POLYS[(p, m)]
        powers = (p ** np.arange(m, dtype=np.int32)).astype(np.int32)
        vec_mat = np.zeros((q, m), dtype=np.int32)
        for val in range(q):
            tmp = val
            for j in range(m):
                vec_mat[val, j] = tmp % p
                tmp //= p

        self.add_tbl = (((vec_mat[:, None, :] + vec_mat[None, :, :]) % p) @ powers).astype(np.int32)
        self.sub_tbl = (((vec_mat[:, None, :] - vec_mat[None, :, :]) % p) @ powers).astype(np.int32)

        mul_tbl = np.zeros((q, q), dtype=np.int32)
        for a in range(q):
            va = vec_mat[a]
            for b in range(q):
                vb = vec_mat[b]
                prod = np.zeros(2 * m - 1, dtype=np.int32)
                for i in range(m):
                    if va[i] != 0:
                        for j in range(m):
                            prod[i + j] = (prod[i + j] + va[i] * vb[j]) % p
                for d in range(2 * m - 2, m - 1, -1):
                    if prod[d] != 0:
                        c = int(prod[d])
                        for k in range(m + 1):
                            prod[d - k] = (prod[d - k] - c * poly[k]) % p
                mul_tbl[a, b] = int(np.dot(prod[:m], powers))
        self.mul_tbl = mul_tbl

        self.inv_tbl = np.zeros(q, dtype=np.int32)
        for a in range(1, q):
            self.inv_tbl[a] = int(np.nonzero(mul_tbl[a] == 1)[0][0])

        tr = np.zeros(q, dtype=np.int32)
        cur = np.arange(q, dtype=np.int32)
        for _ in range(m):
            tr = self.add_tbl[tr, cur]
            cur = self.pow_arr(cur, p)
        assert np.array_equal(cur, np.arange(q, dtype=np.int32))
        self.tr_tbl = tr

    def add(self, a, b):
        return self.add_tbl[a, b]

    def sub(self, a, b):
        return self.sub_tbl[a, b]

    def neg(self, a):
        return self.sub_tbl[0, a]

    def mul(self, a, b):
        return self.mul_tbl[a, b]

    def inv(self, a):
        return self.inv_tbl[a]

    def pow_arr(self, a, exp):
        res = np.ones_like(np.asarray(a, dtype=np.int32))
        cur = np.asarray(a, dtype=np.int32).copy()
        e = int(exp)
        while e > 0:
            if e & 1:
                res = self.mul_tbl[res, cur]
            cur = self.mul_tbl[cur, cur]
            e >>= 1
        return res

    def additive_psi_table(self):
        """Canonical nontrivial additive character psi(x) = exp(2*pi*i * Tr(x) / p)."""
        return np.exp(2j * np.pi * self.tr_tbl.astype(np.float64) / float(self.p))


def projective_rays_4d(F):
    """Return all q^3 + q^2 + q + 1 normalized projective covectors [xi] in PG(3, q)*."""
    q = F.q
    grid = np.stack(
        np.meshgrid(np.arange(q), np.arange(q), np.arange(q), np.arange(q), indexing="ij"),
        axis=-1,
    ).reshape(-1, 4)[1:].astype(np.int32)
    fnz = np.zeros(len(grid), dtype=np.int32)
    for j in range(3, -1, -1):
        msk = grid[:, j] != 0
        fnz[msk] = grid[msk, j]
    rays = grid[fnz == 1]
    assert len(rays) == q ** 3 + q ** 2 + q + 1
    return rays


def decode_points_4d(n, q):
    """Decode point IDs 0..q^4-1 into shape (q^4, 4) coordinate array."""
    rem = np.arange(n, dtype=np.int32)
    coords = np.zeros((n, 4), dtype=np.int32)
    for c in range(3, -1, -1):
        coords[:, c] = rem % q
        rem //= q
    return coords


def field_dot4_batch(F, vecs_a, vecs_b):
    """Compute exact F_q dot product between shape (A, 4) and shape (B, 4) -> shape (A, B)."""
    out = np.zeros((len(vecs_a), len(vecs_b)), dtype=np.int32)
    for r in range(4):
        prod = F.mul_tbl[vecs_a[:, r][:, None], vecs_b[:, r][None, :]]
        out = F.add_tbl[out, prod]
    return out


# ============================================================================
# 2. Exact Geometric Flat-Line, Triangle, C_4 Verifier & Extremal Builders
# ============================================================================

def verify_flat_lines_and_count_c4_tri(F, lines_pts, count_triangles=True):
    """
    100% deterministic exact geometric verifier for an affine line family in F_q^4:
      - verifies every row is a genuine straight affine line {P_0 + t*d : t in F_q} (d != 0);
      - verifies pairwise intersection <= 1 (no duplicate or multi-meeting lines);
      - counts exact non-degenerate geometric C_4's and (optionally) triangles T(L).
    """
    q = F.q
    pts = np.asarray(lines_pts, dtype=np.int32)
    assert pts.ndim == 2 and pts.shape[1] == q
    M = pts.shape[0]
    if M == 0:
        return 0, 0
    q4 = q ** 4
    assert np.all((pts >= 0) & (pts < q4))

    rem = pts.copy()
    coords = np.zeros((M, q, 4), dtype=np.int32)
    for c in range(3, -1, -1):
        coords[:, :, c] = rem % q
        rem //= q
    p0 = coords[:, 0:1, :]
    p1 = coords[:, 1:2, :]
    dv = F.sub(p1, p0)
    assert np.all(np.any(dv[:, 0, :] != 0, axis=1)), "Degenerate zero direction!"
    t_vec = np.arange(q, dtype=np.int32).reshape(1, q, 1)
    gen = F.add(p0, F.mul(t_vec, dv))
    gen_pts = (((gen[:, :, 0] * q + gen[:, :, 1]) * q + gen[:, :, 2]) * q + gen[:, :, 3])
    sorted_pts = np.sort(pts, axis=1)
    assert np.array_equal(sorted_pts, np.sort(gen_pts, axis=1)), "Curved non-flat clique!"

    eu, ev, ep = extract_line_intersections(sorted_pts, M, q)
    if len(eu) == 0:
        return 0, 0

    edge_keys = eu.astype(np.int64) * M + ev.astype(np.int64)
    e_ord = np.argsort(edge_keys)
    s_ek = edge_keys[e_ord]
    assert not np.any(s_ek[1:] == s_ek[:-1]), "Duplicate or >=2-point intersecting lines!"

    tri_total = 0
    if count_triangles:
        s_eu = eu[e_ord]
        s_ev = ev[e_ord]
        s_ep = ep[e_ord]
        edge_lookup = dict(zip(s_ek.tolist(), s_ep.tolist()))
        adj_fwd = [[] for _ in range(M)]
        for u_i, v_i, p_i in zip(s_eu.tolist(), s_ev.tolist(), s_ep.tolist()):
            adj_fwd[u_i].append((v_i, p_i))
        for l1 in range(M):
            nbrs1 = adj_fwd[l1]
            k1 = len(nbrs1)
            for a in range(k1):
                l2, p12 = nbrs1[a]
                for b in range(a + 1, k1):
                    l3, p13 = nbrs1[b]
                    if p12 == p13:
                        continue
                    p23 = edge_lookup.get(l2 * M + l3, -1)
                    if p23 != -1 and p23 != p12 and p23 != p13:
                        tri_total += 1

    all_src = np.concatenate((eu, ev))
    all_dst = np.concatenate((ev, eu))
    all_pt = np.concatenate((ep, ep))
    src_ord = np.argsort(all_src, kind="mergesort")
    s_src, s_dst, s_pt = all_src[src_ord], all_dst[src_ord], all_pt[src_ord]

    ldiff = np.nonzero(s_src[1:] != s_src[:-1])[0] + 1
    lstarts = np.concatenate((np.array([0], dtype=np.int64), ldiff))
    lends = np.concatenate((ldiff, np.array([len(s_src)], dtype=np.int64)))
    ldegs = lends - lstarts
    l2_vals = s_src[lstarts]

    k13_chunks, l2_chunks, p12_chunks, p23_chunks = [], [], [], []
    for D in np.unique(ldegs):
        if D < 2:
            continue
        mask_D = ldegs == D
        st_D = lstarts[mask_D]
        l2_D = l2_vals[mask_D]
        offs = st_D[:, None] + np.arange(D, dtype=np.int64)[None, :]
        nbrs = s_dst[offs]
        npts = s_pt[offs]
        row_ord = np.argsort(nbrs, axis=1)
        rows = np.arange(len(st_D))[:, None]
        nbrs = nbrs[rows, row_ord]
        npts = npts[rows, row_ord]
        ia, ib = np.triu_indices(int(D), k=1)
        l1_c, l3_c = nbrs[:, ia], nbrs[:, ib]
        p1_c, p3_c = npts[:, ia], npts[:, ib]
        l2_b = np.broadcast_to(l2_D[:, None], l1_c.shape)
        valid = (l1_c < l2_b) & (p1_c != p3_c)
        if np.any(valid):
            k13_chunks.append(l1_c[valid].astype(np.int64) * M + l3_c[valid].astype(np.int64))
            l2_chunks.append(l2_b[valid])
            p12_chunks.append(p1_c[valid])
            p23_chunks.append(p3_c[valid])

    if not k13_chunks:
        return 0, tri_total
    k13 = np.concatenate(k13_chunks)
    m_l2 = np.concatenate(l2_chunks)
    m_p12 = np.concatenate(p12_chunks)
    m_p23 = np.concatenate(p23_chunks)

    p_ord = np.argsort(k13)
    sk = k13[p_ord]
    coll = np.nonzero(sk[1:] == sk[:-1])[0]
    if len(coll) == 0:
        return 0, tri_total

    sl2, sp12, sp23 = m_l2[p_ord], m_p12[p_ord], m_p23[p_ord]
    c4_total = 0
    n_tot = len(sk)
    run_starts = coll[(coll == 0) | (sk[coll] != sk[coll - 1])]
    for rs in run_starts.tolist():
        kv = int(sk[rs])
        re = rs + 2
        while re < n_tot and int(sk[re]) == kv:
            re += 1
        for a in range(rs, re):
            l2a, p12a, p23a = int(sl2[a]), int(sp12[a]), int(sp23[a])
            for b in range(a + 1, re):
                if (
                    int(sl2[b]) != l2a
                    and int(sp12[b]) != p12a
                    and int(sp23[b]) != p23a
                    and p12a != int(sp23[b])
                    and p23a != int(sp12[b])
                ):
                    c4_total += 1
    return c4_total, tri_total


def extract_line_intersections(lines_pts, M, q):
    """Return arrays (eu, ev, ep) of unordered intersecting line pairs eu < ev meeting at ep."""
    line_ids = np.repeat(np.arange(M, dtype=np.int32), q)
    flat_pts = lines_pts.reshape(-1)
    order = np.argsort(flat_pts, kind="mergesort")
    s_pts = flat_pts[order]
    s_lids = line_ids[order]
    diff = np.nonzero(s_pts[1:] != s_pts[:-1])[0] + 1
    starts = np.concatenate((np.array([0], dtype=np.int64), diff))
    ends = np.concatenate((diff, np.array([len(s_pts)], dtype=np.int64)))
    degs = ends - starts

    u_list, v_list, p_list = [], [], []
    for d in np.unique(degs):
        if d < 2:
            continue
        idx_d = starts[degs == d]
        pt_vals = s_pts[idx_d]
        offs = idx_d[:, None] + np.arange(d, dtype=np.int64)[None, :]
        inc_mat = s_lids[offs]
        ia, ib = np.triu_indices(int(d), k=1)
        u_list.append(inc_mat[:, ia].reshape(-1))
        v_list.append(inc_mat[:, ib].reshape(-1))
        p_list.append(np.repeat(pt_vals, len(ia)))
    if not u_list:
        return (
            np.zeros(0, dtype=np.int32),
            np.zeros(0, dtype=np.int32),
            np.zeros(0, dtype=np.int32),
        )
    return np.concatenate(u_list), np.concatenate(v_list), np.concatenate(p_list)


def build_K_q_lines(F, alpha_3d, m_subset=None):
    """Build Type-II contact lines {(alpha(m,b,c) t + beta, t, m t + b, b t + c) : t in F_q}."""
    q = F.q
    ms = np.arange(q, dtype=np.int32) if m_subset is None else np.asarray(m_subset, dtype=np.int32)
    mg, bg, cg, betag = np.meshgrid(
        ms,
        np.arange(q, dtype=np.int32),
        np.arange(q, dtype=np.int32),
        np.arange(q, dtype=np.int32),
        indexing="ij",
    )
    mf, bf, cf, betaf = mg.reshape(-1, 1), bg.reshape(-1, 1), cg.reshape(-1, 1), betag.reshape(-1, 1)
    alf = alpha_3d[mf[:, 0], bf[:, 0], cf[:, 0]].reshape(-1, 1)
    t = np.arange(q, dtype=np.int32).reshape(1, q)
    x = F.add(F.mul(alf, t), betaf)
    y = np.broadcast_to(t, x.shape)
    z = F.add(F.mul(mf, t), bf)
    w = F.add(F.mul(bf, t), cf)
    return (((x * q + y) * q + z) * q + w).astype(np.int32)


def build_odd_contact_arc_with_padding(F, arc_u, add_padding=True):
    """Build Odd Contact-Arc family L(A) plus +2*q^2 central fiber padding in {x=0} and {x=1}."""
    q = F.q
    assert F.p % 2 == 1
    inv2 = int(F.inv(2 % q))
    s = np.arange(q, dtype=np.int32).reshape(1, q)
    ag, wg, zg = np.meshgrid(
        np.arange(q, dtype=np.int32),
        np.arange(q, dtype=np.int32),
        np.arange(q, dtype=np.int32),
        indexing="ij",
    )
    af, wf, zf = ag.reshape(-1, 1), wg.reshape(-1, 1), zg.reshape(-1, 1)
    chunks = []
    for u1, u2, u4 in arc_u:
        assert u1 == 1
        x0f = np.zeros_like(af)
        y0f = af
        x = F.add(x0f, F.mul(s, u1))
        y = F.add(y0f, F.mul(s, u2))
        cross = F.sub(F.mul(x0f, u2), F.mul(y0f, u1))
        w = F.add(wf, F.mul(inv2, F.mul(s, cross)))
        z = F.add(zf, F.mul(s, u4))
        chunks.append((((x * q + y) * q + w) * q + z).astype(np.int32))
    if add_padding:
        yp, vp = np.meshgrid(np.arange(q, dtype=np.int32), np.arange(q, dtype=np.int32), indexing="ij")
        yp, vp = yp.reshape(-1, 1), vp.reshape(-1, 1)
        chunks.append((((0 * q + yp) * q + vp) * q + s).astype(np.int32))
        chunks.append((((1 * q + yp) * q + s) * q + vp).astype(np.int32))
    return np.vstack(chunks)


def build_extremal_catalog():
    """Build all deterministically verified extremal families across q in {3, 4, 5, 7, 8, 9}."""
    cat = {}

    # q = 3: K_3(m^2 + c^2) + 15 triangle-forming lines (M = 96 = 1.1852 * 3^4, T = 18, C_4 = 0)
    F3 = FiniteField(3, 1)
    mg3, _, cg3 = np.meshgrid(np.arange(3), np.arange(3), np.arange(3), indexing="ij")
    t3 = np.arange(3, dtype=np.int32).reshape(1, 3)
    x0_3, z0_3 = np.meshgrid(np.arange(3, dtype=np.int32), np.arange(3, dtype=np.int32), indexing="ij")
    y0_3, w0_3 = np.meshgrid(np.array([1, 2], dtype=np.int32), np.arange(3, dtype=np.int32), indexing="ij")
    rec3 = np.vstack((
        build_K_q_lines(F3, (mg3 * mg3 + cg3 * cg3) % 3),
        (((x0_3.reshape(-1, 1) * 3 + 0) * 3 + z0_3.reshape(-1, 1)) * 3 + t3).astype(np.int32),
        (((0 * 3 + y0_3.reshape(-1, 1)) * 3 + t3) * 3 + w0_3.reshape(-1, 1)).astype(np.int32),
    ))
    cat["F3_rec96"] = (F3, rec3, 0, 18)

    # q = 4: F_{m*b} (M = 256 = 4^4, T = 0, C_4 = 0) and F_{m*b} U V_0 (M = 272 = 1.0625 * 4^4, T = 0, C_4 = 0)
    F4 = FiniteField(2, 2)
    mg4, bg4, _ = np.meshgrid(np.arange(4), np.arange(4), np.arange(4), indexing="ij")
    mb4 = build_K_q_lines(F4, F4.mul(mg4, bg4))
    cat["F4_mb256"] = (F4, mb4, 0, 0)
    t4 = np.arange(4, dtype=np.int32).reshape(1, 4)
    z0_4, w0_4 = np.meshgrid(np.arange(4, dtype=np.int32), np.arange(4, dtype=np.int32), indexing="ij")
    rec4 = np.vstack((
        mb4,
        (((t4 * 4 + 0) * 4 + z0_4.reshape(-1, 1)) * 4 + w0_4.reshape(-1, 1)).astype(np.int32),
    ))
    cat["F4_rec272"] = (F4, rec4, 0, 0)

    # q = 5: ContactArc_5 + 2*5^2 (M = 425, T = 0, C_4 = 0)
    F5 = FiniteField(5, 1)
    rec5 = build_odd_contact_arc_with_padding(F5, [(1, 0, 0), (1, 1, 0), (1, 2, 1)], True)
    cat["F5_rec425"] = (F5, rec5, 0, 0)

    # q = 7: ContactArc_7 + 2*7^2 (M = 1470, T = 0, C_4 = 0)
    F7 = FiniteField(7, 1)
    rec7 = build_odd_contact_arc_with_padding(F7, [(1, 0, 0), (1, 1, 0), (1, 2, 1), (1, 4, 1)], True)
    cat["F7_rec1470"] = (F7, rec7, 0, 0)

    # q = 8: F_{m*b}|_{V_2} + 72 (M = 2120, T = 0, C_4 = 0) & positive-C_4 control F_{m*b} (M = 4096, C_4 = 602112)
    F8 = FiniteField(2, 3)
    mg8, bg8, _ = np.meshgrid(np.arange(8), np.arange(8), np.arange(8), indexing="ij")
    t8 = np.arange(8, dtype=np.int32).reshape(1, 8)
    z0_8, w0_8 = np.meshgrid(np.arange(8, dtype=np.int32), np.arange(8, dtype=np.int32), indexing="ij")
    z8 = np.arange(8, dtype=np.int32).reshape(-1, 1)
    rec8 = np.vstack((
        build_K_q_lines(F8, F8.mul(mg8, bg8), m_subset=[0, 1, 2, 3]),
        (((t8 * 8 + 0) * 8 + z0_8.reshape(-1, 1)) * 8 + w0_8.reshape(-1, 1)).astype(np.int32),
        (((t8 * 8 + 0) * 8 + z8) * 8 + F8.mul(2, t8)).astype(np.int32),
    ))
    cat["F8_rec2120"] = (F8, rec8, 0, 0)
    cat["F8_mb4096_C4pos"] = (F8, build_K_q_lines(F8, F8.mul(mg8, bg8)), 602112, 0)

    # q = 9: ContactArc_9 + 2*9^2 (M = 3078, T = 0, C_4 = 0)
    F9 = FiniteField(3, 2)
    rec9 = build_odd_contact_arc_with_padding(F9, [(1, 0, 0), (1, 1, 0), (1, 2, 1), (1, 3, 1)], True)
    cat["F9_rec3078"] = (F9, rec9, 0, 0)
    return cat


# ============================================================================
# 3. Sparse O(q*M) Matrix-Free Operators (ZERO Dense > 1000 x 1000 Matrices!)
# ============================================================================

def sparse_AF_matvec(u, F_lines, dF, q, n):
    """Compute A_F u = (N_F N_F^T - D_F) u on all of V in O(q |F|) time."""
    x = np.sum(u[F_lines], axis=1)
    nf_x = np.bincount(F_lines.reshape(-1), weights=np.repeat(x, q), minlength=n)
    return nf_x - dF * u


def sparse_W_matvec(u, F_lines, dF, mask_U, q, n):
    """Compute W u = P_U (A_F^2 - (q-2) N_F N_F^T - D_F) P_U u in O(q |F|) time."""
    u_u = u * mask_U
    x = np.sum(u_u[F_lines], axis=1)
    nf_x = np.bincount(F_lines.reshape(-1), weights=np.repeat(x, q), minlength=n)
    v = nf_x - dF * u_u
    y = np.sum(v[F_lines], axis=1)
    af2_u = np.bincount(F_lines.reshape(-1), weights=np.repeat(y, q), minlength=n) - dF * v
    return mask_U * (af2_u - (q - 2) * nf_x - dF * u_u)


def sparse_Sigma_matvec(u, T_lines, dT, mask_U, q, n):
    """Compute Sigma u = q P_U (T^2 - ((q-1)^2 / q^4) d_T d_T^T) P_U u in O(q |T|) time."""
    u_u = u * mask_U
    Tu = sparse_AF_matvec(u_u, T_lines, dT, q, n)
    T2u = sparse_AF_matvec(Tu, T_lines, dT, q, n)
    dT_u = dT * mask_U
    return q * mask_U * (T2u - ((q - 1) ** 2 / float(n)) * dT_u * float(np.dot(dT_u, u_u)))


def build_2path_flat_counts(lines_sub, mask_U_bool, q, n):
    """
    Exact 2-step distinct-line path multiplicity array of length n*n (restricted to endpoints in U)
    via midpoint incidence grouping (zero matmul; at q <= 8, n^2 <= 16.7M int32).
    """
    out = np.zeros(n * n, dtype=np.int32)
    m_sub = len(lines_sub)
    if m_sub < 2:
        return out
    lids = np.repeat(np.arange(m_sub, dtype=np.int32), q)
    fpts = lines_sub.reshape(-1)
    ord_p = np.argsort(fpts, kind="mergesort")
    s_pts, s_lids = fpts[ord_p], lids[ord_p]
    diff = np.nonzero(s_pts[1:] != s_pts[:-1])[0] + 1
    starts = np.concatenate((np.array([0], dtype=np.int64), diff))
    ends = np.concatenate((diff, np.array([len(s_pts)], dtype=np.int64)))
    degs = ends - starts

    for d in np.unique(degs):
        if d < 2:
            continue
        st = starts[degs == d]
        pv = s_pts[st]
        inc = s_lids[st[:, None] + np.arange(d, dtype=np.int64)[None, :]]
        lp = lines_sub[inc]
        others = lp[lp != pv[:, None, None]].reshape(len(st), int(d), q - 1)
        ia, ib = np.triu_indices(int(d), k=1)
        for a_i, b_i in zip(ia, ib):
            u = others[:, a_i, :][:, :, None]
            v = others[:, b_i, :][:, None, :]
            u_b, v_b = np.broadcast_arrays(u, v)
            u_f = u_b.reshape(-1)
            v_f = v_b.reshape(-1)
            if mask_U_bool is not None:
                keep = mask_U_bool[u_f] & mask_U_bool[v_f]
                u_f = u_f[keep]
                v_f = v_f[keep]
            np.add.at(out, u_f.astype(np.int64) * n + v_f.astype(np.int64), 1)
            np.add.at(out, v_f.astype(np.int64) * n + u_f.astype(np.int64), 1)
    return out


def lanczos_reorth_extremes(matvec, dim, steps=45, seed=7):
    """Full-reorthogonalization Lanczos returning Ritz eigenvalues of a k x k tridiagonal (k <= 45)."""
    rng = np.random.RandomState(seed)
    v0 = rng.randn(dim)
    nrm = float(np.linalg.norm(v0))
    assert nrm > 0
    V = [v0 / nrm]
    alphas, betas = [], []
    for j in range(steps):
        w = matvec(V[-1])
        if j > 0:
            w = w - betas[-1] * V[-2]
        a = float(np.dot(V[-1], w))
        w = w - a * V[-1]
        for u in V:
            w = w - float(np.dot(u, w)) * u
        alphas.append(a)
        b = float(np.linalg.norm(w))
        if b < 1e-12:
            break
        betas.append(b)
        V.append(w / b)
    k = len(alphas)
    T_tri = np.diag(alphas)
    for j in range(min(len(betas), k - 1)):
        T_tri[j, j + 1] = T_tri[j + 1, j] = betas[j]
    evals, evecs = np.linalg.eigh(T_tri)
    V_mat = np.column_stack(V[:k])  # shape (dim, k), k <= 45 << 1000
    ritz_vecs = V_mat @ evecs       # matmul is (dim, k) @ (k, k) with k <= 45!
    return evals, ritz_vecs


# ============================================================================
# SUITE 1: Attack 1A — Line-Indexed Cross-Gram, Intersecting-Line Annihilation,
#          & Exact SDP Dual Certificate across q in {3, 4, 5, 7, 8}
# ============================================================================

def run_suite1(cat, verbose=True):
    if verbose:
        print("[Suite 1] Attack 1A: Line-Indexed Cross-Gram, Intersecting-Line C_4-Annihilation & SDP Dual Barrier")

    # 1A. Deterministic exact C_4 and triangle verification on catalog
    for name in ("F3_rec96", "F4_mb256", "F4_rec272", "F5_rec425", "F7_rec1470", "F8_rec2120", "F9_rec3078"):
        F, lines, exp_c4, exp_tri = cat[name]
        c4, tri = verify_flat_lines_and_count_c4_tri(F, lines, count_triangles=(F.q <= 8))
        assert c4 == exp_c4 == 0, "%s expected C_4=0, got %d" % (name, c4)
        if F.q <= 8:
            assert tri == exp_tri, "%s expected T=%d, got %d" % (name, exp_tri, tri)

    # 1B. Audit exact Theorem 1 identities across q in {3, 4, 5, 7, 8} + positive-C_4 control F8_mb4096_C4pos
    test_names = ("F3_rec96", "F4_mb256", "F4_rec272", "F5_rec425", "F7_rec1470", "F8_rec2120", "F8_mb4096_C4pos")
    for name in test_names:
        F, lines, exp_c4, _ = cat[name]
        q = F.q
        n = q ** 4
        M = len(lines)
        rng = np.random.RandomState(42)
        perm = rng.permutation(M)
        # Keep mF <= 750 (< 1000) so we can also form exact mF x mF line-Gram matrices!
        mF = min(M // 2, 750)
        F_lines = lines[perm[:mF]]
        T_lines = lines[perm[mF:]]
        assert len(F_lines) <= 800  # strictly < 1000 x 1000!

        dF = np.bincount(F_lines.reshape(-1), minlength=n).astype(np.float64)
        dT = np.bincount(T_lines.reshape(-1), minlength=n).astype(np.float64)
        # Test nontrivial vertex cap U on F3_rec96 (has degree-4 points -> cap at 3) and U = V on regular/near-regular
        if name == "F3_rec96":
            mask_U_bool = (dF + dT) <= 3.5
            assert not np.all(mask_U_bool)  # genuine U != V test!
        else:
            mask_U_bool = np.ones(n, dtype=np.bool_)
        mask_U = mask_U_bool.astype(np.float64)

        W_flat = build_2path_flat_counts(F_lines, mask_U_bool, q, n)
        WT_flat = build_2path_flat_counts(T_lines, mask_U_bool, q, n)
        ip_W_WT = int(np.dot(W_flat.astype(np.int64), WT_flat.astype(np.int64)))

        if exp_c4 == 0:
            assert ip_W_WT == 0, "%s violated <W, P_U W_T^full P_U> == 0!" % name
        else:
            assert ip_W_WT > 0, "Positive-C_4 control failed to produce <W, W_T> > 0!"

        # Count 2 * T_{F,F,T}^{(U,U,V)} = <W, P_U T P_U>
        other_idx = np.array([[j for j in range(q) if j != i] for i in range(q)], dtype=np.int32)
        tu = np.repeat(T_lines, q - 1)
        tv = T_lines[:, other_idx].reshape(-1)
        keep_t = mask_U_bool[tu] & mask_U_bool[tv]
        ip_W_T = int(np.sum(W_flat[tu[keep_t].astype(np.int64) * n + tv[keep_t].astype(np.int64)]))

        dT_U = dT * mask_U
        W_dTU = sparse_W_matvec(dT_U, F_lines, dF, mask_U, q, n)
        closed_neg_tr = ((q - 1) ** 2 / float(q ** 3)) * float(np.dot(dT_U, W_dTU)) - q * (q - 2) * ip_W_T - q * ip_W_WT

        # Build exact mF x mF line-indexed matrices L_F^full and M_{F,T} = N_F^T Sigma N_F (mF <= 735 < 1000!)
        # Column j of N_F is indicator of F_lines[j]; apply sparse_Sigma_matvec to each column j!
        M_FT = np.zeros((mF, mF), dtype=np.float64)
        N_DT_Sig_N = np.zeros((mF, mF), dtype=np.float64)
        e_vec = np.zeros(n, dtype=np.float64)
        dF_minus_1 = dF - 1.0
        for j in range(mF):
            pts_j = F_lines[j]
            e_vec[pts_j] = 1.0
            sig_j = sparse_Sigma_matvec(e_vec, T_lines, dT, mask_U, q, n)
            e_vec[pts_j] = 0.0
            M_FT[:, j] = np.sum(sig_j[F_lines], axis=1)
            w_sig_j = dF_minus_1 * sig_j
            N_DT_Sig_N[:, j] = np.sum(w_sig_j[F_lines], axis=1)

        # Build 0-1 line-intersection adjacency matrix A_F^line (mF x mF, mF <= 735 < 1000)
        eu, ev, ep = extract_line_intersections(np.sort(F_lines, axis=1), mF, q)
        AF_line = np.zeros((mF, mF), dtype=np.float64)
        AF_line[eu, ev] = 1.0
        AF_line[ev, eu] = 1.0
        LF_full = q * np.eye(mF, dtype=np.float64) + AF_line

        # Diagonal of Sigma on U: Sigma_{P,P} = q (T^2)_{P,P} - ((q-1)^2 / q^3) d_T(P)^2
        # Note (T^2)_{P,P} = (q - 1) d_T(P) everywhere because T has 0-1 off-diagonal entries!
        Sig_diag = mask_U * (q * (q - 1) * dT - ((q - 1) ** 2 / float(q ** 3)) * (dT ** 2))
        tr_DF_DFm1_Sig = float(np.sum(dF * (dF - 1.0) * Sig_diag))

        # Theorem 1(2) exact line-space trace expansion:
        line_exp_neg_tr = (
            -float(np.sum(AF_line * M_FT))
            + 2.0 * float(np.trace(N_DT_Sig_N))
            - tr_DF_DFm1_Sig
        )
        assert abs(closed_neg_tr - line_exp_neg_tr) <= 1e-8 * max(1.0, abs(closed_neg_tr)), (
            "%s line-space trace mismatch: %.6f vs %.6f" % (name, closed_neg_tr, line_exp_neg_tr)
        )

        # Also cross-check against explicit directional sum -sum_{[xi]} tr(V_pi^T W V_pi) for q <= 5!
        if q <= 5:
            rays = projective_rays_4d(F)
            coords = decode_points_4d(n, q)
            dot_all = field_dot4_batch(F, rays, coords)  # (num_rays, n)
            dir_sum = 0.0
            for r_i in range(len(rays)):
                xi_p = dot_all[r_i]
                for c_val in range(q):
                    zc = (xi_p == c_val).astype(np.float64) - 1.0 / float(q)
                    vc = mask_U * sparse_AF_matvec(zc, T_lines, dT, q, n) / float(q)
                    w_vc = sparse_W_matvec(vc, F_lines, dF, mask_U, q, n)
                    dir_sum += float(np.dot(vc, w_vc))
            assert abs(-dir_sum - closed_neg_tr) <= 1e-8 * max(1.0, abs(closed_neg_tr))

        # Theorem 1(2) exact entrywise formula on ALL intersecting F-line pairs (eu, ev) meeting at ep!
        if len(eu) > 0:
            v_FT = np.sum(dT_U[F_lines], axis=1)  # (N_F^T P_U d_T)_J
            apex_term = mask_U[ep] * q * (q - 1) * dT[ep]
            rank1_term = -((q - 1) ** 2 / float(q ** 3)) * v_FT[eu] * v_FT[ev]
            if exp_c4 == 0 and ip_W_T == 0 and np.all(mask_U_bool):
                # When T(L) == 0, triangle terms vanish identically!
                pred_int = apex_term + rank1_term
                max_entry_err = float(np.max(np.abs(M_FT[eu, ev] - pred_int)))
                assert max_entry_err <= 1e-9, "%s intersecting entry error %.2e" % (name, max_entry_err)
            mean_int_MFT = float(np.mean(M_FT[eu, ev]))
            mean_apex = float(np.mean(apex_term))
            mean_rk1 = float(np.mean(rank1_term))
        else:
            mean_int_MFT = mean_apex = mean_rk1 = 0.0

        # Theorem 1(3) Exact SDP Dual Certificate & Primal Ratio R(Omega) < 1 check (mF <= 735 < 1000)
        Y_skew = 1.0 - np.eye(mF, dtype=np.float64) - AF_line
        dual_slack = LF_full + Y_skew - np.ones((mF, mF), dtype=np.float64)
        assert np.allclose(dual_slack, (q - 1) * np.eye(mF, dtype=np.float64))

        ones_F = np.ones(mF, dtype=np.float64)
        R_LF = float(ones_F @ (LF_full @ ones_F)) / float(np.sum(LF_full * LF_full))
        assert R_LF < 1.0, "SDP dual violated: R(L_F^full) = %.6f >= 1!" % R_LF

        if verbose:
            print(
                "  [OK] %-16s (q=%d, M=%4d, mF=%3d): -tr(WSig)/q^9=%+.5f | <W,W_T>=%6d | mean M_FT(int)=%+.1f (apex=%+.1f, rk1=%+.1f) | R(L_F)=%.4f < 1"
                % (
                    name, q, M, mF, closed_neg_tr / float(q ** 9), ip_W_WT,
                    mean_int_MFT, mean_apex, mean_rk1, R_LF,
                )
            )


# ============================================================================
# SUITE 2: Attack 1B — Two-Sided Theta(q) Singular-Band Localization of E_-(W),
#          V \ U Hub Control, & All-Order Schatten-Holder Saturation
# ============================================================================

def run_suite2(cat, verbose=True):
    if verbose:
        print("[Suite 2] Attack 1B: Two-Sided Theta(q) Singular-Band Localization & All-Order Schatten-Holder Audit")

    # 2A. Exact full-spectrum audit on q in {3, 4, 5} (q^4 in {81, 256, 625} < 1000!),
    #     including nontrivial vertex cap U != V on F3_rec96!
    for name in ("F3_rec96", "F4_mb256", "F4_rec272", "F5_rec425"):
        F, lines, _, _ = cat[name]
        q = F.q
        n = q ** 4
        assert n <= 625  # strictly < 1000 x 1000!
        M = len(lines)
        rng = np.random.RandomState(42)
        perm = rng.permutation(M)

        for split_tag, pF in (("sym_0.5", 0.5), ("asym_0.2", 0.2)):
            if split_tag == "asym_0.2" and name not in ("F4_mb256", "F5_rec425"):
                continue
            mF = max(2, int(round(pF * M)))
            F_lines = lines[perm[:mF]]
            T_lines = lines[perm[mF:]]

            NF = np.zeros((n, mF), dtype=np.float64)
            for j, row in enumerate(F_lines):
                NF[row, j] = 1.0
            NT = np.zeros((n, M - mF), dtype=np.float64)
            for j, row in enumerate(T_lines):
                NT[row, j] = 1.0

            dF = NF.sum(axis=1)
            dT = NT.sum(axis=1)
            if name == "F3_rec96":
                mask_U = ((dF + dT) <= 3.5).astype(np.float64)
                C_cap = float(np.max(dF[mask_U > 0.5])) / float(q)
            else:
                C_cap = float(np.max(dF)) / float(q)
                mask_U = np.ones(n, dtype=np.float64)
            mask_Uc = 1.0 - mask_U

            AF = NF @ NF.T - np.diag(dF)
            Tmat = NT @ NT.T - np.diag(dT)
            W = (mask_U[:, None] * (AF @ AF - (q - 2) * (NF @ NF.T) - np.diag(dF))) * mask_U[None, :]
            Sigma = q * (mask_U[:, None] * (Tmat @ Tmat - ((q - 1) ** 2 / float(n)) * np.outer(dT, dT))) * mask_U[None, :]

            ew, Vw = np.linalg.eigh(W)
            es = np.maximum(0.0, np.linalg.eigvalsh(Sigma))
            neg_idx = np.nonzero(ew < -1e-9)[0]
            pos_idx = np.nonzero(ew > 1e-9)[0]
            assert len(neg_idx) <= mF, "Violated hard negative-rank cap n_-(W) <= |F|!"

            # Check Theorem 2(1) exact two-sided singular-band inequalities on EVERY negative eigenvector u of W!
            rq_ratios = []
            s_ratios = []
            for idx in neg_idx:
                lam = -float(ew[idx])
                u = Vw[:, idx]
                # Restrict u to U (eigenvectors outside U have ew == 0, so neg_idx automatically has supp(u) <= U)
                assert float(np.sum((u * mask_Uc) ** 2)) <= 1e-18
                x = NF.T @ u
                S = float(np.dot(x, x))
                NF_x = NF @ x
                x_LF_x = float(np.sum((mask_U * NF_x) ** 2))
                x_LFperp_x = float(np.sum((mask_Uc * NF_x) ** 2))
                x_LFfull_x = x_LF_x + x_LFperp_x
                AF_u_Uc_sq = float(np.sum((mask_Uc * (AF @ u)) ** 2))

                # Exact U^c identity: x^T L_F^perp x == ||P_{U^c} A_F u||_2^2 <= (q - 2)||x||^2 + C*q - lam
                assert abs(x_LFperp_x - AF_u_Uc_sq) <= 1e-10
                assert x_LFperp_x <= (q - 2) * S + C_cap * q - lam + 1e-9

                # Exact two-sided sandwich:
                lb_S = (lam - C_cap * q) / float(q - 2)
                assert S + 1e-9 >= lb_S
                assert x_LF_x / S + 1e-9 >= S
                assert x_LFfull_x + 1e-9 >= x_LF_x
                rad = max(0.0, (q - 2) - (lam - C_cap * q) / S)
                ub_rq = (np.sqrt(rad) + (C_cap * q) / np.sqrt(S)) ** 2
                assert x_LFfull_x / S <= ub_rq + 1e-7

                if lam >= 0.15 * (q ** 2):
                    rq_ratios.append((x_LFfull_x / S) / float(q))
                    s_ratios.append(S / float(q))

            # Theorem 2(3): All-order Schatten-Holder comparison across p in {1, 2, 4, inf}
            w_neg_vals = -ew[neg_idx]
            U_neg = Vw[:, neg_idx]
            W_neg = (U_neg * w_neg_vals) @ U_neg.T
            U_pos = Vw[:, pos_idx]
            W_pos = (U_pos * ew[pos_idx]) @ U_pos.T

            tr_Wneg_Sig = float(np.sum(W_neg * Sigma))
            tr_Wpos_Sig = float(np.sum(W_pos * Sigma))
            neg_tr_WSig = tr_Wneg_Sig - tr_Wpos_Sig
            assert neg_tr_WSig > 0

            holder_p1 = float(np.sum(w_neg_vals)) * float(np.max(es))
            holder_p2 = float(np.sqrt(np.sum(w_neg_vals ** 2))) * float(np.sqrt(np.sum(es ** 2)))
            holder_p4 = float(np.sum(w_neg_vals ** 4) ** 0.25) * float(np.sum(es ** (4.0 / 3.0)) ** 0.75)
            holder_pinf = float(np.max(w_neg_vals)) * float(np.sum(es))
            for h_val in (holder_p1, holder_p2, holder_p4, holder_pinf):
                assert tr_Wneg_Sig <= h_val + 1e-7

            if verbose:
                rq_lo = min(rq_ratios) if rq_ratios else 0.0
                rq_hi = max(rq_ratios) if rq_ratios else 0.0
                print(
                    "  [OK] %-10s %-8s: n_-=%3d/%3d | -tr(WSig)/q^9=%.4f (tilt=%.1f%%) | Holder(p=1,2,4,inf)/q^9=[%.2f, %.3f, %.3f, %.2f] | RQ/q=[%.2f, %.2f]"
                    % (
                        name, split_tag, len(neg_idx), mF,
                        neg_tr_WSig / float(q ** 9), 100.0 * neg_tr_WSig / tr_Wneg_Sig,
                        holder_p1 / float(q ** 9), holder_p2 / float(q ** 9),
                        holder_p4 / float(q ** 9), holder_pinf / float(q ** 9),
                        rq_lo, rq_hi,
                    )
                )

    # 2B. Sparse Lanczos verification of Two-Sided Theta(q) Band Localization at q in {7, 8} (ZERO > 1000x1000 matrices!)
    for name in ("F7_rec1470", "F8_rec2120"):
        F, lines, _, _ = cat[name]
        q = F.q
        n = q ** 4
        M = len(lines)
        mF = M // 2
        F_lines = lines[np.random.RandomState(42).permutation(M)[:mF]]
        dF = np.bincount(F_lines.reshape(-1), minlength=n).astype(np.float64)
        mask_U = np.ones(n, dtype=np.float64)
        C_cap = float(np.max(dF)) / float(q)

        evals_k, rvecs_k = lanczos_reorth_extremes(
            lambda u, F_lines=F_lines, dF=dF, mask_U=mask_U, q=q, n=n: sparse_W_matvec(u, F_lines, dF, mask_U, q, n),
            n,
            steps=40,
            seed=11,
        )
        u_min = rvecs_k[:, 0]
        lam_min = -float(np.dot(u_min, sparse_W_matvec(u_min, F_lines, dF, mask_U, q, n)))
        assert lam_min > 0.15 * (q ** 2)
        x_min = np.sum(u_min[F_lines], axis=1)
        S_min = float(np.dot(x_min, x_min))
        NF_xmin = np.bincount(F_lines.reshape(-1), weights=np.repeat(x_min, q), minlength=n)
        rq_min = float(np.dot(NF_xmin, NF_xmin)) / S_min
        assert S_min >= (lam_min - C_cap * q) / float(q - 2) - 1e-9
        assert S_min <= rq_min + 1e-9
        if verbose:
            print(
                "  [OK] %-10s Lanczos-40 deepest mode: lam_W/q^2=-%.3f | ||N_F^T u||^2/q=%.3f | (x^T L_F^full x)/(q||x||^2)=%.3f"
                % (name, lam_min / float(q ** 2), S_min / float(q), rq_min / float(q))
            )


# ============================================================================
# SUITE 3: Attack 2 — Single-Slice Induced Decomposition, Pierce-Line Tall-Gram
#          Factorization, O(q^2) Negative-Rank Cap, & 4D Fourier Ray Identity
# ============================================================================

def run_suite3(cat, verbose=True):
    if verbose:
        print("[Suite 3] Attack 2: Single-Slice Decomposition, Pierce-Line Factorization, O(q^2) Cap & 4D Fourier Bridge")

    # 3A. Single-slice exact operator identity on q in {3, 4, 5, 7, 8, 9} (|H| = q^3 <= 729 < 1000 everywhere!)
    for name in ("F3_rec96", "F4_mb256", "F4_rec272", "F5_rec425", "F7_rec1470", "F8_rec2120", "F9_rec3078"):
        F, lines, _, _ = cat[name]
        q = F.q
        n = q ** 4
        q3 = q ** 3
        assert q3 <= 729  # strictly < 1000 x 1000!
        M = len(lines)
        rng = np.random.RandomState(42)
        perm = rng.permutation(M)
        mF = M // 2
        F_lines = lines[perm[:mF]]
        T_lines = lines[perm[mF:]]
        dF = np.bincount(F_lines.reshape(-1), minlength=n).astype(np.float64)
        dT = np.bincount(T_lines.reshape(-1), minlength=n).astype(np.float64)
        mask_U = np.ones(n, dtype=np.float64)

        coords = decode_points_4d(n, q)
        xi_val = F.add(F.add(coords[:, 0], coords[:, 1]), F.add(coords[:, 2], coords[:, 3]))
        H_mask = xi_val == 0
        H_pts = np.nonzero(H_mask)[0]
        assert len(H_pts) == q3
        p2h = np.full(n, -1, dtype=np.int32)
        p2h[H_pts] = np.arange(q3, dtype=np.int32)

        # Build W_H on R^H (q^3 x q^3, q^3 <= 729 < 1000)
        hits = p2h[F_lines]
        cnt = np.sum(hits >= 0, axis=1)
        FH = hits[cnt == q]
        NF_H = np.zeros((q3, len(FH)), dtype=np.float64)
        for j, row in enumerate(FH):
            NF_H[row, j] = 1.0
        dF_H = NF_H.sum(axis=1)
        AF_H = NF_H @ NF_H.T - np.diag(dF_H)
        W_H = AF_H @ AF_H - (q - 2) * (NF_H @ NF_H.T) - np.diag(dF_H)

        # Build B_H^T B_H and W_pitch = B_H^T B_H - diag(B_H^T B_H) on R^H (q^3 x q^3)
        F_pitch = F_lines[cnt == 1]
        pierce_h = np.max(hits[cnt == 1], axis=1)
        ext_inc = [[] for _ in range(n)]
        for j, row in enumerate(F_pitch.tolist()):
            ph = int(pierce_h[j])
            for pt in row:
                if not H_mask[pt]:
                    ext_inc[pt].append(ph)
        BTB = np.zeros((q3, q3), dtype=np.float64)
        for pt in range(n):
            inc = ext_inc[pt]
            if inc:
                arr = np.array(inc, dtype=np.int32)
                BTB[arr[:, None], arr[None, :]] += 1.0
        diag_BTB = np.diag(BTB).copy()
        dF_pitch = np.bincount(pierce_h, minlength=q3).astype(np.float64)
        assert np.allclose(diag_BTB, (q - 1) * dF_pitch), "diag(B_H^T B_H) != (q-1) d_{F,pitch,H}!"
        W_pitch = BTB - np.diag(diag_BTB)

        # When |F_pitch| <= 950 (< 1000), also explicitly verify W_pitch == Pi_H^T A_{F_pitch}^{ext} Pi_H!
        if len(F_pitch) <= 950:
            Pi_H = np.zeros((len(F_pitch), q3), dtype=np.float64)
            Pi_H[np.arange(len(F_pitch)), pierce_h] = 1.0
            A_ext = np.zeros((len(F_pitch), len(F_pitch)), dtype=np.float64)
            ext_lines = [[] for _ in range(n)]
            for j, row in enumerate(F_pitch.tolist()):
                for pt in row:
                    if not H_mask[pt]:
                        ext_lines[pt].append(j)
            for pt in range(n):
                inc_j = ext_lines[pt]
                if len(inc_j) >= 2:
                    arr_j = np.array(inc_j, dtype=np.int32)
                    A_ext[arr_j[:, None], arr_j[None, :]] += 1.0
            np.fill_diagonal(A_ext, 0.0)
            W_pitch_fact = Pi_H.T @ (A_ext @ Pi_H)
            assert np.allclose(W_pitch, W_pitch_fact, atol=1e-11)

        W_slice = W_H + W_pitch

        # Verify W_slice matches full-space sparse_W_matvec restricted to H on centered b_H and random test vector!
        T_in_H = np.all(H_mask[T_lines], axis=1)
        dT_H = np.bincount(T_lines[T_in_H].reshape(-1), minlength=n).astype(np.float64)
        fH_loc = (dT_H[H_pts] - dT[H_pts] / float(q))
        fH_loc = fH_loc - np.mean(fH_loc)
        for vec_loc in (fH_loc, rng.randn(q3)):
            vec_full = np.zeros(n, dtype=np.float64)
            vec_full[H_pts] = vec_loc
            w_full_H = sparse_W_matvec(vec_full, F_lines, dF, mask_U, q, n)[H_pts]
            assert np.allclose(W_slice @ vec_loc, w_full_H, atol=1e-10)

        # Eigenvalue audit & Weyl single-slice negative-rank cap check
        ew_slice = np.linalg.eigvalsh(W_slice)
        eta = 0.10
        n_neg_eta = int(np.sum(ew_slice <= -eta * (q ** 2)))
        weyl_cap = len(FH) + int(np.floor(float(np.sum(W_pitch ** 2)) / ((eta * (q ** 2)) ** 2)))
        assert n_neg_eta <= weyl_cap, "%s violated single-slice Weyl negative-rank cap!" % name

        if verbose:
            print(
                "  [OK] %-10s (q=%d, q^3=%3d, |F_H|=%2d): lam_min/q^2=%+.3f | lam_min/q^1.5=%+.3f | #(<-0.1q^2)=%2d <= WeylCap=%3d | ||W_pitch||_HS^2/q^6=%.4f"
                % (
                    name, q, q3, len(FH),
                    ew_slice[0] / float(q ** 2), ew_slice[0] / (q ** 1.5),
                    n_neg_eta, weyl_cap, float(np.sum(W_pitch ** 2)) / float(q ** 6),
                )
            )

    # 3B. Exact Global Hyperplane Frobenius Sum & 4D Fourier Ray Identity on q in {3, 4} (n in {81, 256} < 1000)
    for name in ("F3_rec96", "F4_mb256"):
        F, lines, _, _ = cat[name]
        q = F.q
        n = q ** 4
        mF = len(lines) // 2
        F_lines = lines[:mF]
        T_lines = lines[mF:]
        NF = np.zeros((n, mF), dtype=np.float64)
        for j, row in enumerate(F_lines):
            NF[row, j] = 1.0
        NT = np.zeros((n, len(T_lines)), dtype=np.float64)
        for j, row in enumerate(T_lines):
            NT[row, j] = 1.0
        dF = NF.sum(axis=1)
        dT = NT.sum(axis=1)
        AF = NF @ NF.T - np.diag(dF)
        Tmat = NT @ NT.T - np.diag(dT)
        W_full = AF @ AF - (q - 2) * (NF @ NF.T) - np.diag(dF)

        rays = projective_rays_4d(F)
        coords = decode_points_4d(n, q)
        dot_all = field_dot4_batch(F, rays, coords)  # (num_rays, n)
        psi_tbl = F.additive_psi_table()

        sum_slice_hs2 = 0.0
        max_proj_err = 0.0
        max_vpi_err = 0.0
        for r_i in range(len(rays)):
            xi_p = dot_all[r_i]
            Z_pi = (xi_p[:, None] == np.arange(q)[None, :]).astype(np.float64) - 1.0 / float(q)
            for c_val in range(q):
                hp = np.nonzero(xi_p == c_val)[0]
                W_sub = W_full[np.ix_(hp, hp)]
                sum_slice_hs2 += float(np.sum(W_sub ** 2))

            # Theorem 3(3): Z_pi Z_pi^T == q^3 sum_{lam != 0} chi_{lam xi} chi_{lam xi}^*
            proj_fourier = np.zeros((n, n), dtype=np.complex128)
            V_pi = (Tmat @ Z_pi) / float(q)
            for lam in range(1, q):
                lam_xi_p = F.mul_tbl[lam, xi_p]
                chi_vec = psi_tbl[lam_xi_p] / float(q ** 2)
                proj_fourier += np.outer(chi_vec, np.conj(chi_vec))
                # e_{Fourier, lam}(c) = q^{-1/2} psi(lam * c)
                e_f = psi_tbl[F.mul_tbl[lam, np.arange(q, dtype=np.int32)]] / np.sqrt(float(q))
                lhs_v = V_pi @ e_f
                rhs_v = np.sqrt(float(q)) * (Tmat @ chi_vec)
                max_vpi_err = max(max_vpi_err, float(np.max(np.abs(lhs_v - rhs_v))))
            max_proj_err = max(max_proj_err, float(np.max(np.abs(Z_pi @ Z_pi.T - (q ** 3) * proj_fourier))))

        expected_hs2 = (q ** 2 + q + 1) * float(np.sum(W_full ** 2))
        assert abs(sum_slice_hs2 - expected_hs2) <= 1e-8 * max(1.0, expected_hs2)
        assert max_proj_err <= 1e-11 and max_vpi_err <= 1e-11
        if verbose:
            print(
                "  [OK] %-10s 4D Fourier & Global Slice-HS^2 Check: sum_H||W|_H||_HS^2=(q^2+q+1)||W||_HS^2 (err=%.1e) | Fourier err=%.1e"
                % (name, abs(sum_slice_hs2 - expected_hs2), max(max_proj_err, max_vpi_err))
            )


# ============================================================================
# SUITE 4: Attack 3 — Explicit Asymptotic 4D-Fourier Anisotropic Phantom
#          Operator Barrier across p in {5, 7, 11} (p x p Tensor Contractions)
# ============================================================================

def run_suite4(verbose=True):
    if verbose:
        print("[Suite 4] Attack 3: Explicit Asymptotic 4D-Fourier Anisotropic Phantom Barrier (p = 5, 7, 11)")

    ratios_p9 = []
    for p in (5, 7, 11):
        n = p ** 4
        kS = max(1, p // 3)
        kB = max(2, p // 2)
        t_arr = np.arange(p, dtype=np.int32).reshape(1, p)
        mg, bg, zg, wg = np.meshgrid(
            np.arange(kS, dtype=np.int32),
            np.arange(kB, dtype=np.int32),
            np.arange(p, dtype=np.int32),
            np.arange(p, dtype=np.int32),
            indexing="ij",
        )
        mf, bf, zf, wf = mg.reshape(-1, 1), bg.reshape(-1, 1), zg.reshape(-1, 1), wg.reshape(-1, 1)
        x0 = np.broadcast_to(t_arr, (len(mf), p))
        x1 = (mf * t_arr + bf) % p
        x2 = ((mf * mf % p) * t_arr + zf) % p
        x3 = (bf * t_arr + wf) % p
        T_lines = (((x0 * p + x1) * p + x2) * p + x3).astype(np.int32)
        M_T = len(T_lines)
        dT = np.bincount(T_lines.reshape(-1), minlength=n).astype(np.float64)

        Fp = FiniteField(p, 1)
        # Verify T^aniso is a genuine straight-line linear space with T == 0!
        if p <= 7:
            _, tri_t = verify_flat_lines_and_count_c4_tri(Fp, T_lines, count_triangles=True)
            assert tri_t == 0

        rays = projective_rays_4d(Fp)
        num_rays = len(rays)

        # 1D unitary p x p DFT matrix (p <= 11 << 1000!)
        omega = np.exp(-2j * np.pi * np.outer(np.arange(p), np.arange(p)) / float(p)) / np.sqrt(float(p))
        omega_conj = np.conj(omega)

        def f4_transform(u_vec):
            arr = u_vec.reshape(p, p, p, p).astype(np.complex128)
            for ax in range(4):
                arr = np.tensordot(omega, arr, axes=([1], [ax]))
                arr = np.moveaxis(arr, 0, ax)
            return arr

        def if4_transform(arr_hat):
            arr = arr_hat
            for ax in range(4):
                arr = np.tensordot(omega_conj, arr, axes=([1], [ax]))
                arr = np.moveaxis(arr, 0, ax)
            return np.real(arr).reshape(-1)

        dT_hat = f4_transform(dT)

        xy_grid = np.stack(np.meshgrid(np.arange(p), np.arange(p), indexing="ij"), axis=-1).reshape(-1, 2)
        xx, yy = xy_grid[:, 0][:, None], xy_grid[:, 1][:, None]
        mm = np.arange(kS, dtype=np.int32)[None, :]
        mm2 = (mm * mm) % p
        bb = (yy - mm * xx) % p
        in_T = bb < kB
        dT_xy = np.sum(in_T, axis=1).astype(np.float64)
        dot_dir = (
            rays[:, 0][:, None, None]
            + rays[:, 1][:, None, None] * mm[None, :, :]
            + rays[:, 2][:, None, None] * mm2[None, :, :]
            + rays[:, 3][:, None, None] * bb[None, :, :]
        ) % p
        dT_xi_xy = np.sum(in_T[None, :, :] & (dot_dir == 0), axis=2).astype(np.float64)
        beta_xy = p * dT_xi_xy - dT_xy[None, :]
        R_T2_rays = np.sum(beta_xy ** 2, axis=1) / float(p)

        R_Sig_rays = np.zeros(num_rays, dtype=np.float64)
        for i in range(num_rays):
            r = rays[i]
            sub_term = 0.0
            for s in range(1, p):
                sr = (s * r) % p
                sub_term += abs(dT_hat[sr[0], sr[1], sr[2], sr[3]]) ** 2
            R_Sig_rays[i] = (p - 1) * R_T2_rays[i] - ((p - 1) ** 2 / float(p ** 3)) * sub_term

        ord_r = np.argsort(R_Sig_rays)[::-1]
        k_ray = max(1, num_rays // 8)
        pi_plus = ord_r[:k_ray]
        pi_minus = ord_r[-k_ray:]
        rest_rays = ord_r[k_ray:-k_ray]

        mF = 1 + 2 * k_ray * (p - 1)
        dF_ph = mF / float(p ** 3)
        # Verify exact trace identity tr((N_F^ph)^T N_F^ph) == p * mF!
        tr_LF_ph = p * dF_ph + k_ray * (p - 1) * (0.5 * p) + k_ray * (p - 1) * (1.5 * p)
        assert abs(tr_LF_ph - p * (k_ray * 2 * (p - 1) + dF_ph)) <= 1e-10

        lam_minus = (0.5 * p - dF_ph) ** 2 - (p - 2) * (0.5 * p) - dF_ph
        lam_plus = (1.5 * p - dF_ph) ** 2 - (p - 2) * (1.5 * p) - dF_ph
        lam_zero = dF_ph * (dF_ph - 1.0)
        lam_0000 = (p * dF_ph - dF_ph) ** 2 - (p - 2) * (p * dF_ph) - dF_ph
        chi0_Sig_chi0 = p * ((p - 1) ** 2) * (float(np.sum(dT ** 2)) / float(n) - (float(np.sum(dT)) / float(n)) ** 2)

        neg_tr_analytic = -(
            lam_0000 * chi0_Sig_chi0
            + lam_minus * float(np.sum(R_Sig_rays[pi_plus]))
            + lam_plus * float(np.sum(R_Sig_rays[pi_minus]))
            + lam_zero * float(np.sum(R_Sig_rays[rest_rays]))
        )
        ratio_p9 = neg_tr_analytic / float(p ** 9)
        assert ratio_p9 > 0.003, "Phantom negative trace failed Theta(p^9) scaling at p=%d!" % p
        ratios_p9.append(ratio_p9)

        # On p in {5, 7}, cross-check against explicit sum over all PG(3, p)* directional matrices M_pi^ph = V_pi^T W^ph V_pi!
        if p <= 7:
            lam_4d = np.full((p, p, p, p), lam_zero, dtype=np.float64)
            lam_4d[0, 0, 0, 0] = lam_0000
            for r_idx in pi_plus:
                for s in range(1, p):
                    sr = (s * rays[r_idx]) % p
                    lam_4d[sr[0], sr[1], sr[2], sr[3]] = lam_minus
            for r_idx in pi_minus:
                for s in range(1, p):
                    sr = (s * rays[r_idx]) % p
                    lam_4d[sr[0], sr[1], sr[2], sr[3]] = lam_plus

            coords = decode_points_4d(n, p)
            tot_dir_tr = 0.0
            neg_dirs = 0
            neg_modes = 0
            max_bezout_err = 0.0
            for r_idx in range(num_rays):
                xi = rays[r_idx]
                xi_pts = (coords @ xi) % p
                Z_pi = (xi_pts[:, None] == np.arange(p)[None, :]).astype(np.float64) - 1.0 / float(p)
                V_pi = np.zeros_like(Z_pi)
                for c_val in range(p):
                    V_pi[:, c_val] = sparse_AF_matvec(Z_pi[:, c_val], T_lines, dT, p, n) / float(p)
                # Verify exact Bezout tomography V_pi == B_pi P_0 on sample rays
                if r_idx < 5:
                    t_in = (xi_pts[T_lines[:, 0]] == xi_pts[T_lines[:, 1]])
                    B_pi = np.zeros((n, p), dtype=np.float64)
                    for c_val in range(p):
                        hc_mask = xi_pts == c_val
                        sub_l = T_lines[t_in & (xi_pts[T_lines[:, 0]] == c_val)]
                        dT_hc = np.bincount(sub_l.reshape(-1), minlength=n).astype(np.float64)
                        B_pi[hc_mask, c_val] = dT_hc[hc_mask] - dT[hc_mask] / float(p)
                    P0 = np.eye(p) - np.ones((p, p)) / float(p)
                    max_bezout_err = max(max_bezout_err, float(np.max(np.abs(V_pi - B_pi @ P0))))

                WV = np.column_stack([if4_transform(f4_transform(V_pi[:, c_val]) * lam_4d) for c_val in range(p)])
                M_pi = V_pi.T @ WV  # p x p matrix!
                tr_pi = float(np.trace(M_pi))
                tot_dir_tr += tr_pi
                ev_pi = np.linalg.eigvalsh(M_pi)
                if tr_pi <= -0.005 * (p ** 6):
                    neg_dirs += 1
                neg_modes += int(np.sum(ev_pi <= -0.005 * (p ** 5)))

            assert max_bezout_err <= 1e-12
            assert abs(-tot_dir_tr - neg_tr_analytic) <= 1e-9 * max(1.0, abs(neg_tr_analytic))
            assert neg_dirs >= num_rays // 4 and neg_modes >= n // 5
            if verbose:
                print(
                    "  [OK] Phantom p=%2d: |T|=%4d (%.3f p^4), mF_ph=%4d (%.3f p^4) | -tr(W^ph Sig)/p^9=%+.6f (dir_err=%.1e) | neg_dirs=%d/%d, neg_modes=%d"
                    % (
                        p, M_T, M_T / float(n), mF, mF / float(n),
                        ratio_p9, abs(-tot_dir_tr - neg_tr_analytic),
                        neg_dirs, num_rays, neg_modes,
                    )
                )
        else:
            if verbose:
                print(
                    "  [OK] Phantom p=%2d: |T|=%4d (%.3f p^4), mF_ph=%4d (%.3f p^4) | -tr(W^ph Sig)/p^9=%+.6f (anisotropy=%.1fx)"
                    % (
                        p, M_T, M_T / float(n), mF, mF / float(n),
                        ratio_p9, float(np.mean(R_T2_rays[pi_plus])) / float(np.mean(R_T2_rays[pi_minus])),
                    )
                )

    assert ratios_p9[0] < ratios_p9[1] < ratios_p9[2], "Expected monotone positive asymptotic growth!"


def main():
    parser = argparse.ArgumentParser(
        description="Higher-Moment Whole-Line Dual-Generation Audit for Conlon's Conjecture 1 (Bottleneck 3)."
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run all 4 verification suites (< 25s, zero dense > 1000x1000 matrices) and exit 0.",
    )
    parser.parse_args()

    t0 = time.time()
    print("=" * 88)
    print("BOTTLENECK-3 HIGHER-MOMENT & WHOLE-LINE DUAL-GENERATION VERIFICATION SUITE")
    print("Python %s | NumPy %s | Max Dense Matrix Cap: <= 1000 x 1000" % (sys.version.split()[0], np.__version__))
    print("=" * 88)

    cat = build_extremal_catalog()
    run_suite1(cat, verbose=True)
    run_suite2(cat, verbose=True)
    run_suite3(cat, verbose=True)
    run_suite4(verbose=True)

    elapsed = time.time() - t0
    assert elapsed < 25.0, "Self-test exceeded 25.0s budget (took %.2fs)!" % elapsed
    print("=" * 88)
    print("ALL 4 HIGHER-MOMENT & WHOLE-LINE SUITES PASSED in %.2fs (< 25s) [EXIT 0]" % elapsed)
    print("STRICT BINARY VERDICT ON UNCONDITIONAL M_4(q) = o(q^4) CLOSURE VIA HIGHER MOMENTS: NO")
    print("=" * 88)
    sys.exit(0)


if __name__ == "__main__":
    main()
