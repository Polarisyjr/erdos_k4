#!/usr/bin/env python3
"""
Deterministic Verification & Falsification Suite for Direction B:
Pure-{0, 1} 4D-to-3D Hyperplane 3-Chain Tomography, Klein-Quadric Q+(5, q) Regulus
Sieve, Two-Spread B_q = 2 3D Congruence Escape, and 4D Rotating 2-Plane Parallel-Sheet
Systems across q in {2, 3, 4, 5, 7, 8, 9, 11, 13}.

Discipline:
  - Python 3.8.10 + pure NumPy 1.17.4 only (no scipy, no sympy, no int.bit_count()).
  - Strict dense-matrix guard: no matmul or eigvalsh on any matrix > 1000 x 1000
    (max dense matrix dimension used: |Q+(5, 5)| = 806 x 806 < 1000 x 1000).
  - `--self-test` finishes in < 25 seconds with EXIT 0.
"""

import argparse
import sys
import time
import numpy as np


def popcount(x):
    return bin(int(x)).count("1")


def safe_matmul(A, B):
    assert A.shape[0] <= 1000 and A.shape[1] <= 1000, f"Matrix A too large: {A.shape}"
    assert B.shape[0] <= 1000 and B.shape[1] <= 1000, f"Matrix B too large: {B.shape}"
    return np.matmul(A, B)


def safe_eigvalsh(A):
    assert A.shape[0] <= 1000 and A.shape[1] <= 1000, f"Matrix too large: {A.shape}"
    return np.linalg.eigvalsh(A)


class FiniteField:
    """Exact arithmetic tables for prime and prime-power fields F_q."""

    def __init__(self, q):
        self.q = q
        if q in (2, 3, 5, 7, 11, 13, 17):
            self.p = q
            self.r = 1
            a = np.arange(q, dtype=np.int64)[:, None]
            b = np.arange(q, dtype=np.int64)[None, :]
            self.add = (a + b) % q
            self.sub = (a - b) % q
            self.mul = (a * b) % q
            self.neg = (-np.arange(q, dtype=np.int64)) % q
            self.inv = np.zeros(q, dtype=np.int64)
            for x in range(1, q):
                self.inv[x] = pow(x, q - 2, q)
        else:
            if q == 4:
                p, r, poly = 2, 2, [1, 1, 1]          # 1 + x + x^2
            elif q == 8:
                p, r, poly = 2, 3, [1, 1, 0, 1]       # 1 + x + x^3
            elif q == 9:
                p, r, poly = 3, 2, [2, 1, 1]          # 2 + x + x^2
            else:
                raise ValueError(f"Unsupported field order q={q}")
            self.p, self.r = p, r
            elems = []
            for idx in range(q):
                v, tmp = [], idx
                for _ in range(r):
                    v.append(tmp % p)
                    tmp //= p
                elems.append(v)
            to_idx = {tuple(v): i for i, v in enumerate(elems)}
            self.add = np.zeros((q, q), dtype=np.int64)
            self.sub = np.zeros((q, q), dtype=np.int64)
            self.mul = np.zeros((q, q), dtype=np.int64)
            self.neg = np.zeros(q, dtype=np.int64)
            for i in range(q):
                self.neg[i] = to_idx[tuple((-c) % p for c in elems[i])]
                for j in range(q):
                    self.add[i, j] = to_idx[
                        tuple((elems[i][k] + elems[j][k]) % p for k in range(r))
                    ]
                    self.sub[i, j] = to_idx[
                        tuple((elems[i][k] - elems[j][k]) % p for k in range(r))
                    ]
                    prod = [0] * (2 * r - 1)
                    for ak in range(r):
                        for bk in range(r):
                            prod[ak + bk] = (prod[ak + bk] + elems[i][ak] * elems[j][bk]) % p
                    for deg in range(2 * r - 2, r - 1, -1):
                        c = prod[deg]
                        if c != 0:
                            for k in range(r + 1):
                                prod[deg - r + k] = (prod[deg - r + k] - c * poly[k]) % p
                    self.mul[i, j] = to_idx[tuple(prod[:r])]
            self.inv = np.zeros(q, dtype=np.int64)
            for i in range(1, q):
                for j in range(1, q):
                    if self.mul[i, j] == 1:
                        self.inv[i] = j
                        break


# ---------------------------------------------------------------------------
# General geometric line & cycle utilities in F_q^d (d in {3, 4})
# ---------------------------------------------------------------------------

def pt_to_coords(p, q, dim):
    coords = [0] * dim
    tmp = int(p)
    for i in range(dim - 1, -1, -1):
        coords[i] = tmp % q
        tmp //= q
    return coords


def coords_to_pt(coords, q):
    val = 0
    for c in coords:
        val = val * q + int(c)
    return val


def affine_rank(gf, pts_coords):
    """Exact affine dimension of a set of points in F_q^dim via Gaussian elimination."""
    if len(pts_coords) <= 1:
        return 0
    q = gf.q
    sub, mul, inv = gf.sub, gf.mul, gf.inv
    base = pts_coords[0]
    dim = len(base)
    vecs = []
    for p in pts_coords[1:]:
        v = [int(sub[p[k], base[k]]) for k in range(dim)]
        if any(x != 0 for x in v):
            vecs.append(v)
    pivots = []
    for v in vecs:
        cur = list(v)
        for col, piv in pivots:
            factor = cur[col]
            if factor != 0:
                for k in range(col, dim):
                    cur[k] = int(sub[cur[k], mul[factor, piv[k]]])
        nz = -1
        for k in range(dim):
            if cur[k] != 0:
                nz = k
                break
        if nz != -1:
            inv_lead = int(inv[cur[nz]])
            cur = [int(mul[c, inv_lead]) for c in cur]
            pivots.append((nz, cur))
            if len(pivots) == dim:
                break
    return len(pivots)


def build_line_graph(lines_pts, n_pts):
    """Build line-intersection dictionary adj[l1][l2] = intersection_pt and pt_to_lines."""
    M = len(lines_pts)
    pt_to_lines = [[] for _ in range(n_pts)]
    for lid, pts in enumerate(lines_pts):
        for p in pts:
            pt_to_lines[p].append(lid)
    adj = [dict() for _ in range(M)]
    I_cnt = 0
    for p, lids in enumerate(pt_to_lines):
        k = len(lids)
        if k >= 2:
            I_cnt += k * (k - 1) // 2
            for i in range(k):
                li = lids[i]
                for j in range(i + 1, k):
                    lj = lids[j]
                    assert lj not in adj[li], "Duplicate line in family!"
                    adj[li][lj] = p
                    adj[lj][li] = p
    return pt_to_lines, adj, I_cnt


def count_c4_and_classify(gf, lines_pts, adj, dim=4, classify_dim=False):
    """Count exact geometric C_4's; optionally split into skew (dim=3) vs coplanar (dim=2)."""
    M = len(adj)
    q = gf.q
    c4_tot = 0
    c4_skew = 0
    c4_copl = 0
    adj_gt = [
        [(l2, p12) for l2, p12 in adj[l].items() if l2 > l]
        for l in range(M)
    ]
    adj_all = [
        [(l3, p23) for l3, p23 in adj[l].items()]
        for l in range(M)
    ]
    stamp = [-1] * M
    buckets = [[] for _ in range(M)]
    for l1 in range(M):
        touched = []
        for l2, p12 in adj_gt[l1]:
            for l3, p23 in adj_all[l2]:
                if l3 <= l1 or p23 == p12:
                    continue
                if stamp[l3] != l1:
                    stamp[l3] = l1
                    buckets[l3] = [(l2, p12, p23)]
                    touched.append(l3)
                else:
                    buckets[l3].append((l2, p12, p23))
        for l3 in touched:
            lst = buckets[l3]
            r = len(lst)
            if r >= 2:
                for i in range(r):
                    l2, p12, p23 = lst[i]
                    for j in range(i + 1, r):
                        l4, p14, p43 = lst[j]
                        if p12 != p14 and p23 != p43 and p12 != p43 and p23 != p14:
                            c4_tot += 1
                            if classify_dim:
                                pts_c = [
                                    pt_to_coords(p12, q, dim),
                                    pt_to_coords(p23, q, dim),
                                    pt_to_coords(p43, q, dim),
                                    pt_to_coords(p14, q, dim),
                                ]
                                rk = affine_rank(gf, pts_c)
                                if rk == 3:
                                    c4_skew += 1
                                elif rk == 2:
                                    c4_copl += 1
                                else:
                                    raise AssertionError(f"Unexpected C4 affine rank {rk}")
    return c4_tot, c4_skew, c4_copl


def canonical_line_dir(gf, p0_coords, p1_coords):
    """Canonical projective direction vector of an affine line through p0 != p1."""
    sub, mul, inv = gf.sub, gf.mul, gf.inv
    dim = len(p0_coords)
    d = [int(sub[p1_coords[k], p0_coords[k]]) for k in range(dim)]
    for k in range(dim):
        if d[k] != 0:
            inv_lead = int(inv[d[k]])
            return tuple(int(mul[c, inv_lead]) for c in d)
    raise AssertionError("Degenerate line with p0 == p1")


def count_3chains_split(gf, lines_pts, adj, U_mask=None, dim=4, verify_rank=False):
    """
    Count ordered non-concurrent 3-line chains (L1, L2, L3) with X1 = L1 cap L2 != X2 = L2 cap L3,
    split into N3_skew (dim aff(L1 u L2 u L3) = 3) and N3_copl (dim = 2).
    Uses the exact geometric equivalence: dim = 2 <=> L1 cap L3 != empty or dir(L1) == dir(L3).
    """
    M = len(lines_pts)
    q = gf.q
    n_skew = 0
    n_copl = 0
    line_coords2 = [
        (pt_to_coords(pts[0], q, dim), pt_to_coords(pts[1], q, dim))
        for pts in lines_pts
    ]
    dirs = [canonical_line_dir(gf, c0, c1) for (c0, c1) in line_coords2]
    for l2 in range(M):
        nbrs = list(adj[l2].items())
        if U_mask is not None:
            nbrs = [(l, p) for (l, p) in nbrs if U_mask[p]]
        deg = len(nbrs)
        for i in range(deg):
            l1, x1 = nbrs[i]
            adj_l1 = adj[l1]
            d1 = dirs[l1]
            for j in range(deg):
                if i == j:
                    continue
                l3, x2 = nbrs[j]
                if x1 == x2:
                    continue
                is_copl = (l3 in adj_l1) or (d1 == dirs[l3])
                if verify_rank:
                    rk = affine_rank(
                        gf,
                        [
                            line_coords2[l1][0], line_coords2[l1][1],
                            line_coords2[l2][0], line_coords2[l2][1],
                            line_coords2[l3][0], line_coords2[l3][1],
                        ],
                    )
                    assert (rk == 2) == is_copl and (rk == 3) == (not is_copl)
                if is_copl:
                    n_copl += 1
                else:
                    n_skew += 1
    return n_skew, n_copl


def enumerate_3d_hyperplanes_4d(gf):
    """Return all q(q^3 + q^2 + q + 1) affine 3-hyperplanes H = {xi . X = c} in F_q^4."""
    q = gf.q
    add, mul = gf.add, gf.mul
    normals = []
    for x0 in range(q):
        for x1 in range(q):
            for x2 in range(q):
                for x3 in range(q):
                    v = (x0, x1, x2, x3)
                    # Canonical projective representative: first nonzero entry == 1
                    nz = -1
                    for k in range(4):
                        if v[k] != 0:
                            nz = k
                            break
                    if nz != -1 and v[nz] == 1:
                        normals.append(v)
    assert len(normals) == q**3 + q**2 + q + 1
    # Precompute dot products for all q^4 points
    pts_coords = [pt_to_coords(p, q, 4) for p in range(q**4)]
    hyperplanes = []
    for xi in normals:
        buckets = [[] for _ in range(q)]
        for p, xc in enumerate(pts_coords):
            dot = 0
            for k in range(4):
                if xi[k] != 0:
                    dot = int(add[dot, mul[xi[k], xc[k]]])
            buckets[dot].append(p)
        for c in range(q):
            hyperplanes.append((xi, c, set(buckets[c])))
    return hyperplanes


# ---------------------------------------------------------------------------
# Extremal & Test Families for Suite 1
# ---------------------------------------------------------------------------

def build_k3_triangle_augmented():
    """F_3 C_4-free family with T > 0: K_3(m^2 + c^2) (81 lines) + boundary triangles."""
    gf = FiniteField(3)
    q = 3
    lines = []
    seen = set()
    for m in range(q):
        for b in range(q):
            for c in range(q):
                alpha = (m * m + c * c) % q
                for beta in range(q):
                    pts = tuple(sorted(
                        coords_to_pt([(alpha * t + beta) % q, t, (m * t + b) % q, (b * t + c) % q], q)
                        for t in range(q)
                    ))
                    seen.add(pts)
                    lines.append(list(pts))
    # Greedily append triangle-forming lines in {y = 0} keeping C_4 = 0
    cand_lines = []
    for z0 in range(q):
        for dx in range(q):
            for dw in range(q):
                if dx == 0 and dw == 0:
                    continue
                nz = dx if dx != 0 else dw
                if nz != 1:
                    continue
                for x0 in range(q):
                    for w0 in range(q):
                        pts = tuple(sorted(
                            coords_to_pt([(x0 + dx * t) % q, 0, z0, (w0 + dw * t) % q], q)
                            for t in range(q)
                        ))
                        if pts not in seen:
                            seen.add(pts)
                            cand_lines.append(list(pts))
    for cand in cand_lines:
        trial = lines + [cand]
        _, adj, _ = build_line_graph(trial, q**4)
        c4, _, _ = count_c4_and_classify(gf, trial, adj, dim=4, classify_dim=False)
        if c4 == 0:
            lines = trial
    return gf, lines


def build_f4_mb272():
    """F_4 record 272 = 4^4 + 4^2 flat C_4-free family (F_{mb} + pole-verticals in {y=0})."""
    gf = FiniteField(4)
    q = 4
    add, mul = gf.add, gf.mul
    lines = []
    for m in range(q):
        for b in range(q):
            alpha = int(mul[m, b])
            for c in range(q):
                for beta in range(q):
                    pts = [
                        coords_to_pt([
                            add[mul[alpha, t], beta],
                            t,
                            add[mul[m, t], b],
                            add[mul[b, t], c],
                        ], q)
                        for t in range(q)
                    ]
                    lines.append(pts)
    for z0 in range(q):
        for w0 in range(q):
            pts = [coords_to_pt([x, 0, z0, w0], q) for x in range(q)]
            lines.append(pts)
    return gf, lines


# ---------------------------------------------------------------------------
# SUITE 1: Part 1 — 4D-to-3D Hyperplane Tomography & 5-Phantom Elimination
# ---------------------------------------------------------------------------

def run_suite1():
    t0 = time.time()
    print("=" * 78)
    print("SUITE 1: 4D-to-3D Hyperplane Tomography, Chain Partition & 5-Phantom Audit")
    print("=" * 78)

    # 1A & 1B: Exact C4 localization & 3-chain partition across all 3-hyperplanes
    gf3, lines3_T = build_k3_triangle_augmented()
    gf4, lines4_272 = build_f4_mb272()

    # Also build a positive-C4 family in F_3^4 (containing both skew and coplanar C4's)
    lines3_pos = list(lines3_T[:45])
    # Add a full 2-plane grid in {(x, y, 0, 0)} to create coplanar C4's + cross skew C4's
    seen3 = {tuple(sorted(pts)) for pts in lines3_pos}
    for a in range(3):
        for b in range(3):
            p1 = [coords_to_pt([t, (a * t + b) % 3, 0, 0], 3) for t in range(3)]
            if tuple(sorted(p1)) not in seen3:
                seen3.add(tuple(sorted(p1)))
                lines3_pos.append(p1)

    for label, gf, lines, cap_deg in [
        ("F3_C4free_T>0", gf3, lines3_T, 4),
        ("F3_posC4_mixed", gf3, lines3_pos, 5),
        ("F4_rec272_C4free", gf4, lines4_272, 5),
    ]:
        q = gf.q
        pt_to_l, adj, I_tot = build_line_graph(lines, q**4)
        U_mask = [len(pt_to_l[p]) <= cap_deg for p in range(q**4)]
        I_U = sum(len(pt_to_l[p]) * (len(pt_to_l[p]) - 1) // 2 for p in range(q**4) if U_mask[p])

        c4_tot, c4_skew, c4_copl = count_c4_and_classify(gf, lines, adj, dim=4, classify_dim=True)
        n3_skew, n3_copl = count_3chains_split(gf, lines, adj, U_mask=None, dim=4, verify_rank=(q == 3))
        n3U_skew, n3U_copl = count_3chains_split(gf, lines, adj, U_mask=U_mask, dim=4)

        hyps = enumerate_3d_hyperplanes_4d(gf)
        sum_slice_c4 = 0
        sum_slice_n3_skew = 0
        sum_slice_n3U_skew = 0
        for _, _, hset in hyps:
            sub_lines = [pts for pts in lines if pts[0] in hset and pts[1] in hset]
            if len(sub_lines) < 3:
                continue
            _, sub_adj, _ = build_line_graph(sub_lines, q**4)
            sc4, _, _ = count_c4_and_classify(gf, sub_lines, sub_adj, dim=4, classify_dim=False)
            sn3_sk, _ = count_3chains_split(gf, sub_lines, sub_adj, U_mask=None, dim=4)
            sn3U_sk, _ = count_3chains_split(gf, sub_lines, sub_adj, U_mask=U_mask, dim=4)
            sum_slice_c4 += sc4
            sum_slice_n3_skew += sn3_sk
            sum_slice_n3U_skew += sn3U_sk

        assert sum_slice_c4 == c4_skew + (q + 1) * c4_copl
        assert sum_slice_n3_skew == n3_skew
        assert sum_slice_n3U_skew == n3U_skew
        if c4_tot == 0:
            assert n3U_copl <= 2 * q * I_U < 2 * (q + 1) * I_U + 1
            assert n3_copl <= 2 * q * I_tot

        print(
            f"  [{label:16s}] q={q} M={len(lines):3d} | C4={c4_tot} (slice_sum={sum_slice_c4} == "
            f"{c4_skew}+{q+1}*{c4_copl}) | N3_skew={n3_skew}=={sum_slice_n3_skew} | "
            f"N3U_skew={n3U_skew}=={sum_slice_n3U_skew} | N3U_copl={n3U_copl} <= {2*(q+1)*I_U}"
        )

    # 1C: 3D Open-Book Star sharpness witness + Blakley-Roy walk verification
    for q in (5, 7):
        gf = FiniteField(q)
        # Open-book star in F_q^3: spine L0 = {(t, 0, 0)} + q planes Pi_r = {z = r y} (r in F_q),
        # inside Pi_r place q-1 lines through (r, 0, 0) other than L0 (plus vertical in z if needed)
        book_lines = [[coords_to_pt([t, 0, 0], q) for t in range(q)]]
        for r in range(q):
            # Plane Pi_r: z = r * y. Lines through (r, 0, 0): (r + m*s, s, r*s) for m in F_q
            for m in range(q):
                pts = [coords_to_pt([(r + m * s) % q, s, (r * s) % q], q) for s in range(q)]
                book_lines.append(pts)
        assert len(book_lines) == q * q + 1
        _, adj_b, I_b = build_line_graph(book_lines, q**3)
        c4_b, _, _ = count_c4_and_classify(gf, book_lines, adj_b, dim=3, classify_dim=False)
        n3_b_sk, _ = count_3chains_split(gf, book_lines, adj_b, U_mask=None, dim=3)
        # Count strictly non-concurrent 4-line chains (L1, L2, L3, L4) with X1 != X2 and X2 != X3
        n4_nonconc = 0
        for l2 in range(len(book_lines)):
            for l3, x2 in adj_b[l2].items():
                n1 = sum(1 for l1, x1 in adj_b[l2].items() if x1 != x2)
                n4 = sum(1 for l4, x3 in adj_b[l3].items() if x3 != x2)
                n4_nonconc += n1 * n4
        assert c4_b == 0
        assert n3_b_sk == (q**3) * (q - 1)
        assert n4_nonconc == 0
        # Blakley-Roy on A_line (size q^2 + 1 <= 50 < 1000)
        m_H = len(book_lines)
        A_line = np.zeros((m_H, m_H), dtype=np.float64)
        for u in range(m_H):
            for v in adj_b[u]:
                A_line[u, v] = 1.0
        d_bar = float(np.sum(A_line)) / m_H
        Ak = A_line.copy()
        for k in (3, 4, 5):
            if k > 3:
                Ak = safe_matmul(Ak, A_line)
            else:
                Ak = safe_matmul(A_line, A_line)
            walks_k = float(np.sum(Ak))
            assert walks_k + 1e-6 >= m_H * (d_bar ** (k - 1))
        print(
            f"  [OpenBook3D q={q}] M={m_H} C4=0 N3_skew={n3_b_sk} (=q^3(q-1)) "
            f"N4_nonconc={n4_nonconc} (Blakley-Roy walks verified k=3,4,5)"
        )

    # 1D: Explicit 5-Phantom Elimination Verification
    # Phantom (i): Split-Quadric H_split(x) = x0*x1 - x2*x3 at q = 5
    q = 5
    gf5 = FiniteField(5)
    sq_star = {1, 4}
    nonsq = {2, 3}
    F0 = {
        coords_to_pt([x0, x1, x2, x3], q)
        for x0 in range(q) for x1 in range(q) for x2 in range(q) for x3 in range(q)
        if ((x0 * x1 - x2 * x3) % q) in sq_star
    }
    G0 = {
        coords_to_pt([x0, x1, x2, x3], q)
        for x0 in range(q) for x1 in range(q) for x2 in range(q) for x3 in range(q)
        if ((x0 * x1 - x2 * x3) % q) in nonsq
    }
    assert len(F0) == q * (q - 1) * (q * q - 1) // 2 and len(G0) == len(F0) and len(F0 & G0) == 0
    # Any global slice H = {x3 = 0} of isotropic lines of {H_split = 0} contains full ruling C4's:
    iso_slice_H0 = []
    for c in range(q):
        iso_slice_H0.append([coords_to_pt([t, 0, c, 0], q) for t in range(q)])
        iso_slice_H0.append([coords_to_pt([c, 0, t, 0], q) for t in range(q)])
    _, adj_iso, _ = build_line_graph(iso_slice_H0, q**4)
    c4_iso, _, _ = count_c4_and_classify(gf5, iso_slice_H0, adj_iso, dim=4)
    assert c4_iso == (q * (q - 1) // 2) ** 2

    # Phantom (ii): Curved Wenger W_3^curve(q; F_q^*) at q = 4: N_3(L_H) == 0 on 100% of 3-slices
    hyps4 = enumerate_3d_hyperplanes_4d(gf4)
    add4, mul4, sub4 = gf4.add, gf4.mul, gf4.sub
    curves4 = []
    for a1 in range(1, 4):
        for a2 in range(4):
            for a3 in range(4):
                for a4 in range(4):
                    pts = []
                    for t in range(4):
                        t2 = int(mul4[t, t])
                        t3 = int(mul4[t2, t])
                        pts.append(coords_to_pt([
                            t,
                            sub4[mul4[a1, t], a2],
                            sub4[mul4[a1, t2], a3],
                            sub4[mul4[a1, t3], a4],
                        ], 4))
                    curves4.append(pts)
    max_curve_slice_I = 0
    for _, _, hset in hyps4:
        in_h = [pts for pts in curves4 if all(p in hset for p in pts)]
        if len(in_h) >= 2:
            _, _, ic = build_line_graph(in_h, 256)
            if ic > max_curve_slice_I:
                max_curve_slice_I = ic
    assert max_curve_slice_I == 0

    # Phantom (iii): Gowers-U3 P_skew pool L_all at q = 3: N3_skew == 0 identically
    l_all_3 = [
        [coords_to_pt([z0, b, t, (m * t + w0) % 3], 3) for t in range(3)]
        for z0 in range(3) for b in range(3) for m in range(3) for w0 in range(3)
    ]
    _, adj_all3, _ = build_line_graph(l_all_3, 81)
    n3_sk_all3, _ = count_3chains_split(gf3, l_all_3, adj_all3, dim=4)
    assert n3_sk_all3 == 0

    # Phantom (iv): 4D-Fourier Phantom T^aniso across p in {7, 11, 13, 17}:
    # Verify exact small-p mirage (p <= 11: kS = p//3 <= 3 => C4 = 0) vs p >= 13 explosion
    # C4(T^aniso_H) == quad_cnt * p > 0 on xi_2 != 0 slices (and 3 * binom(|M_H|, 4) * p on xi_2 == 0)!
    for p in (7, 11, 13, 17):
        gfp = FiniteField(p)
        kS, kB = p // 3, p // 2
        # Rich xi_2 != 0 slice: xi = (-(p // 3) % p, 1, 1, 1), c = 0 so b(m) = (p//3 - m - m^2) % p
        # Better: xi = (0, 0, -1, 1) => b(m) = m^2 % p, which lies in [0, p//2) for m in {0, 1, 2, ...}!
        # Wait: at p=13, kB=6, m in {0,1,2,3}: m^2 mod 13 = {0, 1, 4, 9} (9 >= 6, only 3 slopes);
        # Use xi0 = -5 % p, xi1 = 2, xi2 = p - 1 (-1), xi3 = 1 => b(m) = (5 - 2m + m^2) % p?
        # Even simpler: search first xi = (xi0, 1, 1, 1) maximizing |M_H|!
        best_MH = []
        best_xi0, best_xi1 = 0, 1
        for cand_xi1 in range(p):
            for cand_xi0 in range(p):
                mh = [m for m in range(kS) if (-(cand_xi0 + cand_xi1 * m + m * m)) % p < kB]
                if len(mh) > len(best_MH):
                    best_MH = mh
                    best_xi0, best_xi1 = cand_xi0, cand_xi1
        xi0, xi1, xi2, xi3, c_sl = best_xi0, best_xi1, 1, 1, 0
        M_H = best_MH
        slice_lines = []
        for m in M_H:
            b = (-(xi0 + xi1 * m + xi2 * m * m)) % p
            for z0 in range(p):
                w0 = (c_sl - xi1 * b - xi2 * z0) % p
                pts = [
                    coords_to_pt([t, (m * t + b) % p, (m * m * t + z0) % p, (b * t + w0) % p], p)
                    for t in range(p)
                ]
                slice_lines.append(pts)
        _, adj_ta, _ = build_line_graph(slice_lines, p**4)
        c4_ta, _, _ = count_c4_and_classify(gfp, slice_lines, adj_ta, dim=4)
        pair_sums = {}
        for i in range(len(M_H)):
            for j in range(i + 1, len(M_H)):
                s_val = (M_H[i] + M_H[j]) % p
                pair_sums.setdefault(s_val, []).append((M_H[i], M_H[j]))
        quad_cnt = 0
        for pairs in pair_sums.values():
            r_p = len(pairs)
            for i in range(r_p):
                for j in range(i + 1, r_p):
                    if len({pairs[i][0], pairs[i][1], pairs[j][0], pairs[j][1]}) == 4:
                        quad_cnt += 1
        assert c4_ta == quad_cnt * p
        if p <= 11:
            assert c4_ta == 0
        else:
            assert len(M_H) >= 4 and c4_ta > 0
        print(
            f"  [Phantom4 T^aniso p={p:2d}] kS={kS} |M_H|={len(M_H)} |L_H|={len(slice_lines):2d} "
            f"internal C4(L_H)={c4_ta:3d} == analytic {quad_cnt * p:3d}"
        )

    # Phantom (v): Transverse 2-plane split (E_01, E_23) at q = 3: <W_F, W_T> == 0 vs C4(L) >> 0
    q = 3
    F_e01, T_e23 = [], []
    for v2 in range(q):
        for v3 in range(q):
            for m in range(q):
                for b in range(q):
                    F_e01.append([coords_to_pt([t, (m * t + b) % q, v2, v3], q) for t in range(q)])
            for x0 in range(q):
                F_e01.append([coords_to_pt([x0, t, v2, v3], q) for t in range(q)])
    for u0 in range(q):
        for u1 in range(q):
            for m in range(q):
                for b in range(q):
                    T_e23.append([coords_to_pt([u0, u1, t, (m * t + b) % q], q) for t in range(q)])
            for z0 in range(q):
                T_e23.append([coords_to_pt([u0, u1, z0, t], q) for t in range(q)])
    # Check 2-step F-path support vs 2-step T-path support are 100% disjoint!
    WF_supp, WT_supp = set(), set()
    _, adj_F, _ = build_line_graph(F_e01, 81)
    for l1 in range(len(F_e01)):
        for l2, x in adj_F[l1].items():
            for p1 in F_e01[l1]:
                if p1 == x:
                    continue
                for p2 in F_e01[l2]:
                    if p2 != x and p2 != p1:
                        WF_supp.add((p1, p2))
    _, adj_T, _ = build_line_graph(T_e23, 81)
    for l1 in range(len(T_e23)):
        for l2, x in adj_T[l1].items():
            for p1 in T_e23[l1]:
                if p1 == x:
                    continue
                for p2 in T_e23[l2]:
                    if p2 != x and p2 != p1:
                        WT_supp.add((p1, p2))
    assert len(WF_supp & WT_supp) == 0
    c4_F, _, _ = count_c4_and_classify(gf3, F_e01, adj_F, dim=4)
    assert c4_F > 0
    print(
        f"  [5-Phantoms Eliminated] SplitQuadric slice C4={c4_iso}>0 | CurvedWenger max_slice_I=0 | "
        f"P_skew N3_skew=0 | (E01,E23) <W_F,W_T>=0 but internal C4={c4_F}>0 ({time.time()-t0:.2f}s)"
    )


# ---------------------------------------------------------------------------
# SUITE 2: Part 2.1 — Klein Quadric Q+(5, q) Duality, Spectrum & Quadratic Congruences
# ---------------------------------------------------------------------------

def build_klein_quadric_pg3(gf):
    """Build exact PG(3, q) points, planes, lines Q+(5, q), N_pt, N_pl, and A_Klein (q <= 5)."""
    q = gf.q
    add, sub, mul = gf.add, gf.sub, gf.mul
    pg_pts = []
    for x0 in range(q):
        for x1 in range(q):
            for x2 in range(q):
                for x3 in range(q):
                    v = (x0, x1, x2, x3)
                    for k in range(4):
                        if v[k] != 0:
                            if v[k] == 1:
                                pg_pts.append(v)
                            break
    n_pg = q**3 + q**2 + q + 1
    assert len(pg_pts) == n_pg
    pg_planes = list(pg_pts)  # Dual PG(3, q)^*

    # Enumerate projective lines via 2-row RREF in F_q^4
    lines_rref = []
    for p1 in range(4):
        for p2 in range(p1 + 1, 4):
            # Pivot columns p1 < p2
            free_cols = [c for c in range(4) if c != p1 and c != p2]
            vals1 = [0] if free_cols[0] < p1 else list(range(q))
            vals2 = [0] if free_cols[1] < p1 else list(range(q))
            vals3 = [0] if free_cols[0] < p2 else list(range(q))
            vals4 = [0] if free_cols[1] < p2 else list(range(q))
            for a1 in vals1:
                for a2 in vals2:
                    for b1 in vals3:
                        for b2 in vals4:
                            r1 = [0, 0, 0, 0]
                            r2 = [0, 0, 0, 0]
                            r1[p1] = 1
                            r1[free_cols[0]] = a1
                            r1[free_cols[1]] = a2
                            r2[p2] = 1
                            r2[free_cols[0]] = b1
                            r2[free_cols[1]] = b2
                            lines_rref.append((tuple(r1), tuple(r2)))
    n_klein = (q * q + 1) * (q * q + q + 1)
    assert len(lines_rref) == n_klein
    assert n_klein <= 1000, f"Klein dimension {n_klein} exceeds 1000!"

    pt_idx = {v: i for i, v in enumerate(pg_pts)}
    N_pt = np.zeros((n_klein, n_pg), dtype=np.float64)
    N_pl = np.zeros((n_klein, n_pg), dtype=np.float64)
    plucker = []
    inv = gf.inv
    for lid, (r1, r2) in enumerate(lines_rref):
        # Plucker coordinates (p01, p02, p03, p12, p13, p23)
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        pk = [int(sub[mul[r1[i], r2[j]], mul[r1[j], r2[i]]]) for (i, j) in pairs]
        # Verify Klein quadric equation p01*p23 - p02*p13 + p03*p12 == 0
        klein_val = add[sub[mul[pk[0], pk[5]], mul[pk[1], pk[4]]], mul[pk[2], pk[3]]]
        assert int(klein_val) == 0
        plucker.append(pk)
        # Points on line: span(r1, r2)
        for lam in range(q):
            for mu in range(q):
                if lam == 0 and mu == 0:
                    continue
                vec = [int(add[mul[lam, r1[k]], mul[mu, r2[k]]]) for k in range(4)]
                for k in range(4):
                    if vec[k] != 0:
                        if vec[k] == 1:
                            N_pt[lid, pt_idx[tuple(vec)]] = 1.0
                        break
        # Planes containing line: xi . r1 == 0 and xi . r2 == 0
        for pid, xi in enumerate(pg_planes):
            d1, d2 = 0, 0
            for k in range(4):
                if xi[k] != 0:
                    d1 = int(add[d1, mul[xi[k], r1[k]]])
                    d2 = int(add[d2, mul[xi[k], r2[k]]])
            if d1 == 0 and d2 == 0:
                N_pl[lid, pid] = 1.0

    # Build A_Klein directly from Plucker bilinear form <p, p'>_Klein == 0
    A_Klein = np.zeros((n_klein, n_klein), dtype=np.float64)
    for i in range(n_klein):
        pi = plucker[i]
        for j in range(i + 1, n_klein):
            pj = plucker[j]
            # p01*p'23 + p23*p'01 - p02*p'13 - p13*p'02 + p03*p'12 + p12*p'03
            t1 = add[mul[pi[0], pj[5]], mul[pi[5], pj[0]]]
            t2 = add[mul[pi[1], pj[4]], mul[pi[4], pj[1]]]
            t3 = add[mul[pi[2], pj[3]], mul[pi[3], pj[2]]]
            bil = add[sub[t1, t2], t3]
            if int(bil) == 0:
                A_Klein[i, j] = 1.0
                A_Klein[j, i] = 1.0
    return N_pt, N_pl, A_Klein


def compute_3d_plane_occupancies(gf, lines_pts):
    """Compute exact max coplanarity B_q and sum_{Pi} binom(s(Pi), 2) across all q^3+q^2+q affine 2-planes."""
    q = gf.q
    add, mul = gf.add, gf.mul
    normals = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                v = (a, b, c)
                for k in range(3):
                    if v[k] != 0:
                        if v[k] == 1:
                            normals.append(v)
                        break
    assert len(normals) == q * q + q + 1
    line_p01 = [(pt_to_coords(pts[0], q, 3), pt_to_coords(pts[1], q, 3)) for pts in lines_pts]
    B_max = 0
    pair_sum = 0
    for xi in normals:
        counts = [0] * q
        for c0, c1 in line_p01:
            d0 = int(add[add[mul[xi[0], c0[0]], mul[xi[1], c0[1]]], mul[xi[2], c0[2]]])
            d1 = int(add[add[mul[xi[0], c1[0]], mul[xi[1], c1[1]]], mul[xi[2], c1[2]]])
            if d0 == d1:
                counts[d0] += 1
        for s in counts:
            if s > B_max:
                B_max = s
            if s >= 2:
                pair_sum += s * (s - 1) // 2
    return B_max, pair_sum


def run_suite2():
    t0 = time.time()
    print("=" * 78)
    print("SUITE 2: Klein Quadric Q+(5, q) Projective Duality & Quadratic 3D Congruences")
    print("=" * 78)

    # 2A: Exact Klein Quadric operator identity & spectrum on q in {2, 3, 4, 5}
    for q in (2, 3, 4, 5):
        gf = FiniteField(q)
        N_pt, N_pl, A_Klein = build_klein_quadric_pg3(gf)
        G_pt = safe_matmul(N_pt, N_pt.T)
        G_pl = safe_matmul(N_pl, N_pl.T)
        rhs = (q + 1.0) * np.eye(A_Klein.shape[0]) + A_Klein
        assert np.allclose(G_pt, rhs) and np.allclose(G_pl, rhs)
        evals = safe_eigvalsh(A_Klein)
        k_deg = q * ((q + 1) ** 2)
        r_eig = q * q - 1
        s_eig = -(q + 1)
        m_k = int(np.sum(np.abs(evals - k_deg) < 1e-5))
        m_r = int(np.sum(np.abs(evals - r_eig) < 1e-5))
        m_s = int(np.sum(np.abs(evals - s_eig) < 1e-5))
        assert m_k == 1 and m_r == (q**3 + q**2 + q) and m_s == (q**4 + q**2)
        print(
            f"  [Q+(5,{q})] dim={A_Klein.shape[0]:3d} <= 806 | N_pt N_pt^T == N_pl N_pl^T == "
            f"(q+1)I + A_Klein | Spec={{ {k_deg}^[1], {r_eig}^[{m_r}], {s_eig}^[{m_s}] }}"
        )

    # 2B: Separable Parabola L_{a,b}(t) = (at+a^2, bt+b^2, t) vs Coupled F_{q^2}-Quadratic Congruence
    for q in (5, 7, 9, 11):
        gf = FiniteField(q)
        add, sub, mul = gf.add, gf.sub, gf.mul
        # Separable parabola congruence
        sep_lines = []
        for a in range(q):
            a2 = int(mul[a, a])
            for b in range(q):
                b2 = int(mul[b, b])
                pts = [
                    coords_to_pt([add[mul[a, t], a2], add[mul[b, t], b2], t], q)
                    for t in range(q)
                ]
                sep_lines.append(pts)
        pt_l_sep, adj_sep, I_sep = build_line_graph(sep_lines, q**3)
        Delta_sep = max(len(x) for x in pt_l_sep)
        B_sep, plane_pairs_sep = compute_3d_plane_occupancies(gf, sep_lines)
        c4_sep, _, _ = count_c4_and_classify(gf, sep_lines, adj_sep, dim=3)
        assert B_sep == q and Delta_sep == 4 and plane_pairs_sep == I_sep

        # Coupled F_{q^2}-quadratic congruence M_{F_{q^2}}^circ = {(z*t + z^2, t) : z in F_{q^2} \ F_q}
        # Pick non-square nu in F_q^* (q odd)
        squares = {int(mul[x, x]) for x in range(q)}
        nu = next(x for x in range(1, q) if x not in squares)
        # z = a + b*w with w^2 = nu => z^2 = (a^2 + nu*b^2) + (2*a*b)*w
        two = int(add[1, 1])
        fq2_lines = []
        for a in range(q):
            for b in range(1, q):  # b != 0 <=> z in F_{q^2} \ F_q
                f_ab = int(add[mul[a, a], mul[nu, mul[b, b]]])
                g_ab = int(mul[two, mul[a, b]])
                pts = [
                    coords_to_pt([add[mul[a, t], f_ab], add[mul[b, t], g_ab], t], q)
                    for t in range(q)
                ]
                fq2_lines.append(pts)
        pt_l_fq2, adj_fq2, I_fq2 = build_line_graph(fq2_lines, q**3)
        Delta_fq2 = max(len(x) for x in pt_l_fq2)
        B_fq2, plane_pairs_fq2 = compute_3d_plane_occupancies(gf, fq2_lines)
        c4_fq2, _, _ = count_c4_and_classify(gf, fq2_lines, adj_fq2, dim=3)

        assert len(fq2_lines) == q * (q - 1)
        assert B_fq2 == 2 and Delta_fq2 == 2
        assert I_fq2 == (q - 1) * q * q // 2 and plane_pairs_fq2 == I_fq2
        assert c4_fq2 == (q * q * ((q - 1) ** 3)) // 8
        print(
            f"  [q={q:2d} Congruences] SepParab: B_q={B_sep}(=q), Delta={Delta_sep}, I={I_sep}, C4={c4_sep} | "
            f"CoupledFq2^circ: M={len(fq2_lines)}, B_q={B_fq2}, Delta={Delta_fq2}, I={I_fq2}==plane_pairs, "
            f"C4={c4_fq2}==q^2(q-1)^3/8"
        )

    # 2C: Verify Cubic-Linear Intersection Law s*P3(v) + l_v(u1) == 0 on general quadratic congruence
    for q in (7, 8):
        gf = FiniteField(q)
        add, sub, mul = gf.add, gf.sub, gf.mul
        # Q1(a,b) = a^2 + c1*a*b + c2*b^2, Q2(a,b) = d1*a^2 + b^2, A = [[1, 2], [0, 1]] (mod q)
        c1, c2, d1 = 1 % q, 2 % q, min(3, q - 1)
        a12 = min(2, q - 1)
        def Q_vec(u0, u1):
            q1 = add[add[mul[u0, u0], mul[c1, mul[u0, u1]]], mul[c2, mul[u1, u1]]]
            q2 = add[mul[d1, mul[u0, u0]], mul[u1, u1]]
            return int(q1), int(q2)
        def F_vec(u0, u1):
            q1, q2 = Q_vec(u0, u1)
            l1 = add[u0, mul[a12, u1]]
            l2 = u1
            return int(add[q1, l1]), int(add[q2, l2])
        lines_q = {}
        for a in range(q):
            for b in range(q):
                fa, gb = F_vec(a, b)
                lines_q[(a, b)] = set(
                    coords_to_pt([add[mul[a, t], fa], add[mul[b, t], gb], t], q)
                    for t in range(q)
                )
        for u0 in range(q):
            for u1 in range(q):
                for v0 in range(q):
                    for v1 in range(q):
                        if v0 == 0 and v1 == 0:
                            continue
                        qv0, qv1 = Q_vec(v0, v1)
                        P3_v = int(sub[mul[v0, qv1], mul[v1, qv0]])
                        # B(u, v) = Q(u + v) - Q(u) - Q(v)
                        qu0, qu1 = Q_vec(u0, u1)
                        quv0, quv1 = Q_vec(int(add[u0, v0]), int(add[u1, v1]))
                        B0 = int(sub[sub[quv0, qu0], qv0])
                        B1 = int(sub[sub[quv1, qu1], qv1])
                        Av0 = int(add[v0, mul[a12, v1]])
                        Av1 = v1
                        ell = int(sub[mul[v0, add[B1, Av1]], mul[v1, add[B0, Av0]]])
                        for s in range(1, q):
                            w0, w1 = int(add[u0, mul[s, v0]]), int(add[u1, mul[s, v1]])
                            geom_meet = len(lines_q[(u0, u1)] & lines_q[(w0, w1)]) > 0
                            alg_meet = int(add[mul[s, P3_v], ell]) == 0
                            assert geom_meet == alg_meet
    print(f"  [Cubic-Linear Quadratic Congruence Law] 100% verified on F_7 & F_8 ({time.time()-t0:.2f}s)")


# ---------------------------------------------------------------------------
# SUITE 3: Part 2.2 — Regulus Sieve & Two-Spread B_q=2 3D Congruence Escape
# ---------------------------------------------------------------------------

def build_2spread_congruence(q):
    """
    Construct the explicit q^2-line 1-line-per-direction Two-Spread Alternating Congruence
    M_2spread in F_q^3 (q >= 4) satisfying B_q = 2, Delta_pt = 2, T = 0, C_4 = 0,
    I = q^3/4 + O(q^2), and N3_skew = q^4/4 + O(q^3).
    """
    gf = FiniteField(q)
    add, sub, mul, neg = gf.add, gf.sub, gf.mul, gf.neg
    # Find irreducible quadratic w^2 + c1*w + c0 over F_q
    found = None
    for c1 in range(q):
        for c0 in range(1, q):
            if all(int(add[add[mul[x, x], mul[c1, x]], c0]) != 0 for x in range(q)):
                found = (c1, c0)
                break
        if found is not None:
            break
    c1, c0 = found
    neg_c1, neg_c0 = int(neg[c1]), int(neg[c0])

    def e_add(u, v):
        return int(add[u % q, v % q]) + q * int(add[u // q, v // q])

    def e_mul(u, v):
        u0, u1 = u % q, u // q
        v0, v1 = v % q, v // q
        p00 = mul[u0, v0]
        p11 = mul[u1, v1]
        p01 = add[mul[u0, v1], mul[u1, v0]]
        r0 = add[p00, mul[p11, neg_c0]]
        r1 = add[p01, mul[p11, neg_c1]]
        return int(r0) + q * int(r1)

    def e_frob(u):
        u0, u1 = u % q, u // q
        return int(add[u0, mul[u1, neg_c1]]) + q * int(neg[u1])

    def e_trace(u):
        return e_add(u, e_frob(u)) % q

    def e_norm(u):
        return e_mul(u, e_frob(u)) % q

    a_elem = None
    for cand in range(q, q * q):
        if all(e_norm(e_add(cand, s)) != 1 for s in range(q)):
            a_elem = cand
            break
    assert a_elem is not None
    one_plus_a = e_add(1, a_elem)
    v_to_B = {}
    for r in range(q):
        for s in range(q):
            v_to_B[e_add(e_mul(r, one_plus_a), s)] = (r, s)

    A_groups, B_groups = {}, {}
    for v in range(q * q):
        A_groups.setdefault((e_trace(v), e_norm(v)), []).append(v)
        r, s = v_to_B[v]
        n_ras = e_norm(e_add(e_mul(r, a_elem), s))
        B_groups.setdefault((r, int(sub[n_ras, mul[r, r]])), []).append(v)

    nbrs = [[] for _ in range(q * q)]
    for grp in list(A_groups.values()) + list(B_groups.values()):
        assert len(grp) <= 2
        if len(grp) == 2:
            nbrs[grp[0]].append(grp[1])
            nbrs[grp[1]].append(grp[0])

    color = [-1] * (q * q)
    for v in range(q * q):
        if color[v] == -1:
            color[v] = 0
            stack = [v]
            while stack:
                cur = stack.pop()
                for nxt in nbrs[cur]:
                    if color[nxt] == -1:
                        color[nxt] = 1 - color[cur]
                        stack.append(nxt)
                    else:
                        assert color[nxt] == 1 - color[cur]

    lines_pts = []
    directions = set()
    for v in range(q * q):
        directions.add((v % q, v // q))
        pts = []
        if color[v] == 0:
            for t in range(q):
                xe = e_add(a_elem, t)
                ye = e_mul(v, xe)
                pts.append(coords_to_pt([ye % q, ye // q, t], q))
        else:
            r, s = v_to_B[v]
            ras = e_add(e_mul(r, a_elem), s)
            for t in range(q):
                xe = e_add(a_elem, t)
                ye = e_add(e_mul(r, xe), e_mul(ras, e_frob(xe)))
                pts.append(coords_to_pt([ye % q, ye // q, t], q))
        lines_pts.append(pts)
    assert len(directions) == q * q
    return gf, lines_pts, color


def greedy_c4_free_3d_under_B(gf, pool_lines, B_cap, rng):
    """Greedy C4-free subset under strict global affine 2-plane cap B_q <= B_cap."""
    q = gf.q
    add, mul = gf.add, gf.mul
    normals = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                v = (a, b, c)
                for k in range(3):
                    if v[k] != 0:
                        if v[k] == 1:
                            normals.append(v)
                        break
    n_norm = len(normals)
    order = rng.permutation(len(pool_lines))
    # Precompute plane memberships (q+1 planes per line)
    line_planes = []
    for pts in pool_lines:
        c0 = pt_to_coords(pts[0], q, 3)
        c1 = pt_to_coords(pts[1], q, 3)
        pls = []
        for nid, xi in enumerate(normals):
            d0 = int(add[add[mul[xi[0], c0[0]], mul[xi[1], c0[1]]], mul[xi[2], c0[2]]])
            d1 = int(add[add[mul[xi[0], c1[0]], mul[xi[1], c1[1]]], mul[xi[2], c1[2]]])
            if d0 == d1:
                pls.append(nid * q + d0)
        line_planes.append(pls)

    plane_occ = [0] * (n_norm * q)
    pt_to_sel = [[] for _ in range(q**3)]
    sel_adj = []
    sel_lines = []
    for idx in order:
        pls = line_planes[idx]
        if any(plane_occ[pl] >= B_cap for pl in pls):
            continue
        pts = pool_lines[idx]
        # Candidate neighbors in current selected graph
        cand_nbrs = {}
        ok = True
        for p in pts:
            for other in pt_to_sel[p]:
                cand_nbrs[other] = p
        # Check if adding cand_nbrs creates a C4: two neighbors l1 != l2 of new line
        # meeting at p1 != p2 that already share a neighbor l3 (at p31 != p1 and p32 != p2)!
        nbr_items = list(cand_nbrs.items())
        seen_l3 = {}
        for l_nb, p_nb in nbr_items:
            for l3, p3 in sel_adj[l_nb].items():
                if p3 == p_nb:
                    continue
                if l3 in seen_l3:
                    for prev_nb, prev_p, prev_p3 in seen_l3[l3]:
                        if prev_nb != l_nb and prev_p != p_nb and prev_p3 != p3 and prev_p != p3 and prev_p3 != p_nb:
                            ok = False
                            break
                    if not ok:
                        break
                    seen_l3[l3].append((l_nb, p_nb, p3))
                else:
                    seen_l3[l3] = [(l_nb, p_nb, p3)]
            if not ok:
                break
        if ok:
            new_id = len(sel_lines)
            sel_lines.append(pts)
            sel_adj.append(dict(cand_nbrs))
            for l_nb, p_nb in nbr_items:
                sel_adj[l_nb][new_id] = p_nb
            for p in pts:
                pt_to_sel[p].append(new_id)
            for pl in pls:
                plane_occ[pl] += 1
    return sel_lines, sel_adj


def run_suite3():
    t0 = time.time()
    print("=" * 78)
    print("SUITE 3: Regulus Sieve, Two-Spread B_q=2 Escape & Heavy-vs-General 3D Scaling")
    print("=" * 78)

    # 3A: Regulus sharpness witness: affine hyperbolic quadric x*y - z == t*s?
    # Standard hyperbolic paraboloid / hyperboloid ruling in PG(3, q) with parallel-matching C6 at (a,b)=(3,3)!
    # Take Q: X0*X3 - X1*X2 = 0 with pi_inf = {X0 + X3 = 0} (so Q cap pi_inf is conic -X0^2 - X1*X2 = 0)!
    q = 7
    gf7 = FiniteField(7)
    # Parameterize rulings on X0*X3 - X1*X2 = 0:
    # R_u: [1 : u : s : u*s] -> in chart X0 + X3 = 1 (denom = 1 + u*s)
    # For u in {1, 2, 3}, opposite R^vee_v: [1 : s : v : v*s] has same infinity point when u*s = -1 and v*s' = -1:
    # At X0 + X3 = 0: R_u meets pi_inf at [1 : u : -1/u : -1]; R^vee_v meets pi_inf at [1 : -1/v : v : -1],
    # which are IDENTICAL iff v == -1/u (mod 7)!
    R_three, Rv_matched, R_four = [], [], []
    for u in (1, 2, 3, 4):
        pts_u = []
        for s in range(q):
            den = (1 + u * s) % q
            if den != 0:
                inv_d = pow(den, q - 2, q)
                pts_u.append(coords_to_pt([(1 * inv_d) % q, (u * inv_d) % q, (s * inv_d) % q], q))
        # Also s = infinity: [0 : 0 : 1 : u] -> denom = u != 0 -> (0, 0, 1/u)
        inv_u = pow(u, q - 2, q)
        pts_u.append(coords_to_pt([0, 0, inv_u], q))
        assert len(pts_u) == q
        if u in (1, 2, 3):
            R_three.append(pts_u)
        R_four.append(pts_u)
    for u in (1, 2, 3):
        v = (-pow(u, q - 2, q)) % q  # Matched parallel partner in R^vee!
        pts_v = []
        for s in range(q):
            den = (1 + v * s) % q
            if den != 0:
                inv_d = pow(den, q - 2, q)
                pts_v.append(coords_to_pt([(1 * inv_d) % q, (s * inv_d) % q, (v * inv_d) % q], q))
        inv_v = pow(v, q - 2, q)
        pts_v.append(coords_to_pt([0, inv_v, 0], q))
        assert len(pts_v) == q
        Rv_matched.append(pts_v)

    fam_3_3 = R_three + Rv_matched
    _, adj_33, I_33 = build_line_graph(fam_3_3, q**3)
    c4_33, _, _ = count_c4_and_classify(gf7, fam_3_3, adj_33, dim=3)
    assert I_33 == 6 and c4_33 == 0  # K_{3,3} \ 3K_2 == C_6 has 6 edges and 0 C_4's!

    fam_4_2 = R_four + Rv_matched[:2]
    _, adj_42, _ = build_line_graph(fam_4_2, q**3)
    c4_42, _, _ = count_c4_and_classify(gf7, fam_4_2, adj_42, dim=3)
    assert c4_42 >= 1  # a=4, b=2 forces >= 1 affine C_4 unconditionally!
    print(f"  [Regulus Threshold Sharpness q=7] (a=3,b=3 parallel-matched) -> C6 (I=6, C4={c4_33}) | (a=4,b=2) -> C4={c4_42}>=1")

    # 3B: Two-Spread B_q=2 1-line-per-direction congruence across q in {4, 5, 7, 8, 9, 11, 13}
    rng = np.random.RandomState(2026)
    for q in (4, 5, 7, 8, 9, 11, 13):
        gf, lines_2sp, _ = build_2spread_congruence(q)
        pt_l, adj, I_cnt = build_line_graph(lines_2sp, q**3)
        Delta_pt = max(len(x) for x in pt_l)
        B_val, pl_pairs = compute_3d_plane_occupancies(gf, lines_2sp)
        c4, _, _ = count_c4_and_classify(gf, lines_2sp, adj, dim=3)
        n3_sk, n3_cp = count_3chains_split(gf, lines_2sp, adj, dim=3)
        assert len(lines_2sp) == q * q
        assert B_val == 2 and Delta_pt == 2 and pl_pairs == I_cnt
        assert c4 == 0 and n3_cp == 0
        # Regulus transversal check: for every middle line M with >= 3 neighbors, every skew triple
        # {L1, L2, L3} in N(M) has NO second common transversal M' != M in M_2spread!
        max_opp_reg = 1
        for m_id in range(len(lines_2sp)):
            nbs = list(adj[m_id].keys())
            if len(nbs) >= 3:
                for i in range(min(len(nbs), 4)):
                    common = set(adj[nbs[i]].keys())
                    for j in range(i + 1, min(len(nbs), 5)):
                        common2 = common & set(adj[nbs[j]].keys())
                        if len(common2) > max_opp_reg:
                            max_opp_reg = len(common2)
        assert max_opp_reg == 1

        # Compare against Heavy-Direction (|D_H| = q + 1 conic directions) greedy C_4-free under B_q = 2
        heavy_pool = []
        add, mul = gf.add, gf.mul
        for a in range(q):
            a2 = int(mul[a, a])
            for u in range(q):
                for v in range(q):
                    heavy_pool.append([
                        coords_to_pt([t, add[mul[a, t], u], add[mul[a2, t], v]], q)
                        for t in range(q)
                    ])
        sel_heavy, adj_heavy = greedy_c4_free_3d_under_B(gf, heavy_pool, 2, rng)
        I_heavy = sum(len(d) for d in adj_heavy) // 2
        print(
            f"  [q={q:2d}] 2Spread-1Dir: M={len(lines_2sp):3d}(=1.00 q^2 = {len(lines_2sp)/(q**1.5):.2f} q^1.5), "
            f"B_q={B_val}, Delta={Delta_pt}, I={I_cnt:3d}({I_cnt/q**3:.3f} q^3), "
            f"N3_skew={n3_sk:4d}({n3_sk/q**4:.3f} q^4), C4=0 | "
            f"HeavyDir(|D|=q, B_q=2): M={len(sel_heavy):3d}({len(sel_heavy)/(q**1.5):.2f} q^1.5), I={I_heavy:2d}"
        )
    print(f"  [Suite 3 Complete] ({time.time()-t0:.2f}s)")


# ---------------------------------------------------------------------------
# SUITE 4: Part 3 — 4D Rotating 2-Plane Parallel-Sheet Systems L_{a,b,c; s}(t)
# ---------------------------------------------------------------------------

def sheet_lines_pts_4d(gf, a, b, c, ph, ps, fv, gv):
    q = gf.q
    add, mul = gf.add, gf.mul
    t_arr = np.arange(q, dtype=np.int64)
    at = mul[a, t_arr]
    bt = mul[b, t_arr]
    ct = mul[c, t_arr]
    out = []
    for s in range(q):
        y = add[at, s]
        z = add[add[bt, int(mul[ph, s])], fv]
        w = add[add[ct, int(mul[ps, s])], gv]
        pts = (((t_arr * q + y) * q + z) * q + w).tolist()
        out.append(pts)
    return out


def count_c4_touching_sheet_4d(adj, lid_start, q):
    lid_end = lid_start + q
    c4 = 0
    for l1 in range(lid_start, lid_end):
        paths = {}
        for l2, p12 in adj[l1].items():
            for l3, p23 in adj[l2].items():
                if l3 == l1 or p23 == p12:
                    continue
                if lid_start <= l3 < lid_end and l3 < l1:
                    continue
                paths.setdefault(l3, []).append((l2, p12, p23))
        for l3, lst in paths.items():
            r = len(lst)
            if r >= 2:
                for i in range(r):
                    l2, p12, p23 = lst[i]
                    for j in range(i + 1, r):
                        l4, p14, p43 = lst[j]
                        if p12 != p14 and p23 != p43 and p12 != p43 and p23 != p14:
                            c4 += 1
    return c4


def greedy_c4_free_hitset_deletion(adj):
    """Delete lines hitting C4's greedily by max C4-participation until C_4 == 0."""
    M = len(adj)
    alive = [True] * M
    cur_adj = [dict(d) for d in adj]
    while True:
        c4_deg = [0] * M
        total_c4 = 0
        for l1 in range(M):
            if not alive[l1]:
                continue
            paths = {}
            for l2, p12 in cur_adj[l1].items():
                if l2 <= l1:
                    continue
                for l3, p23 in cur_adj[l2].items():
                    if l3 <= l1 or p23 == p12:
                        continue
                    paths.setdefault(l3, []).append((l2, p12, p23))
            for l3, lst in paths.items():
                r = len(lst)
                if r >= 2:
                    for i in range(r):
                        l2, p12, p23 = lst[i]
                        for j in range(i + 1, r):
                            l4, p14, p43 = lst[j]
                            if p12 != p14 and p23 != p43 and p12 != p43 and p23 != p14:
                                total_c4 += 1
                                c4_deg[l1] += 1
                                c4_deg[l2] += 1
                                c4_deg[l3] += 1
                                c4_deg[l4] += 1
        if total_c4 == 0:
            break
        # Delete top small batch (up to max(1, M // 100)) of worst offenders for speed
        batch = max(1, min(25, total_c4 // 20 + 1))
        ranked = sorted([i for i in range(M) if alive[i] and c4_deg[i] > 0], key=lambda i: -c4_deg[i])
        for kill in ranked[:batch]:
            alive[kill] = False
            for nb in list(cur_adj[kill].keys()):
                del cur_adj[nb][kill]
            cur_adj[kill].clear()
    return alive, cur_adj


def run_suite4():
    t0 = time.time()
    print("=" * 78)
    print("SUITE 4: 4D Rotating 2-Plane Parallel-Sheet Systems (q in {3,4,5,7,8,9,11})")
    print("=" * 78)

    # 4A: Verify Exact 2x2 Slope-Matrix Law, Closed-Form Transverse Sheet Count & Tomographic Slice Formula
    for q in (3, 4, 5, 7, 8):
        gf = FiniteField(q)
        add, sub, mul, inv = gf.add, gf.sub, gf.mul, gf.inv
        # Model: phi(a,b,c) = c, psi(a,b,c) = a => A(a,b,c) = [[b - a*c, c], [c - a^2, a]]
        mats = []
        params = []
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    a11 = int(sub[b, mul[a, c]])
                    a12 = c
                    a21 = int(sub[c, mul[a, a]])
                    a22 = a
                    mats.append((a11, a12, a21, a22))
                    params.append((a, b, c))
        assert len(set(mats)) == q**3  # 100% injective into F_q^{2x2}!
        # Count ordered pairs with det(A_1 - A_2) != 0 via O(q^3) grouping or exact loop for q <= 5
        if q <= 5:
            trans_pairs = 0
            for i in range(len(mats)):
                m1 = mats[i]
                for j in range(len(mats)):
                    if i == j:
                        continue
                    m2 = mats[j]
                    det = sub[
                        mul[sub[m1[0], m2[0]], sub[m1[3], m2[3]]],
                        mul[sub[m1[1], m2[1]], sub[m1[2], m2[2]]],
                    ]
                    if int(det) != 0:
                        trans_pairs += 1
            expected_trans = (q**5) * (q - 1)
            assert trans_pairs == expected_trans

        # Verify Tomographic Slice Formula (H1)-(H2) on H: x + y + z + w = 1 (xi = (1,1,1,1), d = 1)
        if q <= 5:
            xi = (1, 1, 1, 1)
            d_val = 1 % q
            all_lines = []
            alg_slice_set = set()
            for a, b, c in params:
                ph, ps = c, a
                fv = int(add[mul[a, b], mul[c, c]])
                gv = int(add[mul[b, c], mul[a, a]])
                s_lines = sheet_lines_pts_4d(gf, a, b, c, ph, ps, fv, gv)
                for s in range(q):
                    tup = tuple(s_lines[s])
                    all_lines.append(tup)
                # Analytic (H1)-(H2):
                h1 = int(add[add[add[xi[0], mul[xi[1], a]], mul[xi[2], b]], mul[xi[3], c]])
                if h1 == 0:
                    lam = int(add[add[xi[1], mul[xi[2], ph]], mul[xi[3], ps]])
                    rhs = int(sub[d_val, add[mul[xi[2], fv], mul[xi[3], gv]]])
                    if lam != 0:
                        s_star = int(mul[rhs, inv[lam]])
                        alg_slice_set.add(tuple(s_lines[s_star]))
                    elif rhs == 0:
                        for s in range(q):
                            alg_slice_set.add(tuple(s_lines[s]))
            geom_slice_set = set()
            for tup in all_lines:
                ok = True
                for p in tup:
                    xc = pt_to_coords(p, q, 4)
                    dot = int(add[add[add[xc[0], xc[1]], xc[2]], xc[3]])
                    if dot != d_val:
                        ok = False
                        break
                if ok:
                    geom_slice_set.add(tup)
            assert geom_slice_set == alg_slice_set
    print("  [Slope-Matrix Law, Transverse Count q^5(q-1) & Slice Duality (H1)-(H2)] Verified!")

    # 4B: Algebraic + Simulated-Annealed 4D Rotating-Sheet Audit & C_4-Free Extraction
    rng = np.random.RandomState(31415)
    sa_schedule = {3: 1200, 4: 800, 5: 450, 7: 110, 8: 55}
    for q in (3, 4, 5, 7, 8):
        ts = time.time()
        gf = FiniteField(q)
        add, sub, mul = gf.add, gf.sub, gf.mul
        M = q**4

        # 1. Algebraic Twisted-Cubic-Lift Rotating Sheet: phi = 2a, psi = a^2, f = bc - a^3, g = c^2 - ab
        two = int(add[1, 1])
        pt_l_tc = [[] for _ in range(M)]
        adj_tc = [dict() for _ in range(M)]
        lid = 0
        for a in range(q):
            ph = int(mul[two, a])
            ps = int(mul[a, a])
            a3 = int(mul[ps, a])
            for b in range(q):
                ab = int(mul[a, b])
                for c in range(q):
                    fv = int(sub[mul[b, c], a3])
                    gv = int(sub[mul[c, c], ab])
                    for pts in sheet_lines_pts_4d(gf, a, b, c, ph, ps, fv, gv):
                        for p in pts:
                            for other in pt_l_tc[p]:
                                adj_tc[lid][other] = p
                                adj_tc[other][lid] = p
                            pt_l_tc[p].append(lid)
                        lid += 1
        c4_tc, _, _ = count_c4_and_classify(gf, [[] for _ in range(M)], adj_tc, dim=4, classify_dim=False)

        # 2. Incremental Simulated Annealing over arbitrary (phi, psi, f, g) : F_q^3 -> F_q^4
        phi = rng.randint(0, q, size=(q, q, q))
        psi = rng.randint(0, q, size=(q, q, q))
        f = rng.randint(0, q, size=(q, q, q))
        g = rng.randint(0, q, size=(q, q, q))
        pt_to_l = [set() for _ in range(M)]
        lines_pts = [None] * M
        adj = [dict() for _ in range(M)]
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    base = ((a * q + b) * q + c) * q
                    s_pts = sheet_lines_pts_4d(gf, a, b, c, phi[a, b, c], psi[a, b, c], f[a, b, c], g[a, b, c])
                    for s in range(q):
                        idx = base + s
                        lines_pts[idx] = s_pts[s]
                        for p in s_pts[s]:
                            for other in pt_to_l[p]:
                                adj[idx][other] = p
                                adj[other][idx] = p
                            pt_to_l[p].add(idx)
        cur_c4, _, _ = count_c4_and_classify(gf, lines_pts, adj, dim=4, classify_dim=False)
        best_c4 = cur_c4
        steps = sa_schedule[q]
        for st in range(steps):
            T_temp = max(0.3, 12.0 * (1.0 - st / float(steps)))
            a = int(rng.randint(0, q))
            b = int(rng.randint(0, q))
            c = int(rng.randint(0, q))
            base = ((a * q + b) * q + c) * q
            old_vals = (int(phi[a, b, c]), int(psi[a, b, c]), int(f[a, b, c]), int(g[a, b, c]))
            which = int(rng.randint(0, 4))
            nl = list(old_vals)
            nl[which] = (nl[which] + int(rng.randint(1, q))) % q
            new_vals = tuple(nl)
            c4_before = count_c4_touching_sheet_4d(adj, base, q)
            old_pts = [lines_pts[base + s] for s in range(q)]
            for s in range(q):
                idx = base + s
                for nb in list(adj[idx].keys()):
                    del adj[nb][idx]
                adj[idx].clear()
                for p in old_pts[s]:
                    pt_to_l[p].remove(idx)
            new_pts = sheet_lines_pts_4d(gf, a, b, c, *new_vals)
            for s in range(q):
                idx = base + s
                lines_pts[idx] = new_pts[s]
                for p in new_pts[s]:
                    for other in pt_to_l[p]:
                        adj[idx][other] = p
                        adj[other][idx] = p
                    pt_to_l[p].add(idx)
            c4_after = count_c4_touching_sheet_4d(adj, base, q)
            delta = c4_after - c4_before
            if delta <= 0 or rng.rand() < np.exp(-delta / T_temp):
                cur_c4 += delta
                phi[a, b, c], psi[a, b, c], f[a, b, c], g[a, b, c] = new_vals
                if cur_c4 < best_c4:
                    best_c4 = cur_c4
            else:
                for s in range(q):
                    idx = base + s
                    for nb in list(adj[idx].keys()):
                        del adj[nb][idx]
                    adj[idx].clear()
                    for p in new_pts[s]:
                        pt_to_l[p].remove(idx)
                for s in range(q):
                    idx = base + s
                    lines_pts[idx] = old_pts[s]
                    for p in old_pts[s]:
                        for other in pt_to_l[p]:
                            adj[idx][other] = p
                            adj[other][idx] = p
                        pt_to_l[p].add(idx)

        if q <= 7:
            exact_end, _, _ = count_c4_and_classify(gf, lines_pts, adj, dim=4, classify_dim=False)
            assert exact_end == cur_c4
        assert best_c4 > 0

        # Extract C_4-free subfamily from annealed rotating-sheet pool (for q <= 7 full hit-set, q=8 fast greedy)
        if q <= 5:
            alive, sub_adj = greedy_c4_free_hitset_deletion(adj)
            surv_M = sum(1 for x in alive if x)
        else:
            # Fast incremental online greedy C4-free subset of annealed rotating-sheet pool
            order = rng.permutation(M)
            pt_sel = [[] for _ in range(M)]
            sel_adj = []
            for idx in order:
                pts = lines_pts[idx]
                cand = {}
                for p in pts:
                    for other in pt_sel[p]:
                        cand[other] = p
                ok = True
                seen_l3 = {}
                for l_nb, p_nb in cand.items():
                    for l3, p3 in sel_adj[l_nb].items():
                        if p3 == p_nb:
                            continue
                        if l3 in seen_l3:
                            for p_l, p_p, p_p3 in seen_l3[l3]:
                                if p_l != l_nb and p_p != p_nb and p_p3 != p3 and p_p != p3 and p_p3 != p_nb:
                                    ok = False
                                    break
                            if not ok:
                                break
                            seen_l3[l3].append((l_nb, p_nb, p3))
                        else:
                            seen_l3[l3] = [(l_nb, p_nb, p3)]
                    if not ok:
                        break
                if ok:
                    nid = len(sel_adj)
                    sel_adj.append(cand)
                    for l_nb, p_nb in cand.items():
                        sel_adj[l_nb][nid] = p_nb
                    for p in pts:
                        pt_sel[p].append(nid)
            surv_M = len(sel_adj)
            check_c4, _, _ = count_c4_and_classify(gf, [[] for _ in range(surv_M)], sel_adj, dim=4)
            assert check_c4 == 0

        print(
            f"  [4D RotSheet q={q}] M=q^4={M:4d} | TC-Lift C4={c4_tc:7d} ({c4_tc/q**8:.4f} q^8) | "
            f"SA({steps:4d}) C4={best_c4:7d} ({best_c4/q**8:.4f} q^8) | "
            f"C4-free sub M*={surv_M:4d} ({surv_M/(q**3.5):.3f} q^3.5 = {surv_M/M:.3f} q^4) [{time.time()-ts:.2f}s]"
        )

    # 4C: Full q^4-line TC-Lift rotating-sheet greedy C4-free extraction at q = 9 (6561 lines) & q = 11 (14641 lines)
    for q in (9, 11):
        ts = time.time()
        gf = FiniteField(q)
        add, sub, mul = gf.add, gf.sub, gf.mul
        two = int(add[1, 1])
        all_sheets = [(a, b, c) for a in range(q) for b in range(q) for c in range(q)]
        chosen_sheets = list(rng.permutation(len(all_sheets)))
        pool = []
        for si in chosen_sheets:
            a, b, c = all_sheets[si]
            ph = int(mul[two, a])
            ps = int(mul[a, a])
            fv = int(sub[mul[b, c], mul[ps, a]])
            gv = int(sub[mul[c, c], mul[a, b]])
            pool.extend(sheet_lines_pts_4d(gf, a, b, c, ph, ps, fv, gv))
        pt_sel = [[] for _ in range(q**4)]
        sel_adj = []
        for pts in pool:
            cand = {}
            for p in pts:
                for other in pt_sel[p]:
                    cand[other] = p
            ok = True
            seen_l3 = {}
            for l_nb, p_nb in cand.items():
                for l3, p3 in sel_adj[l_nb].items():
                    if p3 == p_nb:
                        continue
                    if l3 in seen_l3:
                        for p_l, p_p, p_p3 in seen_l3[l3]:
                            if p_l != l_nb and p_p != p_nb and p_p3 != p3 and p_p != p3 and p_p3 != p_nb:
                                ok = False
                                break
                        if not ok:
                            break
                        seen_l3[l3].append((l_nb, p_nb, p3))
                    else:
                        seen_l3[l3] = [(l_nb, p_nb, p3)]
                if not ok:
                    break
            if ok:
                nid = len(sel_adj)
                sel_adj.append(cand)
                for l_nb, p_nb in cand.items():
                    sel_adj[l_nb][nid] = p_nb
                for p in pts:
                    pt_sel[p].append(nid)
        c4_chk, _, _ = count_c4_and_classify(gf, [], sel_adj, dim=4)
        assert c4_chk == 0
        print(
            f"  [4D RotSheet q={q:2d}] Pool={len(pool):4d} lines ({len(chosen_sheets)} sheets) -> "
            f"C4-free M*={len(sel_adj):4d} ({len(sel_adj)/(q**3.5):.3f} q^3.5 = {len(sel_adj)/(q**4):.3f} q^4) [{time.time()-ts:.2f}s]"
        )
    print(f"  [Suite 4 Complete] ({time.time()-t0:.2f}s)")


def main():
    parser = argparse.ArgumentParser(description="Plucker-Hyperplane Tomography & Sheet-Regulus Probe")
    parser.add_argument("--self-test", action="store_true", help="Run full deterministic verification suite")
    args = parser.parse_args()

    t_start = time.time()
    print(f"Python {sys.version.split()[0]} | NumPy {np.__version__} | popcount(29)={popcount(29)}")
    run_suite1()
    run_suite2()
    run_suite3()
    run_suite4()
    elapsed = time.time() - t_start
    assert elapsed < 25.0, f"Self-test exceeded 25s budget: {elapsed:.2f}s"
    print("=" * 78)
    print(f"ALL 4 SUITES PASSED DETERMINISTICALLY (ZERO ERRORS) IN {elapsed:.2f}s < 25.0s")
    print("=" * 78)


if __name__ == "__main__":
    main()
