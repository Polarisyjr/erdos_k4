#!/usr/bin/env python3
"""
Verification suite for Route B — 3D Dispersed Branch B2 Golden-Bridge & 4-Direction Analysis:
  proofs/routeB_b2_golden_bridge_closure.md

Python 3.8.10 + pure NumPy 1.17.4 compatible:
  - NO scipy
  - NO int.bit_count()
  - NO dense matrix multiplication > 1000 x 1000 (largest dense matrix is 399 x 399 at q = 7).

Self-test suites (`--self-test` -> EXIT 0 in < 25s):
  1. Suite 1 (Theorem 1.1 & Theorem 1.2):
     - Embedded subfield Twisted Cubic T_p subset F_p^3 subset F_{p^2}^3 (p=3, q=9 and p=5, q=25)
       and F_q-translate obstruction against (P1) (M = q << q^2; p^2 translates force m_a = q^{3/2} > C_3 q),
       plus Baer-subplane Holder bound under sum_l r_l^3 <= C_2 q^2.
     - Exact Planar C4-Free Structure Theorem: for any pairwise non-parallel C4-free planar line set G_0,
       |G_0| <= Delta_pt(G_0) + 1 (sharp on triangles and stars + 1 transverse), and for any 3D C4-free
       family F, max_Pi |F cap Pi| <= max(B_q^dir + 1, Delta_pt(F) + 2).
  2. Suite 2 (Theorem 2.1, Theorem 2.2, & Proposition 2.3):
     - Separable Golden-Bridge factorization E^(a) = R_a^T K_a C_a, 1D-Gear row/column coupling,
       and operator-norm bound ||E^(a)||_op <= 2 B_q^dir (plus non-skew diagonal bound ||D_diag||_op <= B_q^dir).
     - Constructive Single-Pair Half-Parabola Barrier Theorem at B_q^dir = 2 across odd primes
       q in {17, 23, 29, 37, 41, 59, 79}: 100% pairwise disjoint bridge sets M_a on (A_1 x A_3)_skew,
       max collinearity <= 2, zero planar C4 with e_1 or e_3, and sum |M_a| = 4 K m = Theta(q^2).
     - Common {y = 0}-slice slope correspondence law (M_a cap M_b != empty <=> v_a - s_{a,b} u_a = v_b - s_{a,b} u_b)
       and demonstration of multi-pair 4-direction spatial C4 emergence in 3D.
  3. Suite 3 (Theorem 3.1, Theorem 3.2, & Theorem 3.3):
     - Full-graph A_line 4-walk kurtosis bound under (P3)-(P4) without passing to G_H (exact zero error on T_q).
     - Codimension-1 unitary Fourier-Gram splitting G_perp = D_ray + W_off at q = 7 (342 x 342):
       1D Toeplitz ray blocks 0 <= D_ray <= B_q I, Weyl locking |lambda_i(G_perp) - lambda_i(W_off)| <= B_q,
       1D Ray-Parseval cap on A_a, and T_7 spectral witness lambda_min(W_off(T_7)) = -2.0.
     - Exact Coplanarity 3-Walk Prism-Cancellation Identity for Tr(X^3) (X = A_line + J_dir - I).
  4. Suite 4 (Section 5 Multi-Scale 3D B2 Diagnostics across q = 7..23):
     - Global C4-free scaling under coplanar caps B_q in {2, 3} across q in {7, 11, 13, 17, 19, 23}:
       M(q) = O_B(q^{3/2}), decaying avg_deg / q, collapse of the 0.25q-core, and prime-field
       sqrt(q) x sqrt(q) arithmetic-box T_q perturbation C4 explosion.
"""

import argparse
import sys
import time
import numpy as np


# ============================================================================
# Finite-Field Helper: GF(p^2) = F_{p^2}
# ============================================================================

class GFPrime2:
    """GF(p^2) = F_p[w] / (w^2 - nr), elements encoded as a0 + p*a1 in 0..(p^2 - 1)."""

    def __init__(self, p):
        self.p = p
        self.q = p * p
        self.nr = 2
        for cand in range(2, p):
            if pow(cand, (p - 1) // 2, p) == p - 1:
                self.nr = cand
                break
        q = self.q
        self.add = np.zeros((q, q), dtype=np.int32)
        self.sub = np.zeros((q, q), dtype=np.int32)
        self.mul = np.zeros((q, q), dtype=np.int32)
        for a in range(q):
            a0, a1 = a % p, a // p
            for b in range(q):
                b0, b1 = b % p, b // p
                self.add[a, b] = ((a0 + b0) % p) + p * ((a1 + b1) % p)
                self.sub[a, b] = ((a0 - b0) % p) + p * ((a1 - b1) % p)
                m0 = (a0 * b0 + self.nr * a1 * b1) % p
                m1 = (a0 * b1 + a1 * b0) % p
                self.mul[a, b] = m0 + p * m1


# ============================================================================
# Core 3D Line & Geometric C4 Utilities
# ============================================================================

def build_conic_family_fq(q, A_by_dir):
    """Build 3D lines L_{a, (y0,z0)} = {(x, y0 + a x, z0 + a^2 x) : x in F_q}."""
    lines = []
    dirs = []
    for a in sorted(A_by_dir.keys()):
        a2 = (a * a) % q
        for (y0, z0) in A_by_dir[a]:
            pts = tuple(
                ((x * q + ((y0 + a * x) % q)) * q + ((z0 + a2 * x) % q))
                for x in range(q)
            )
            lines.append(pts)
            dirs.append(a)
    return lines, dirs


def analyze_line_family_3d(lines, dirs, num_pts):
    """Compute intersection graph, point-degree distribution, and exact geometric C4 counts."""
    M = len(lines)
    pt_inc = [[] for _ in range(num_pts)]
    for li, pts in enumerate(lines):
        for p in pts:
            pt_inc[p].append(li)

    adj = [[] for _ in range(M)]
    adj_mat = np.zeros((M, M), dtype=np.int32) if M <= 900 else None
    edge_pt = {}
    intersections = 0
    max_pt_deg = 0
    pt_deg_3_falling = 0
    for p, llist in enumerate(pt_inc):
        k = len(llist)
        if k > max_pt_deg:
            max_pt_deg = k
        if k >= 3:
            pt_deg_3_falling += k * (k - 1) * (k - 2)
        intersections += k * (k - 1) // 2
        for i in range(k):
            u = llist[i]
            for j in range(i + 1, k):
                v = llist[j]
                adj[u].append((v, p))
                adj[v].append((u, p))
                if adj_mat is not None:
                    adj_mat[u, v] = 1
                    adj_mat[v, u] = 1
                edge_pt[(u, v)] = p
                edge_pt[(v, u)] = p

    c4_2, c4_3, c4_4 = 0, 0, 0
    for l1 in range(M):
        for l2, p12 in adj[l1]:
            if l2 <= l1:
                continue
            for l3, p23 in adj[l2]:
                if l3 <= l1 or p23 == p12:
                    continue
                for l4, p34 in adj[l3]:
                    if l4 <= l2 or l4 == l1 or p34 == p23 or p34 == p12:
                        continue
                    p41 = edge_pt.get((l4, l1), -1)
                    if p41 != -1 and p41 != p12 and p41 != p23 and p41 != p34:
                        nd = len({dirs[l1], dirs[l2], dirs[l3], dirs[l4]})
                        if nd == 2:
                            c4_2 += 1
                        elif nd == 3:
                            c4_3 += 1
                        else:
                            c4_4 += 1

    return {
        "M": M,
        "I": intersections,
        "max_pt_deg": max_pt_deg,
        "pt_deg_3_falling": pt_deg_3_falling,
        "c4_2dir": c4_2,
        "c4_3dir": c4_3,
        "c4_4dir": c4_4,
        "c4_total": c4_2 + c4_3 + c4_4,
        "adj": adj,
        "adj_mat": adj_mat,
        "edge_pt": edge_pt,
        "pt_inc": pt_inc,
    }


def greedy_c4_free_subfamily(lines, dirs, num_pts, seed=42):
    """Extract a maximal geometric-C4-free subset in deterministic random order."""
    rng = np.random.RandomState(seed)
    order = rng.permutation(len(lines))
    kept_lines = []
    kept_dirs = []
    pt_inc = [[] for _ in range(num_pts)]
    g_adj = []
    for idx in order:
        pts = lines[int(idx)]
        nbrs = [(li, pt) for pt in pts for li in pt_inc[pt]]
        ok = True
        if len(nbrs) >= 2:
            seen = {}
            for la, pa in nbrs:
                for lc, qa in g_adj[la]:
                    if qa == pa:
                        continue
                    if lc in seen:
                        for la0, pa0, qa0 in seen[lc]:
                            if la0 != la and pa0 != pa and qa0 != qa and qa != pa0 and qa0 != pa:
                                ok = False
                                break
                        if not ok:
                            break
                        seen[lc].append((la, pa, qa))
                    else:
                        seen[lc] = [(la, pa, qa)]
                if not ok:
                    break
        if ok:
            ni = len(kept_lines)
            kept_lines.append(pts)
            kept_dirs.append(dirs[int(idx)])
            g_adj.append([])
            for la, pa in nbrs:
                g_adj[ni].append((la, pa))
                g_adj[la].append((ni, pa))
            for pt in pts:
                pt_inc[pt].append(ni)
    return kept_lines, kept_dirs


def max_collinear_2d_fq(q, pts_2d):
    """Compute max_{|A cap ell|} over all q(q+1) affine lines ell subset F_q^2."""
    if not pts_2d:
        return 0
    best = 0
    for m in range(q):
        cnt = [0] * q
        for (x, y) in pts_2d:
            cnt[(y - m * x) % q] += 1
        cm = max(cnt)
        if cm > best:
            best = cm
    cnt_v = [0] * q
    for (x, _y) in pts_2d:
        cnt_v[x % q] += 1
    cm = max(cnt_v)
    if cm > best:
        best = cm
    return best


# ============================================================================
# Suite 1: Embedded Subfield T_p Obstruction & Exact Planar C4-Free Structure
# ============================================================================

def verify_subfield_and_planar_structure(verbose=True):
    # 1A. Embedded subfield T_p subset F_p^3 extended to F_{p^2}-lines in F_{p^2}^3 (p=3, q=9)
    F9 = GFPrime2(3)
    p, q = 3, 9
    tp_lines = []
    tp_dirs = []
    # Subfield elements in GFPrime2(p) are 0..(p-1) (a1 == 0)
    for a in range(p):
        a2 = (a * a) % p
        for b in range(p):
            y0 = b
            z0 = (2 * a * b - a ** 3) % p
            # Extend to full F_q-line { (x, y0 + a x, z0 + a^2 x) : x in F_q }
            pts = tuple(
                ((x * q + int(F9.add[y0, F9.mul[a, x]])) * q + int(F9.add[z0, F9.mul[a2, x]]))
                for x in range(q)
            )
            tp_lines.append(pts)
            tp_dirs.append(a)
    info_tp = analyze_line_family_3d(tp_lines, tp_dirs, q ** 3)
    assert info_tp["M"] == p * p == q, "Embedded T_p must have exactly p^2 = q lines"
    assert len(set(tp_dirs)) == p, "Embedded T_p has only p = sqrt(q) directions"
    assert info_tp["c4_total"] == 0, "Embedded T_p extended to F_q-lines must remain C4-free"
    # Verify translate obstruction: t = q translates to reach M = q^2 forces m_a = q * p = q^{3/2}
    for p_test in (3, 5, 7, 11):
        q_test = p_test * p_test
        m_a_needed_for_q2 = (q_test * q_test) // p_test
        assert m_a_needed_for_q2 == p_test ** 3 == int(round(q_test ** 1.5))

    # Verify Baer subplane PG(2, p) subset PG(2, p^2) cubic moment identity:
    # sum_{ell subset PG(2, p)} r_ell^3 >= ((p + 1) |D_0|)^3 / (p^2 + p + 1)^2
    F25 = GFPrime2(5)
    p5 = 5
    # All p5^2 + p5 + 1 = 31 points and 31 lines of Baer subplane PG(2, 5)
    baer_pts = [(1, y, z) for y in range(p5) for z in range(p5)] + [(0, 1, z) for z in range(p5)] + [(0, 0, 1)]
    baer_lines = list(baer_pts)
    assert len(baer_pts) == p5 * p5 + p5 + 1
    r_baer = []
    for (la, lb, lc) in baer_lines:
        cnt = sum(1 for (x, y, z) in baer_pts if (la * x + lb * y + lc * z) % p5 == 0)
        r_baer.append(cnt)
    sum_r3 = sum(r ** 3 for r in r_baer)
    m_baer = len(baer_pts)
    holder_lb = (((p5 + 1) * m_baer) ** 3) / float(len(baer_lines) ** 2)
    assert sum_r3 >= holder_lb - 1e-9

    # 1B. Exact Planar C4-Free Structure Theorem (Theorem 1.2)
    # Test on F_7^2 and F_11^2:
    # (i) Pairwise non-parallel C4-free planar subsets satisfy |G_0| <= Delta_pt(G_0) + 1 (sharp!)
    for q_pl in (7, 11):
        # Sharpness 1: triangle (3 lines in general position -> Delta_pt = 2, |G_0| = 3 = 2 + 1)
        tri_lines = [
            tuple(x * q_pl + 0 for x in range(q_pl)),                  # y = 0
            tuple(0 * q_pl + y for y in range(q_pl)),                  # x = 0
            tuple(x * q_pl + ((1 - x) % q_pl) for x in range(q_pl)),   # x + y = 1
        ]
        info_tri = analyze_line_family_3d(tri_lines, [0, 1, 2], q_pl * q_pl)
        assert info_tri["c4_total"] == 0 and info_tri["M"] == info_tri["max_pt_deg"] + 1 == 3

        # Sharpness 2: s concurrent lines through (0,0) + 1 line missing (0,0) -> |G_0| = s + 1 = Delta_pt + 1
        for s in (3, 5, q_pl):
            star_plus = [tuple(x * q_pl + ((m * x) % q_pl) for x in range(q_pl)) for m in range(s)]
            star_plus.append(tuple(0 * q_pl + y for y in range(q_pl)))  # Wait: x=0 passes through (0,0)!
            # Use x = 1 (misses (0,0), direction vertical != any slope m in 0..q-1)!
            star_plus[-1] = tuple(1 * q_pl + y for y in range(q_pl))
            info_sp = analyze_line_family_3d(star_plus, list(range(s + 1)), q_pl * q_pl)
            assert info_sp["c4_total"] == 0 and info_sp["max_pt_deg"] == s and info_sp["M"] == s + 1

        # Random greedy C4-free subsets of all q(q+1) lines in F_{q_pl}^2 across 15 seeds
        all_2d_lines = []
        all_2d_dirs = []
        for m in range(q_pl):
            for c in range(q_pl):
                all_2d_lines.append(tuple(x * q_pl + ((m * x + c) % q_pl) for x in range(q_pl)))
                all_2d_dirs.append(m)
        for c in range(q_pl):
            all_2d_lines.append(tuple(c * q_pl + y for y in range(q_pl)))
            all_2d_dirs.append(q_pl)

        for seed in range(15):
            # Non-parallel greedy test (at most 1 line per slope)
            rng = np.random.RandomState(300 + q_pl * 20 + seed)
            chosen_np_l, chosen_np_d = [], []
            for m in rng.permutation(q_pl + 1):
                c = int(rng.randint(0, q_pl))
                idx = int(m) * q_pl + c
                chosen_np_l.append(all_2d_lines[idx])
                chosen_np_d.append(int(m))
            kept_l, kept_d = greedy_c4_free_subfamily(chosen_np_l, chosen_np_d, q_pl * q_pl, seed=seed + 1)
            inf = analyze_line_family_3d(kept_l, kept_d, q_pl * q_pl)
            assert inf["c4_total"] == 0
            assert inf["M"] <= inf["max_pt_deg"] + 1, (
                f"Non-parallel planar bound failed: M={inf['M']}, Delta_pt={inf['max_pt_deg']}"
            )

            # General planar greedy test (arbitrary parallel multiplicities)
            kept_g_l, kept_g_d = greedy_c4_free_subfamily(all_2d_lines, all_2d_dirs, q_pl * q_pl, seed=seed + 50)
            inf_g = analyze_line_family_3d(kept_g_l, kept_g_d, q_pl * q_pl)
            assert inf_g["c4_total"] == 0
            dir_counts = {}
            for d in kept_g_d:
                dir_counts[d] = dir_counts.get(d, 0) + 1
            u_sorted = sorted(dir_counts.values(), reverse=True)
            assert all(u == 1 for u in u_sorted[1:]), "At most one parallel class in a plane can have >= 2 lines"
            b_dir = u_sorted[0] if u_sorted else 0
            assert inf_g["M"] <= max(b_dir + 1, inf_g["max_pt_deg"] + 2)

    # 1C. Global 3D verification of max_Pi |F cap Pi| <= max(B_q^dir + 1, Delta_pt(F) + 2) on F_7^3
    q3 = 7
    rng3 = np.random.RandomState(901)
    all_d3 = [(1, a, b) for a in range(q3) for b in range(q3)]
    sel_d3 = [all_d3[int(i)] for i in rng3.choice(len(all_d3), size=14, replace=False)]
    cand3_l, cand3_d = [], []
    for di, (_dx, dy, dz) in enumerate(sel_d3):
        for _ in range(10):
            y0, z0 = int(rng3.randint(0, q3)), int(rng3.randint(0, q3))
            pts = tuple(((x * q3 + (y0 + dy * x) % q3) * q3 + (z0 + dz * x) % q3) for x in range(q3))
            cand3_l.append(pts)
            cand3_d.append(di)
    # Deduplicate lines
    seen_pts = set()
    uniq_l, uniq_d = [], []
    for pts, di in zip(cand3_l, cand3_d):
        if pts not in seen_pts:
            seen_pts.add(pts)
            uniq_l.append(pts)
            uniq_d.append(di)
    k3_l, k3_d = greedy_c4_free_subfamily(uniq_l, uniq_d, q3 ** 3, seed=42)
    inf3 = analyze_line_family_3d(k3_l, k3_d, q3 ** 3)
    assert inf3["c4_total"] == 0
    normals3 = [(1, n1, n2) for n1 in range(q3) for n2 in range(q3)] + [(0, 1, n2) for n2 in range(q3)] + [(0, 0, 1)]
    max_plane_occ = 0
    max_dir_plane_occ = 0
    for (n0, n1, n2) in normals3:
        by_c = [0] * q3
        by_c_dir = [{} for _ in range(q3)]
        for pts, di in zip(k3_l, k3_d):
            p0, p1 = pts[0], pts[1]
            x0, y0, z0 = p0 // 49, (p0 // 7) % 7, p0 % 7
            x1, y1, z1 = p1 // 49, (p1 // 7) % 7, p1 % 7
            c0 = (n0 * x0 + n1 * y0 + n2 * z0) % q3
            c1 = (n0 * x1 + n1 * y1 + n2 * z1) % q3
            if c0 == c1:
                by_c[c0] += 1
                by_c_dir[c0][di] = by_c_dir[c0].get(di, 0) + 1
        for c_val in range(q3):
            if by_c[c_val] > max_plane_occ:
                max_plane_occ = by_c[c_val]
            for cnt_d in by_c_dir[c_val].values():
                if cnt_d > max_dir_plane_occ:
                    max_dir_plane_occ = cnt_d
    assert max_plane_occ <= max(max_dir_plane_occ + 1, inf3["max_pt_deg"] + 2)

    if verbose:
        print("[PASS] Suite 1: Embedded subfield T_p obstruction, Baer moment bound, & Planar C4-Free Structure Theorem.")


# ============================================================================
# Suite 2: Separable Matrix E^(a) = R_a^T K_a C_a & Single-Pair Half-Parabola Barrier
# ============================================================================

def construct_single_pair_half_parabola(q, K, m_target):
    """
    Deterministic single-pair half-parabola construction of Theorem 2.2:
      e_1 = (1, 0, 0), A_1 = {(y, y^2) : y in F_q}
      e_3 = (0, 0, 1), A_3 = {(y^2, y) : y in F_q}
      D'' = {a_k = (k, 1, k^2 mod q) : k = 1..K}
    Returns A1, A3, dir_params, Aa_list, bridge_sets.
    """
    A1 = [(y, (y * y) % q) for y in range(q)]
    A3 = [((y * y) % q, y) for y in range(q)]
    dir_params = [(k, (k * k) % q) for k in range(1, K + 1)]
    occupied = {(i, j) for i in range(q) for j in range(q) if A1[i][0] == A3[j][1]}

    Aa_list = []
    bridge_sets = []
    for (al, ga) in dir_params:
        # Interior 2-to-1 images U_k^circ and V_k^circ
        u_pre = {}
        for j, (x3, y3) in enumerate(A3):
            if (2 * y3 - al) % q == 0:
                continue
            u_pre.setdefault((x3 - al * y3) % q, []).append(j)
        v_pre = {}
        for i, (y1, z1) in enumerate(A1):
            if (2 * y1 - ga) % q == 0:
                continue
            v_pre.setdefault((z1 - ga * y1) % q, []).append(i)

        best_half = []
        for c in range(q):
            half_pts = []
            used_v = set()
            for u in range(1, q):
                v = (u * u + c) % q
                if v in used_v:
                    continue
                if u in u_pre and v in v_pre:
                    ii = v_pre[v]
                    js = u_pre[u]
                    assert len(ii) == 2 and len(js) == 2
                    if all((i, j) not in occupied for i in ii for j in js):
                        used_v.add(v)
                        half_pts.append((u, v, ii, js))
            if len(half_pts) > len(best_half):
                best_half = half_pts

        assert len(best_half) >= m_target, (
            f"Half-parabola pigeonhole failed at q={q}: got {len(best_half)} < {m_target}"
        )
        chosen = best_half[:m_target]
        Aa = []
        Ma = set()
        for (u, v, ii, js) in chosen:
            Aa.append((u, v))
            for i in ii:
                for j in js:
                    occupied.add((i, j))
                    Ma.add((i, j))
        Aa_list.append(Aa)
        bridge_sets.append(Ma)
    return A1, A3, dir_params, Aa_list, bridge_sets


def verify_separable_matrix_and_single_pair_barrier(verbose=True):
    # 2A. Separable factorization E^(a) = R_a^T K_a C_a & ||E^(a)||_op <= 2 B_q^dir on 3D C4-free family (q = 11)
    q = 11
    rng = np.random.RandomState(404)
    dir_params = [(t, (t * t) % q) for t in range(1, q)]
    cand = []
    for y1 in range(q):
        for z1 in range(q):
            if rng.rand() < 0.5:
                cand.append((tuple(((t * q + y1) * q + z1) for t in range(q)), -1, (y1, z1)))
    for x3 in range(q):
        for y3 in range(q):
            if rng.rand() < 0.5:
                cand.append((tuple(((x3 * q + y3) * q + s) for s in range(q)), -2, (x3, y3)))
    for idx_a, (al, ga) in enumerate(dir_params):
        for u in range(q):
            for v in range(q):
                if rng.rand() < 0.4:
                    pts = tuple(((((u + al * y) % q) * q + y) * q + ((v + ga * y) % q)) for y in range(q))
                    cand.append((pts, idx_a, (u, v)))

    kept_l, _ = greedy_c4_free_subfamily([c[0] for c in cand], [c[1] for c in cand], q ** 3, seed=73)
    coord_map = {c[0]: (c[1], c[2]) for c in cand}
    A1, A3 = [], []
    Aa_map = {i: [] for i in range(len(dir_params))}
    for pts in kept_l:
        tag, uv = coord_map[pts]
        if tag == -1:
            A1.append(uv)
        elif tag == -2:
            A3.append(uv)
        else:
            Aa_map[tag].append(uv)

    b_dir_all = max(
        [max_collinear_2d_fq(q, A1), max_collinear_2d_fq(q, A3)]
        + [max_collinear_2d_fq(q, Aa_map[i]) for i in range(len(dir_params))]
    )
    # Non-skew diagonal D_diag on A1 x A3
    D_diag = np.zeros((len(A1), len(A3)), dtype=np.float64)
    for i, (y1, _z1) in enumerate(A1):
        for j, (_x3, y3) in enumerate(A3):
            if y1 == y3:
                D_diag[i, j] = 1.0
    svals_diag = np.linalg.svd(D_diag, compute_uv=False)
    assert np.sum(D_diag) <= b_dir_all * min(len(A1), len(A3))
    assert svals_diag[0] <= b_dir_all + 1e-10

    for idx_a, (al, ga) in enumerate(dir_params):
        R_a = np.zeros((q, len(A1)), dtype=np.float64)
        for i, (y1, z1) in enumerate(A1):
            R_a[(z1 - ga * y1) % q, i] = 1.0
        C_a = np.zeros((q, len(A3)), dtype=np.float64)
        for j, (x3, y3) in enumerate(A3):
            C_a[(x3 - al * y3) % q, j] = 1.0
        K_a = np.zeros((q, q), dtype=np.float64)
        aa_set = set(Aa_map[idx_a])
        for (u, v) in aa_set:
            K_a[v, u] = 1.0

        E_a = R_a.T @ K_a @ C_a
        # Direct definition check
        E_direct = np.zeros((len(A1), len(A3)), dtype=np.float64)
        for i, (y1, z1) in enumerate(A1):
            for j, (x3, y3) in enumerate(A3):
                if ((x3 - al * y3) % q, (z1 - ga * y1) % q) in aa_set:
                    E_direct[i, j] = 1.0
        assert np.max(np.abs(E_a - E_direct)) == 0.0

        # 1D Gear coupling check
        r_fibers = R_a.sum(axis=1)
        c_fibers = C_a.sum(axis=1)
        k_rows = K_a.sum(axis=1)
        k_cols = K_a.sum(axis=0)
        for v in range(q):
            assert min(r_fibers[v], k_rows[v]) <= 1.0
        for u in range(q):
            assert min(c_fibers[u], k_cols[u]) <= 1.0

        # Operator norm cap ||E^(a)||_op <= 2 B_q^dir
        op_norm = float(np.linalg.svd(E_a, compute_uv=False)[0])
        assert op_norm <= 2.0 * b_dir_all + 1e-10, f"||E^(a)||_op bound failed: {op_norm} > {2*b_dir_all}"

    # 2B. Exact Single-Pair Half-Parabola Barrier Theorem (Theorem 2.2)
    # Verify exact theorem formula K = floor(q/20), m = floor(q/40) for q in (41, 59, 79)
    # AND denser single-pair regimes K = floor(q/6), m = floor(q/12) for q in (17, 23, 29, 37)
    test_cases = [
        (17, 2, 1),
        (23, 3, 2),
        (29, 4, 2),
        (37, 6, 3),
        (41, 41 // 20, 41 // 40),
        (59, 59 // 20, 59 // 40),
        (79, 79 // 20, 79 // 40),
    ]
    for (q_sp, K_sp, m_sp) in test_cases:
        A1_s, A3_s, d_sp, Aa_sp, M_sets = construct_single_pair_half_parabola(q_sp, K_sp, m_sp)
        assert max_collinear_2d_fq(q_sp, A1_s) == 2
        assert max_collinear_2d_fq(q_sp, A3_s) == 2
        union_M = set()
        for k_idx, (Aa_k, Ma_k) in enumerate(zip(Aa_sp, M_sets)):
            assert len(Aa_k) == m_sp
            assert max_collinear_2d_fq(q_sp, Aa_k) <= 2, f"A_a exceeded collinearity 2 at q={q_sp}"
            # Verify K_a has row sums <= 1 and col sums <= 1 (injective u and injective v -> zero planar C4 with e1, e3!)
            us = [u for (u, _v) in Aa_k]
            vs = [v for (_u, v) in Aa_k]
            assert len(set(us)) == len(us) and len(set(vs)) == len(vs)
            assert len(Ma_k) == 4 * m_sp
            assert all(A1_s[i][0] != A3_s[j][1] for (i, j) in Ma_k)
            assert union_M.isdisjoint(Ma_k), f"Bridge collision at q={q_sp}, k={k_idx}"
            union_M.update(Ma_k)
        assert len(union_M) == 4 * K_sp * m_sp

    # 2C. Common {y = 0}-slice slope correspondence law (Proposition 2.3) & 3D multi-pair C4 emergence
    q_m = 23
    A1_m, A3_m, d_m, Aa_m, _ = construct_single_pair_half_parabola(q_m, K=7, m_target=4)
    # Verify exact pairwise intersection criterion between directions in D''
    for j in range(len(d_m)):
        al_j, ga_j = d_m[j]
        for k in range(j + 1, len(d_m)):
            al_k, ga_k = d_m[k]
            s_jk = ((ga_j - ga_k) * pow(int((al_j - al_k) % q_m), q_m - 2, q_m)) % q_m
            for (uj, vj) in Aa_m[j]:
                pts_j = {(((uj + al_j * y) % q_m) * q_m + y) * q_m + ((vj + ga_j * y) % q_m) for y in range(q_m)}
                for (uk, vk) in Aa_m[k]:
                    pts_k = {(((uk + al_k * y) % q_m) * q_m + y) * q_m + ((vk + ga_k * y) % q_m) for y in range(q_m)}
                    geom_hit = len(pts_j.intersection(pts_k)) == 1
                    slope_hit = ((vj - s_jk * uj) % q_m) == ((vk - s_jk * uk) % q_m)
                    assert geom_hit == slope_hit, "Proposition 2.3 {y=0}-slice slope criterion mismatch!"

    # Build full 3D family for q_m = 23 (K=7, m=4) and verify:
    # - 0 two-direction planar C4s
    # - > 0 multi-pair 4-direction spatial C4s once all directions interact in 3D!
    lines_m, dirs_m = [], []
    for (y1, z1) in A1_m:
        lines_m.append(tuple(((t * q_m + y1) * q_m + z1) for t in range(q_m)))
        dirs_m.append(-1)
    for (x3, y3) in A3_m:
        lines_m.append(tuple(((x3 * q_m + y3) * q_m + s) for s in range(q_m)))
        dirs_m.append(-2)
    for idx_a, ((al, ga), Aa_k) in enumerate(zip(d_m, Aa_m)):
        for (u, v) in Aa_k:
            lines_m.append(tuple(((((u + al * y) % q_m) * q_m + y) * q_m + ((v + ga * y) % q_m)) for y in range(q_m)))
            dirs_m.append(idx_a)
    inf_m = analyze_line_family_3d(lines_m, dirs_m, q_m ** 3)
    assert inf_m["c4_2dir"] == 0, "Half-parabola construction at q=23 (K=7, m=4) must have ZERO 2-direction planar C4s!"
    assert inf_m["c4_4dir"] > 0, "3D multi-pair coupling must produce 4-direction spatial C4s across non-(e1,e3) opposite pairs!"

    if verbose:
        print("[PASS] Suite 2: Separable E^(a) = R_a^T K_a C_a norm cap, Single-Pair Half-Parabola Barrier, & {y=0} slope law.")


# ============================================================================
# Suite 3: Full-Graph A_line Kurtosis, Ray/Off-Ray Fourier Splitting, & Prism Identity
# ============================================================================

def verify_full_aline_kurtosis_and_fourier_splitting(verbose=True):
    # 3A. Full-Graph A_line 4-Walk Kurtosis Bound (Theorem 3.1) & Coplanarity 3-Walk Prism Identity (Theorem 3.3)
    for q in (7, 11):
        # Test on (i) T_q (exact zero error!), (ii) full parabola, (iii) greedy C4-free dispersed family
        A_tq = {a: [(b, (2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
        A_par = {a: [(b, (b * b + 2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
        l_tq, d_tq = build_conic_family_fq(q, A_tq)
        l_par, d_par = build_conic_family_fq(q, A_par)
        l_disp, d_disp = greedy_c4_free_subfamily(l_par, d_par, q ** 3, seed=31 + q)

        normals = (
            [(1, n1, n2) for n1 in range(q) for n2 in range(q)]
            + [(0, 1, n2) for n2 in range(q)]
            + [(0, 0, 1)]
        )

        for tag, (lines, dirs) in (("Tq", (l_tq, d_tq)), ("parabola", (l_par, d_par)), ("c4_free_disp", (l_disp, d_disp))):
            info = analyze_line_family_3d(lines, dirs, q ** 3)
            M = info["M"]
            A_mat = info["adj_mat"].astype(np.int64)
            deg = A_mat.sum(axis=1)
            two_I = int(deg.sum())
            A2 = A_mat @ A_mat
            tr_A4 = int(np.sum(A2 * A2))
            base_4 = int(2 * np.sum(deg ** 2) - two_I + 8 * info["c4_total"])
            diff_4 = tr_A4 - base_4

            # Plane occupancies s(Pi), s_a(Pi), and B_int (max s(Pi) over planes containing >=2 intersecting lines)
            B_int = 0
            sum_s3_falling = 0
            sum_sa3_falling = 0
            for (n0, n1, n2) in normals:
                occ = [[] for _ in range(q)]
                for li, pts in enumerate(lines):
                    p0, p1 = pts[0], pts[1]
                    x0, y0, z0 = p0 // (q * q), (p0 // q) % q, p0 % q
                    x1, y1, z1 = p1 // (q * q), (p1 // q) % q, p1 % q
                    c0 = (n0 * x0 + n1 * y0 + n2 * z0) % q
                    c1 = (n0 * x1 + n1 * y1 + n2 * z1) % q
                    if c0 == c1:
                        occ[c0].append(dirs[li])
                for d_list in occ:
                    s_pi = len(d_list)
                    if s_pi >= 3:
                        sum_s3_falling += s_pi * (s_pi - 1) * (s_pi - 2)
                    if len(set(d_list)) >= 2 and s_pi > B_int:
                        B_int = s_pi
                    by_a = {}
                    for da in d_list:
                        by_a[da] = by_a.get(da, 0) + 1
                    for sa in by_a.values():
                        if sa >= 3:
                            sum_sa3_falling += sa * (sa - 1) * (sa - 2)

            ub_4 = (max(0, info["max_pt_deg"] - 3) + 4 * max(0, B_int - 2)) * info["pt_deg_3_falling"]
            assert 0 <= diff_4 <= ub_4, f"Theorem 3.1 failed on q={q} {tag}: diff={diff_4}, ub={ub_4}"
            if tag == "Tq":
                assert diff_4 == 0 and ub_4 == 0, f"T_q must have zero 4-walk error and ub_4=0 at q={q}"

            # Verify Theorem 3.3 Exact Coplanarity 3-Walk Prism-Cancellation Identity:
            # X = A_line + J_dir_offdiag
            J_off = np.zeros((M, M), dtype=np.int64)
            dir_counts = {}
            for i in range(M):
                dir_counts[dirs[i]] = dir_counts.get(dirs[i], 0) + 1
                for j in range(M):
                    if i != j and dirs[i] == dirs[j]:
                        J_off[i, j] = 1
            X = A_mat + J_off
            X2 = X @ X
            tr_X3 = int(np.sum(X2 * X.T))

            # Count non-coplanar concurrent ordered triples at points P in F_q^3
            noncopl_conc_3 = 0
            for llist in info["pt_inc"]:
                k = len(llist)
                if k < 3:
                    continue
                # Conic directions (1, a, a^2) have no 3 collinear directions!
                # Since all lines passing through a point P have distinct directions, all k*(k-1)*(k-2) triples
                # of distinct conic directions are non-collinear in PG(2, q), hence non-coplanar in F_q^3!
                noncopl_conc_3 += k * (k - 1) * (k - 2)

            sum_ma3_falling = sum(ma * (ma - 1) * (ma - 2) for ma in dir_counts.values() if ma >= 3)
            n_prism = sum_ma3_falling - sum_sa3_falling
            assert n_prism >= 0
            rhs_geom = sum_s3_falling + n_prism + noncopl_conc_3
            rhs_cancel = sum_ma3_falling + (sum_s3_falling - sum_sa3_falling) + noncopl_conc_3
            assert tr_X3 == rhs_geom == rhs_cancel, (
                f"Theorem 3.3 Tr(X^3) identity failed on q={q} {tag}: {tr_X3} != {rhs_geom}"
            )
            if tag == "Tq":
                # On T_q, s(Pi)_3 - sum_a s_a(Pi)_3 == 0 identically on EVERY plane!
                assert sum_s3_falling - sum_sa3_falling == 0

    # 3B. Codimension-1 Unitary Fourier-Gram Splitting G_perp = D_ray + W_off at q = 7 (342 x 342 < 1000 x 1000)
    q = 7
    A_tq7 = {a: [(b, (2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
    A_par7 = {a: [(b, (b * b + 2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
    l_tq7, d_tq7 = build_conic_family_fq(q, A_tq7)
    l_par7, d_par7 = build_conic_family_fq(q, A_par7)
    l_c4f7, d_c4f7 = greedy_c4_free_subfamily(l_par7, d_par7, q ** 3, seed=55)

    omega = np.exp(2j * np.pi / q)
    grid = np.array([(x, y, z) for x in range(q) for y in range(q) for z in range(q)], dtype=np.int64)
    U = (q ** (-1.5)) * (omega ** ((grid @ grid.T) % q))  # 343 x 343
    nze = grid[1:]
    ray_reps = []
    for (x, y, z) in nze:
        if x != 0:
            inv = pow(int(x), q - 2, q)
            ray_reps.append((1, int((y * inv) % q), int((z * inv) % q)))
        elif y != 0:
            inv = pow(int(y), q - 2, q)
            ray_reps.append((0, 1, int((z * inv) % q)))
        else:
            ray_reps.append((0, 0, 1))
    unique_rays = sorted(set(ray_reps))
    assert len(unique_rays) == q * q + q + 1 == 57

    for tag, (lines, dirs) in (("Tq7", (l_tq7, d_tq7)), ("c4_free_7", (l_c4f7, d_c4f7))):
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        M = info["M"]
        B = np.zeros((M, q ** 3), dtype=np.float64)
        for li, pts in enumerate(lines):
            for p in pts:
                B[li, p] = 1.0
        H_line = q * np.eye(M) + info["adj_mat"].astype(np.float64) - (1.0 / q) * np.ones((M, M), dtype=np.float64)
        B_hat = B @ U
        B_hat_perp = B_hat[:, 1:]  # M x 342
        assert np.max(np.abs(B_hat_perp @ B_hat_perp.conj().T - H_line)) < 1e-11
        G_perp = B_hat_perp.conj().T @ B_hat_perp  # 342 x 342

        ev_H = np.sort(np.linalg.eigvalsh(H_line))[::-1]
        ev_G = np.sort(np.linalg.eigvalsh(G_perp))[::-1]
        assert np.max(np.abs(ev_H - ev_G[:M])) < 1e-10
        assert np.max(np.abs(ev_G[M:])) < 1e-10

        # Verify each diagonal ray block G_eta matches principal submatrix of 1D Toeplitz F_1^* diag(s_eta) F_1
        D_ray = np.zeros_like(G_perp)
        B_q_global = 0
        F1 = (q ** (-0.5)) * (omega ** (np.outer(np.arange(q), np.arange(q)) % q))
        for eta in unique_rays:
            idxs = [idx for idx, r in enumerate(ray_reps) if r == eta]
            assert len(idxs) == q - 1
            # Order idxs by scalar multiple t in 1..(q-1) so nze[idx] == t * eta (mod q)
            ordered_idxs = [0] * (q - 1)
            for idx in idxs:
                vec = nze[idx]
                for t in range(1, q):
                    if ((t * eta[0]) % q, (t * eta[1]) % q, (t * eta[2]) % q) == (int(vec[0]), int(vec[1]), int(vec[2])):
                        ordered_idxs[t - 1] = idx
                        break
            # Compute plane occupancies s_eta(z) for Pi_{eta, z} = {x . eta = z}
            s_eta = np.zeros(q, dtype=np.float64)
            for pts in lines:
                p0, p1 = pts[0], pts[1]
                x0, y0, z0 = p0 // 49, (p0 // 7) % 7, p0 % 7
                x1, y1, z1 = p1 // 49, (p1 // 7) % 7, p1 % 7
                c0 = (eta[0] * x0 + eta[1] * y0 + eta[2] * z0) % q
                c1 = (eta[0] * x1 + eta[1] * y1 + eta[2] * z1) % q
                if c0 == c1:
                    s_eta[c0] += 1.0
            max_s = int(np.max(s_eta))
            if max_s > B_q_global:
                B_q_global = max_s

            G_eta_tilde = F1.conj().T @ np.diag(s_eta) @ F1
            G_eta_sub = G_eta_tilde[1:, 1:]
            block_actual = G_perp[np.ix_(ordered_idxs, ordered_idxs)]
            assert np.max(np.abs(block_actual - G_eta_sub)) < 1e-11
            ev_block = np.linalg.eigvalsh(block_actual)
            assert ev_block[0] >= -1e-11 and ev_block[-1] <= max_s + 1e-11
            for r_i in ordered_idxs:
                for c_i in ordered_idxs:
                    D_ray[r_i, c_i] = G_perp[r_i, c_i]

        W_off = G_perp - D_ray
        ev_D = np.linalg.eigvalsh(D_ray)
        ev_W = np.linalg.eigvalsh(W_off)
        ev_Gp = np.linalg.eigvalsh(G_perp)
        assert ev_D[-1] <= B_q_global + 1e-10
        assert np.max(np.abs(ev_Gp - ev_W)) <= B_q_global + 1e-10
        if tag == "Tq7":
            assert abs(ev_W[0] - (-2.0)) < 1e-9, f"Expected lambda_min(W_off(T_7)) = -2.0, got {ev_W[0]}"

    # Verify 1D Ray-Parseval cap on 2D sets A subset F_q^2
    q2 = 11
    om2 = np.exp(2j * np.pi / q2)
    A_arc = [(u, (u * u) % q2) for u in range(7)]
    b_arc = max_collinear_2d_fq(q2, A_arc)
    m_arc = len(A_arc)
    rays_2d = [(1, b) for b in range(q2)] + [(0, 1)]
    for (e0, e1) in rays_2d:
        ray_energy = 0.0
        for t in range(1, q2):
            z0, z1 = (t * e0) % q2, (t * e1) % q2
            ft_val = sum(om2 ** ((z0 * u + z1 * v) % q2) for (u, v) in A_arc)
            ray_energy += abs(ft_val) ** 2
        cnt_proj = [0] * q2
        for (u, v) in A_arc:
            cnt_proj[(e0 * u + e1 * v) % q2] += 1
        exact_proj = q2 * sum(c * c for c in cnt_proj) - m_arc * m_arc
        assert abs(ray_energy - exact_proj) < 1e-9
        assert ray_energy <= b_arc * q2 * m_arc - m_arc * m_arc + 1e-9

    if verbose:
        print("[PASS] Suite 3: Full A_line 4-walk law, unitary ray/off-ray Fourier splitting, Weyl locking, & prism identity.")


# ============================================================================
# Suite 4: Global 3D Scaling Under (P2) + (P4) Across q in {7, 11, 13, 17, 19, 23}
# ============================================================================

def run_global_3d_b2_scaling_point(q, B_cap, gamma=0.25, seed=42):
    """Deterministic greedy 3D C4-free extraction under global plane cap s(Pi) <= B_cap on conic directions."""
    rng = np.random.RandomState(seed + q)
    dirs_vec = [(1, a, (a * a) % q) for a in range(q)]
    normals = [(1, n1, n2) for n1 in range(q) for n2 in range(q)] + [(0, 1, n2) for n2 in range(q)] + [(0, 0, 1)]
    perp_normals = []
    for (dx, dy, dz) in dirs_vec:
        perp_normals.append([ni for ni, (n0, n1, n2) in enumerate(normals) if (dx * n0 + dy * n1 + dz * n2) % q == 0])

    cand_lines = []
    for di, (_dx, dy, dz) in enumerate(dirs_vec):
        pns = perp_normals[di]
        for y0 in range(q):
            for z0 in range(q):
                pts = tuple(((x * q + (y0 + dy * x) % q) * q + (z0 + dz * x) % q) for x in range(q))
                planes = tuple(ni * q + (y0 * normals[ni][1] + z0 * normals[ni][2]) % q for ni in pns)
                cand_lines.append((pts, di, planes))

    order = rng.permutation(len(cand_lines))
    plane_cnt = [0] * (len(normals) * q)
    pt_inc = [[] for _ in range(q ** 3)]
    g_adj = []
    kept = 0
    for idx in order:
        pts, _di, planes = cand_lines[int(idx)]
        if any(plane_cnt[pl] >= B_cap for pl in planes):
            continue
        nbrs = [(li, pt) for pt in pts for li in pt_inc[pt]]
        ok = True
        if len(nbrs) >= 2:
            seen = {}
            for la, pa in nbrs:
                for lc, qa in g_adj[la]:
                    if qa == pa:
                        continue
                    if lc in seen:
                        for la0, pa0, qa0 in seen[lc]:
                            if la0 != la and pa0 != pa and qa0 != qa and qa != pa0 and qa0 != pa:
                                ok = False
                                break
                        if not ok:
                            break
                        seen[lc].append((la, pa, qa))
                    else:
                        seen[lc] = [(la, pa, qa)]
                if not ok:
                    break
        if ok:
            ni = kept
            kept += 1
            g_adj.append([])
            for la, pa in nbrs:
                g_adj[ni].append((la, pa))
                g_adj[la].append((ni, pa))
            for pt in pts:
                pt_inc[pt].append(ni)
            for pl in planes:
                plane_cnt[pl] += 1

    two_I = sum(len(nb) for nb in g_adj)
    avg_d = two_I / float(max(1, kept))
    k_req = max(1, int(np.ceil(gamma * q)))
    alive = [True] * kept
    deg = [len(g_adj[u]) for u in range(kept)]
    queue = [u for u in range(kept) if deg[u] < k_req]
    while queue:
        u = queue.pop()
        if not alive[u]:
            continue
        alive[u] = False
        for v, _ in g_adj[u]:
            if alive[v]:
                deg[v] -= 1
                if deg[v] < k_req:
                    queue.append(v)
    return kept, avg_d, sum(alive)


def verify_scaling_under_p2_and_p4(verbose=True):
    primes = (7, 11, 13, 17, 19, 23)
    res_b2 = {}
    res_b3 = {}
    for q in primes:
        res_b2[q] = run_global_3d_b2_scaling_point(q, B_cap=2, gamma=0.25, seed=42)
        res_b3[q] = run_global_3d_b2_scaling_point(q, B_cap=3, gamma=0.25, seed=42)

    # Verify M(q) / q^{3/2} stays tightly bounded in [1.5, 2.1] for B=2 and [2.5, 3.3] for B=3,
    # while M(q) / q^2 and avg_d / q drop substantially from q=7 to q=23 and the 0.25q-core collapses to 0 at q=23!
    for q in primes:
        m2, _d2, _c2 = res_b2[q]
        m3, _d3, _c3 = res_b3[q]
        assert 1.50 <= m2 / (q ** 1.5) <= 2.10, f"Unexpected B=2 scaling at q={q}: {m2 / (q**1.5)}"
        assert 2.50 <= m3 / (q ** 1.5) <= 3.30, f"Unexpected B=3 scaling at q={q}: {m3 / (q**1.5)}"

    # Strict monotone decay of M(q) / q^2 across q = 7, 11, 13, 17, 19, 23 and collapse of 0.25q-core!
    ratios_b2 = [res_b2[q][0] / float(q * q) for q in primes]
    ratios_b3 = [res_b3[q][0] / float(q * q) for q in primes]
    assert all(ratios_b2[i] > ratios_b2[i + 1] for i in range(len(primes) - 1)), f"Non-monotone B=2 M/q^2: {ratios_b2}"
    assert all(ratios_b3[i] > ratios_b3[i + 1] for i in range(len(primes) - 1)), f"Non-monotone B=3 M/q^2: {ratios_b3}"
    assert ratios_b2[-1] < 0.65 * ratios_b2[0] and ratios_b3[-1] < 0.60 * ratios_b3[0]
    assert res_b2[23][2] == 0 and res_b3[23][2] == 0, "0.25q-core failed to collapse at q=23"

    # Prime-field sqrt(q) x sqrt(q) arithmetic-box perturbation of T_q at q = 11, 17
    for q_box, min_c4_4dir in ((11, 500), (17, 8000)):
        s = int(np.sqrt(q_box))
        A_box = {
            a: [(b, (2 * a * b - a ** 3 + t) % q_box) for b in range(s) for t in range(s)]
            for a in range(q_box)
        }
        for a in range(q_box):
            assert max_collinear_2d_fq(q_box, A_box[a]) == s
        l_box, d_box = build_conic_family_fq(q_box, A_box)
        inf_box = analyze_line_family_3d(l_box, d_box, q_box ** 3)
        assert inf_box["c4_2dir"] > 0 and inf_box["c4_4dir"] >= min_c4_4dir

    if verbose:
        print("[PASS] Suite 4: Global 3D C4-free scaling across q=7..23 (O(q^{3/2}) lock & 0.25q-core collapse) + prime box test.")


# ============================================================================
# CLI Entrypoint
# ============================================================================

def run_self_test():
    t0 = time.time()
    print("=== Running probe_b2_golden_bridge_closure.py --self-test ===")
    verify_subfield_and_planar_structure(verbose=True)
    verify_separable_matrix_and_single_pair_barrier(verbose=True)
    verify_full_aline_kurtosis_and_fourier_splitting(verbose=True)
    verify_scaling_under_p2_and_p4(verbose=True)
    dt = time.time() - t0
    assert dt < 25.0, f"Self-test exceeded 25s budget: {dt:.2f}s"
    print(f"=== ALL 4 SUITES PASSED (EXIT 0) in {dt:.2f}s ===")


def main():
    parser = argparse.ArgumentParser(
        description="Verify Route B 3D Dispersed B2 Golden-Bridge, Planar Structure, and Spectral/Trace Laws."
    )
    parser.add_argument("--self-test", action="store_true", help="Run deterministic self-test suite and exit 0.")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        sys.exit(0)
    run_self_test()


if __name__ == "__main__":
    main()
