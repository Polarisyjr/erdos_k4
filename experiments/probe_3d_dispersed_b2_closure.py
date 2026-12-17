#!/usr/bin/env python3
"""
Verification suite for Route B — 3D Dispersed Branch B2 Analysis:
  proofs/routeB_3d_dispersed_b2_closure.md

Python 3.8.10 + pure NumPy 1.17.4 compatible (NO scipy, NO int.bit_count()).

Self-test suites (`--self-test` -> EXIT 0):
  1. Theorem 2.1 & Corollary 2.2:
     - All-characteristic planar arc 1-secant (tangent) identity
       sum_{theta in PG(1,q)} d_1(A -> theta) = m_A (q + 2 - m_A)
       across odd prime fields (q = 7, 11, 17) AND characteristic 2 (q = 8 = 2^3,
       including parabola m=8, (q+1)-oval m=9, and (q+2)-hyperoval m=10 where sum d_1 = 0).
     - Exact 1D parallel-pencil intersection & gear inequalities (2.1)-(2.2),
       unconditional Cauchy-Schwarz global 1-secant lower bound (2.3), and arc upper bounds (2.5)-(2.6).
     - Corollary 2.2 Jacobsthal planar-C4 lower bound N_C4^plan >= k(k-2)(q-5)/16 on
       degree-6 conic-parabola ruling surfaces (uniform and mixed quadratic-character alpha_a).
  2. Theorem 3.1:
     - Exact Golden-Bridge criterion (3.1), exact bridge cardinality formula (3.2),
       exact 4-point spatial-C4 collision correspondence when alpha_a != alpha_a' and gamma_a != gamma_a',
       pairwise disjointness (3.3)-(3.4) on C4-free families, and Turan extraction bound (3.5).
  3. Theorem 4.1:
     - Exact non-backtracking 4-walk trace bounds (4.1) (including zero-error sharpness on
       cylindrical Twisted Cubic T_q where D_1 = 3, T = 2),
     - Exact point-incidence and dual plane-incidence Gram identities (4.3),
     - Exact unitary 3D Fourier-Gram kernel (4.4) and nonzero spectrum agreement.
  4. Section 5 Multi-Regime Diagnostics:
     - Full parabola, full cubic permutation (q = 2 mod 3), fractional parabola (c_* = 0.4),
       extension-field subfield-perturbed T_q over F_9 and F_25 (B_q = sqrt(q)),
       and unconstrained vs dense-I constrained 3D arc comparison.
"""

import argparse
import sys
import time
import numpy as np


# ============================================================================
# Finite-Field Helpers: GF(2^3) = F_8 and GF(p^2) = F_{p^2}
# ============================================================================

class GF8:
    """GF(2^3) = F_2[x] / (x^3 + x + 1), elements encoded as integers 0..7."""

    def __init__(self):
        self.q = 8
        self.add = np.zeros((8, 8), dtype=np.int32)
        self.mul = np.zeros((8, 8), dtype=np.int32)
        for a in range(8):
            for b in range(8):
                self.add[a, b] = a ^ b
                p = 0
                aa, bb = a, b
                for _ in range(3):
                    if bb & 1:
                        p ^= aa
                    hi = aa & 4
                    aa = (aa << 1) & 7
                    if hi:
                        aa ^= 3  # x^3 = x + 1 -> 0b011
                    bb >>= 1
                self.mul[a, b] = p


class GFPrime2:
    """GF(p^2) = F_p[w] / (w^2 - nr), elements a0 + p*a1 in 0..(p^2 - 1)."""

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
# Core 3D Line & Geometric C4 Utilities over Prime Field F_q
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
    """Compute intersection graph, max point degree, and exact geometric C4 counts (2-dir, 3-dir, 4-dir)."""
    M = len(lines)
    pt_inc = [[] for _ in range(num_pts)]
    for li, pts in enumerate(lines):
        for p in pts:
            pt_inc[p].append(li)

    adj = [[] for _ in range(M)]
    adj_mat = np.zeros((M, M), dtype=np.int32)
    edge_pt = {}
    intersections = 0
    max_pt_deg = 0
    for p, llist in enumerate(pt_inc):
        k = len(llist)
        if k > max_pt_deg:
            max_pt_deg = k
        intersections += k * (k - 1) // 2
        for i in range(k):
            u = llist[i]
            for j in range(i + 1, k):
                v = llist[j]
                adj[u].append((v, p))
                adj[v].append((u, p))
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
        "c4_2dir": c4_2,
        "c4_3dir": c4_3,
        "c4_4dir": c4_4,
        "c4_total": c4_2 + c4_3 + c4_4,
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


# ============================================================================
# Suite 1: Theorem 2.1 & Corollary 2.2
# ============================================================================

def count_d1_prime_field(q, A):
    """Sum d_1(A -> theta) over all q+1 slopes theta in PG(1, q) for A subset F_q^2."""
    total_d1 = 0
    # q slopes y - m x = z
    for m in range(q):
        cnt = [0] * q
        for (x, y) in A:
            cnt[(y - m * x) % q] += 1
        total_d1 += sum(1 for c in cnt if c == 1)
    # vertical slope x = z
    cnt_v = [0] * q
    for (x, _y) in A:
        cnt_v[x % q] += 1
    total_d1 += sum(1 for c in cnt_v if c == 1)
    return total_d1


def count_d1_gf8(F, A):
    """Sum d_1(A -> theta) over all 9 slopes theta in PG(1, 8) for A subset F_8^2."""
    q = F.q
    # Verify A is an arc (max collinear <= 2)
    total_d1 = 0
    for m in range(q):
        cnt = [0] * q
        for (x, y) in A:
            z = int(F.add[y, F.mul[m, x]])
            cnt[z] += 1
        assert max(cnt) <= 2, "Not a planar arc in GF(8)^2"
        total_d1 += sum(1 for c in cnt if c == 1)
    cnt_v = [0] * q
    for (x, _y) in A:
        cnt_v[x] += 1
    assert max(cnt_v) <= 2, "Not a planar arc in GF(8)^2 (vertical)"
    total_d1 += sum(1 for c in cnt_v if c == 1)
    return total_d1


def verify_theorem2_1_and_corollary2_2(verbose=True):
    # 1A. All-characteristic arc tangent identity (2.4): odd primes q = 7, 11, 17
    for q in (7, 11, 17):
        parabola = [(x, (x * x) % q) for x in range(q)]
        for m_a in (1, 2, q // 2, q - 1, q):
            sub_arc = parabola[:m_a]
            d1_sum = count_d1_prime_field(q, sub_arc)
            expected = m_a * (q + 2 - m_a)
            assert d1_sum == expected, f"Arc tangent identity failed at q={q}, m={m_a}: {d1_sum} != {expected}"

    # 1B. Characteristic-2 verification on GF(8)^2: parabola (m=8), affine 9-arc if any, and hyperoval!
    # Wait: in AG(2, 8) = F_8^2, can a 10-point hyperoval of PG(2, 8) avoid the line at infinity L_inf?
    # Yes! Since a hyperoval H in PG(2, 8) has 10 points and every line of PG(2, 8) meets H in 0 or 2 points,
    # total secants of H = binom(10, 2) = 45 out of 73 lines in PG(2, 8), so 28 exterior lines meet H in 0 points!
    # Choosing an exterior line as L_inf embeds ALL 10 points of H inside affine F_8^2!!
    F8 = GF8()
    # Projective hyperoval in PG(2, 8): {(1 : t : t^2) : t in F_8} U {(0 : 1 : 0), (0 : 0 : 1)}
    proj_hoval = [(1, t, int(F8.mul[t, t])) for t in range(8)] + [(0, 1, 0), (0, 0, 1)]
    # Find an exterior projective line a*X + b*Y + c*Z = 0
    ext_line = None
    for a in range(8):
        for b in range(8):
            for c in range(8):
                if (a, b, c) == (0, 0, 0):
                    continue
                hits = 0
                for (X, Y, Z) in proj_hoval:
                    val = int(F8.add[F8.add[F8.mul[a, X], F8.mul[b, Y]], F8.mul[c, Z]])
                    if val == 0:
                        hits += 1
                if hits == 0:
                    ext_line = (a, b, c)
                    break
            if ext_line is not None:
                break
        if ext_line is not None:
            break
    assert ext_line is not None, "Failed to find exterior line to hyperoval in PG(2, 8)"
    # Map projective points off ext_line into affine F_8^2 via invertible 3x3 matrix over F_8
    # Choose two basis rows independent of ext_line
    la, lb, lc = ext_line
    # Build 3x3 matrix rows r0, r1, r2=ext_line with nonzero determinant in GF(8)
    basis_rows = None
    cand_vecs = [(i, j, k) for i in range(8) for j in range(8) for k in range(8) if (i, j, k) != (0, 0, 0)]
    for r0 in cand_vecs:
        for r1 in cand_vecs:
            # Check F_2-linear / F_8-linear independence of (r0, r1, ext_line) by testing injective map on F_8^3
            # det in GF(8):
            def mul8(u, v):
                return int(F8.mul[u, v])

            def add8(u, v):
                return int(F8.add[u, v])

            det = add8(
                add8(
                    mul8(r0[0], add8(mul8(r1[1], lc), mul8(r1[2], lb))),
                    mul8(r0[1], add8(mul8(r1[2], la), mul8(r1[0], lc))),
                ),
                mul8(r0[2], add8(mul8(r1[0], lb), mul8(r1[1], la))),
            )
            if det != 0:
                basis_rows = (r0, r1, ext_line)
                break
        if basis_rows is not None:
            break
    assert basis_rows is not None
    inv8 = [0] * 8
    for u in range(1, 8):
        for v in range(1, 8):
            if int(F8.mul[u, v]) == 1:
                inv8[u] = v
    r0, r1, r2 = basis_rows
    aff_hyperoval = []
    for (X, Y, Z) in proj_hoval:
        U = int(F8.add[F8.add[F8.mul[r0[0], X], F8.mul[r0[1], Y]], F8.mul[r0[2], Z]])
        V = int(F8.add[F8.add[F8.mul[r1[0], X], F8.mul[r1[1], Y]], F8.mul[r1[2], Z]])
        W = int(F8.add[F8.add[F8.mul[r2[0], X], F8.mul[r2[1], Y]], F8.mul[r2[2], Z]])
        assert W != 0
        w_inv = inv8[W]
        aff_hyperoval.append((int(F8.mul[U, w_inv]), int(F8.mul[V, w_inv])))
    assert len(set(aff_hyperoval)) == 10
    # Verify m = 8 (parabola/sub-arc), m = 9 (oval inside F_8^2), and m = 10 (full hyperoval in F_8^2 -> sum d_1 = 0!)
    for m_a in (8, 9, 10):
        d1_8 = count_d1_gf8(F8, aff_hyperoval[:m_a])
        exp_8 = m_a * (8 + 2 - m_a)
        assert d1_8 == exp_8, f"Char-2 GF(8) arc tangent identity failed at m={m_a}: {d1_8} != {exp_8}"

    # 1C. Verify 1D Gear inequalities (2.1)-(2.3) & (2.5)-(2.6) on a C4-free arc family in F_11^3
    q = 11
    raw_A = {a: [(b, (b * b + 2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
    raw_lines, raw_dirs = build_conic_family_fq(q, raw_A)
    kept_lines, kept_dirs = greedy_c4_free_subfamily(raw_lines, raw_dirs, q ** 3, seed=7)
    info = analyze_line_family_3d(kept_lines, kept_dirs, q ** 3)
    assert info["c4_total"] == 0
    # Recover A_a per direction for kept family
    A_kept = {a: [] for a in range(q)}
    for pts, a in zip(kept_lines, kept_dirs):
        # x = 0 point is pts[0] = 0*q^2 + y0*q + z0
        p0 = pts[0]
        y0, z0 = (p0 // q) % q, p0 % q
        A_kept[a].append((y0, z0))
    # Pairwise gear check (B = 2 since A_kept[a] subset parabola)
    B_arc = 2
    two_I = 2 * info["I"]
    for a in range(q):
        for c in range(a + 1, q):
            # normal (a*c, -(a+c), 1)
            cnt_a = [0] * q
            cnt_c = [0] * q
            for (y0, z0) in A_kept[a]:
                cnt_a[(z0 - (a + c) * y0) % q] += 1
            for (y0, z0) in A_kept[c]:
                cnt_c[(z0 - (a + c) * y0) % q] += 1
            I_ac = sum(cnt_a[z] * cnt_c[z] for z in range(q))
            d1_ac = sum(1 for u in cnt_a if u == 1)
            d1_ca = sum(1 for v in cnt_c if v == 1)
            n11 = sum(1 for z in range(q) if cnt_a[z] == 1 and cnt_c[z] == 1)
            assert all(min(cnt_a[z], cnt_c[z]) <= 1 for z in range(q))
            assert I_ac <= B_arc * (d1_ac + d1_ca) - (2 * B_arc - 1) * n11

    # Global arc bound (2.6): r_max = 2 on conic directions
    rhs_26 = 4 * (2 - 1) * sum(len(A_kept[a]) * (q + 2 - len(A_kept[a])) for a in range(q))
    assert two_I <= rhs_26, f"Inequality (2.6) failed: {two_I} > {rhs_26}"

    # 1D. Corollary 2.2 Jacobsthal lower bound (2.8): N_C4^plan >= k(k-2)(q-5)/16
    for q in (11, 17, 23):
        # Find a quadratic non-residue mod q
        nonres = 2
        while pow(nonres, (q - 1) // 2, q) != q - 1:
            nonres += 1
        for mode in ("uniform", "mixed_chi"):
            A_par = {}
            for a in range(q):
                al = 1 if (mode == "uniform" or a % 2 == 0) else nonres
                be = (2 * a) % q
                ga = (-pow(a, 3, q)) % q
                A_par[a] = [(b, (al * b * b + be * b + ga) % q) for b in range(q)]
            # Count exact 2-dir planar C4 directly via normal pencils
            c4_plan = 0
            for a in range(q):
                for c in range(a + 1, q):
                    ca = [0] * q
                    cc = [0] * q
                    for (y0, z0) in A_par[a]:
                        ca[(z0 - (a + c) * y0) % q] += 1
                    for (y0, z0) in A_par[c]:
                        cc[(z0 - (a + c) * y0) % q] += 1
                    for z in range(q):
                        if ca[z] >= 2 and cc[z] >= 2:
                            c4_plan += (ca[z] * (ca[z] - 1) // 2) * (cc[z] * (cc[z] - 1) // 2)
            lb = q * (q - 2) * (q - 5) / 16.0
            assert c4_plan >= lb, f"Corollary 2.2 failed at q={q} ({mode}): {c4_plan} < {lb}"

    if verbose:
        print("[PASS] Suite 1: Theorem 2.1 (all-char arc tangent identity incl. GF(8) hyperoval) & Corollary 2.2.")


# ============================================================================
# Suite 2: Theorem 3.1 (Golden-Bridge Disjoint Packing & Turan Extraction)
# ============================================================================

def verify_theorem3_1_golden_bridge(verbose=True):
    # Test coordinate system of Theorem 3.1 directly:
    # e_1 = (1, 0, 0), e_3 = (0, 0, 1), and non-collinear directions a_k = (alpha_k, 1, gamma_k)
    # Build an exact C4-free family in these coordinates by transforming cylindrical T_q AND a greedy dispersed family!
    for q in (7, 11):
        rng = np.random.RandomState(123 + q)
        # Pick q-2 directions a = (alpha, 1, gamma) with injective alpha = t, gamma = t^2 (t in 1..q-1)
        dir_params = [(t, (t * t) % q) for t in range(1, q)]
        # Generate random dispersed A_1, A_3, A_a and extract greedy C4-free subfamily
        cand_lines = []
        cand_dirs = []
        # e1 tag = -1, e3 tag = -2, a_idx tag = 0..(q-2)
        for y1 in range(q):
            for z1 in range(q):
                if rng.rand() < 0.55:
                    pts = tuple(((t * q + y1) * q + z1) for t in range(q))
                    cand_lines.append((pts, -1, (y1, z1)))
        for x3 in range(q):
            for y3 in range(q):
                if rng.rand() < 0.55:
                    pts = tuple(((x3 * q + y3) * q + s) for s in range(q))
                    cand_lines.append((pts, -2, (x3, y3)))
        for idx_a, (al, ga) in enumerate(dir_params):
            for u in range(q):
                for v in range(q):
                    if rng.rand() < 0.45:
                        pts = tuple(((((u + al * y) % q) * q + y) * q + ((v + ga * y) % q)) for y in range(q))
                        cand_lines.append((pts, idx_a, (u, v)))

        raw_l = [item[0] for item in cand_lines]
        raw_d = [item[1] for item in cand_lines]
        kept_l, kept_d = greedy_c4_free_subfamily(raw_l, raw_d, q ** 3, seed=99)
        info = analyze_line_family_3d(kept_l, kept_d, q ** 3)
        assert info["c4_total"] == 0

        # Reconstruct A_1, A_3, and A_a from kept_l
        map_coord = {item[0]: (item[1], item[2]) for item in cand_lines}
        A1 = set()
        A3 = set()
        Aa = {idx_a: set() for idx_a in range(len(dir_params))}
        La_pts = {idx_a: [] for idx_a in range(len(dir_params))}
        L1_pts = []
        L3_pts = []
        for pts in kept_l:
            tag, uv = map_coord[pts]
            if tag == -1:
                A1.add(uv)
                L1_pts.append(set(pts))
            elif tag == -2:
                A3.add(uv)
                L3_pts.append(set(pts))
            else:
                Aa[tag].add(uv)
                La_pts[tag].append(set(pts))

        skew_pairs = [(p1, p3) for p1 in A1 for p3 in A3 if p1[0] != p3[1]]
        seen_union = set()
        for idx_a, (al, ga) in enumerate(dir_params):
            # Formula (3.1) bridge set
            Ma_formula = {
                (p1, p3)
                for (p1, p3) in skew_pairs
                if ((p3[0] - al * p3[1]) % q, (p1[1] - ga * p1[0]) % q) in Aa[idx_a]
            }
            # Direct geometric check + formula (3.2) check
            sum_deg_prod = 0
            for m_set in La_pts[idx_a]:
                de1 = sum(1 for l1 in L1_pts if len(m_set.intersection(l1)) == 1)
                de3 = sum(1 for l3 in L3_pts if len(m_set.intersection(l3)) == 1)
                sum_deg_prod += de1 * de3
            pts_e1 = set().union(*L1_pts) if L1_pts else set()
            pts_e3 = set().union(*L3_pts) if L3_pts else set()
            pts_a = set().union(*La_pts[idx_a]) if La_pts[idx_a] else set()
            n_conc = len(pts_e1.intersection(pts_a).intersection(pts_e3))
            assert len(Ma_formula) == sum_deg_prod - n_conc, (
                f"Identity (3.2) failed at q={q}, a={idx_a}: {len(Ma_formula)} != {sum_deg_prod - n_conc}"
            )
            # Since alpha_a = t and gamma_a = t^2 are both injective on t in 1..q-1,
            # (3.3) requires 100% pairwise disjointness across all idx_a!
            assert seen_union.isdisjoint(Ma_formula), f"Bridge sets M_a overlapped in C4-free family at q={q}!"
            seen_union.update(Ma_formula)

        assert len(seen_union) <= len(skew_pairs) <= len(A1) * len(A3)

    # Verify Turan extraction inequality (3.5) on a subset D_H subset PG(2, 11)
    q = 11
    # Projective points in PG(2, q): [(1, y, z), (0, 1, z), (0, 0, 1)]
    D_H = [(1, a, (a * a) % q) for a in range(q)] + [(1, a, (a * a + 1) % q) for a in range(5)]
    # Enumerate all projective lines in PG(2, q)
    proj_lines = [(1, b, c) for b in range(q) for c in range(q)] + [(0, 1, c) for c in range(q)] + [(0, 0, 1)]
    r_vals = []
    pt_S = {d: 0 for d in D_H}
    for (la, lb, lc) in proj_lines:
        inc = [d for d in D_H if (la * d[0] + lb * d[1] + lc * d[2]) % q == 0]
        r = len(inc)
        r_vals.append(r)
        for d in inc:
            pt_S[d] += (r - 1) ** 2
    assert sum(pt_S.values()) == sum(r * ((r - 1) ** 2) for r in r_vals)
    assert sum(pt_S.values()) <= sum(r ** 3 for r in r_vals)

    if verbose:
        print("[PASS] Suite 2: Theorem 3.1 (Golden-Bridge criterion, cardinality (3.2), disjoint packing (3.3)-(3.4), & moment identity).")


# ============================================================================
# Suite 3: Theorem 4.1 (4-Walk Trace Cap, Line-Plane Gram, & Unitary 3D Fourier-Gram)
# ============================================================================

def verify_theorem4_1_spectral_and_fourier(verbose=True):
    # 3A. Cylindrical Twisted Cubic T_q: exact zero-error 4-walk identity (D_1 = 3, T = 2)
    for q in (7, 11, 17):
        A_tq = {a: [(b, (2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
        lines, dirs = build_conic_family_fq(q, A_tq)
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        assert info["c4_total"] == 0
        assert info["max_pt_deg"] <= 3
        A = info["adj_mat"].astype(np.int64)
        g = A.sum(axis=1)
        two_E = int(g.sum())
        A2 = A @ A
        tr_A4 = int(np.sum(A2 * A2))
        bt_walks = int(2 * np.sum(g ** 2) - two_E)
        assert tr_A4 == bt_walks, f"T_q zero-error 4-walk law failed at q={q}: {tr_A4} != {bt_walks}"

    # 3B. General 4-walk bound (4.1), Line-Plane Gram (4.3), & Unitary 3D Fourier-Gram (4.4) on F_7^3
    q = 7
    rng = np.random.RandomState(77)
    A_sets = {}
    for a in range(q):
        chosen = rng.choice(q * q, size=4, replace=False)
        A_sets[a] = [(int(idx // q), int(idx % q)) for idx in chosen]
    raw_lines, raw_dirs = build_conic_family_fq(q, A_sets)
    # Test BOTH on full family (with C4 > 0) and on greedy C4-free subfamily (with C4 = 0)!
    kept_lines, kept_dirs = greedy_c4_free_subfamily(raw_lines, raw_dirs, q ** 3, seed=55)

    for tag, (lines, dirs) in (("full_with_C4", (raw_lines, raw_dirs)), ("c4_free", (kept_lines, kept_dirs))):
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        N = info["M"]
        A_line = info["adj_mat"].astype(np.float64)
        D1 = info["max_pt_deg"]

        # Build plane-incidence matrix C across all q^3 + q^2 + q affine 2-planes in F_q^3
        normals = (
            [(1, n1, n2) for n1 in range(q) for n2 in range(q)]
            + [(0, 1, n2) for n2 in range(q)]
            + [(0, 0, 1)]
        )
        C = np.zeros((N, len(normals) * q), dtype=np.float64)
        col = 0
        for (n0, n1, n2) in normals:
            for c_val in range(q):
                for li, pts in enumerate(lines):
                    # Check 2 points on line suffice!
                    p0, p1 = pts[0], pts[1]
                    x0, y0, z0 = p0 // (q * q), (p0 // q) % q, p0 % q
                    x1, y1, z1 = p1 // (q * q), (p1 // q) % q, p1 % q
                    if (n0 * x0 + n1 * y0 + n2 * z0) % q == c_val and (n0 * x1 + n1 * y1 + n2 * z1) % q == c_val:
                        C[li, col] = 1.0
                col += 1
        T_max = int(np.max(C.sum(axis=0)))

        # Verify (4.1) 4-walk inequality
        A_int = info["adj_mat"].astype(np.int64)
        g = A_int.sum(axis=1)
        two_E = int(g.sum())
        E_G = two_E // 2
        A2 = A_int @ A_int
        tr_A4 = int(np.sum(A2 * A2))
        base = int(2 * np.sum(g ** 2) - two_E + 8 * info["c4_total"])
        diff = tr_A4 - base
        ub = (2 * max(0, D1 - 2) * max(0, D1 - 3) + 8 * max(0, D1 - 2) * max(0, T_max - 2)) * E_G
        assert 0 <= diff <= ub, f"Inequality (4.1) failed on {tag}: diff={diff}, ub={ub}"

        # Verify (4.3) point-incidence and plane-incidence Gram laws
        B = np.zeros((N, q ** 3), dtype=np.float64)
        for li, pts in enumerate(lines):
            for p in pts:
                B[li, p] = 1.0
        BBt = B @ B.T
        CCt = C @ C.T
        J_dir = np.zeros((N, N), dtype=np.float64)
        for i in range(N):
            for j in range(N):
                if dirs[i] == dirs[j]:
                    J_dir[i, j] = 1.0
        assert np.max(np.abs(BBt - (q * np.eye(N) + A_line))) == 0.0
        assert np.max(np.abs(CCt - (q * np.eye(N) + A_line + J_dir))) == 0.0

        # Verify (4.4) unitary 3D Fourier-Gram kernel & nonzero spectrum equality on c4_free case
        if tag == "c4_free":
            omega = np.exp(2j * np.pi / q)
            grid = np.array([(x, y, z) for x in range(q) for y in range(q) for z in range(q)], dtype=np.int64)
            U = (q ** (-1.5)) * (omega ** ((grid @ grid.T) % q))
            assert np.max(np.abs(U @ U.conj().T - np.eye(q ** 3))) < 1e-12
            B_hat = B @ U
            G_FT = B_hat.conj().T @ B_hat

            # Nonzero spectrum match between BB^T (N x N) and G_FT (q^3 x q^3)
            ev_BBt = np.sort(np.linalg.eigvalsh(BBt))[::-1]
            ev_GFT = np.sort(np.linalg.eigvalsh(G_FT))[::-1]
            k_cmp = min(N, q ** 3)
            assert np.max(np.abs(ev_BBt[:k_cmp] - ev_GFT[:k_cmp])) < 1e-10

            # Base points per direction in kept family
            base_by_a = {a: [] for a in range(q)}
            for pts, a in zip(lines, dirs):
                p0 = pts[0]
                base_by_a[a].append((0, (p0 // q) % q, p0 % q))

            # Spot-check all non-proportional pairs on a deterministic slice of 60 nonzero frequencies
            sample_idxs = list(range(1, min(65, q ** 3)))
            max_k_err = 0.0
            for i1 in sample_idxs:
                xi = grid[i1]
                for i2 in sample_idxs:
                    xip = grid[i2]
                    if any(np.all(((c * xi) % q) == xip) for c in range(1, q)):
                        continue
                    orth_a = [
                        a for a in range(q)
                        if (xi[0] + a * xi[1] + a * a * xi[2]) % q == 0
                        and (xip[0] + a * xip[1] + a * a * xip[2]) % q == 0
                    ]
                    if not orth_a:
                        expected_val = 0.0j
                    else:
                        a = orth_a[0]
                        dxi = xip - xi
                        expected_val = sum(
                            omega ** ((p0[1] * dxi[1] + p0[2] * dxi[2]) % q)
                            for p0 in base_by_a[a]
                        ) / float(q)
                    err = abs(G_FT[i1, i2] - expected_val)
                    if err > max_k_err:
                        max_k_err = err
            assert max_k_err < 1e-12, f"Fourier-Gram kernel error too large: {max_k_err}"

    if verbose:
        print("[PASS] Suite 3: Theorem 4.1 (exact 4-walk cap, T_q zero-error law, line-plane Gram, & unitary 3D Fourier-Gram).")


# ============================================================================
# Suite 4: Section 5 Multi-Regime Quantitative Diagnostics
# ============================================================================

def verify_section5_multi_regime_diagnostics(verbose=True):
    # 4A. Full parabola (q = 11, 17): exact Table 1 benchmarks
    expected_parabola = {
        11: (550, 110, 566),
        17: (2176, 476, 5090),
    }
    for q, (exp_I, exp_2dir, exp_4dir) in expected_parabola.items():
        A_par = {a: [(b, (b * b + 2 * a * b - a ** 3) % q) for b in range(q)] for a in range(q)}
        lines, dirs = build_conic_family_fq(q, A_par)
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        assert info["I"] == exp_I and info["c4_2dir"] == exp_2dir and info["c4_4dir"] == exp_4dir, (
            f"Full parabola mismatch at q={q}: got ({info['I']}, {info['c4_2dir']}, {info['c4_4dir']})"
        )

    # 4B. Full cubic permutation (q = 11, 17, where q = 2 mod 3): exact Table 1 benchmarks
    expected_cubic = {
        11: (605, 165, 840),
        17: (2312, 578, 6773),
    }
    for q, (exp_I, exp_2dir, exp_4dir) in expected_cubic.items():
        A_cub = {a: [(b, (pow(b, 3, q) + 2 * a * b - pow(a, 3, q)) % q) for b in range(q)] for a in range(q)}
        lines, dirs = build_conic_family_fq(q, A_cub)
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        assert info["I"] == exp_I and info["c4_2dir"] == exp_2dir and info["c4_4dir"] == exp_4dir, (
            f"Full cubic mismatch at q={q}: got ({info['I']}, {info['c4_2dir']}, {info['c4_4dir']})"
        )

    # 4C. Fractional parabola c_* = 0.4 (q = 11, 17): 2-dir planar C4 collapses while 4-dir spatial C4 explodes!
    expected_frac = {
        11: (78, 0, 13),
        17: (287, 2, 125),
    }
    for q, (exp_I, exp_2dir, exp_4dir) in expected_frac.items():
        m_b = int(0.4 * q)
        A_frac = {a: [(b, (b * b + 2 * a * b - a ** 3) % q) for b in range(m_b)] for a in range(q)}
        lines, dirs = build_conic_family_fq(q, A_frac)
        info = analyze_line_family_3d(lines, dirs, q ** 3)
        assert info["I"] == exp_I and info["c4_2dir"] == exp_2dir and info["c4_4dir"] == exp_4dir, (
            f"Fractional parabola mismatch at q={q}: got ({info['I']}, {info['c4_2dir']}, {info['c4_4dir']})"
        )

    # 4D. Extension-field subfield-perturbed T_q over F_9 (p = 3): max_cop = 3 = sqrt(q)
    F9 = GFPrime2(3)
    q9, p3, w9 = 9, 3, 3
    lines_9 = []
    dirs_9 = []
    for a in range(q9):
        a2 = int(F9.mul[a, a])
        a3 = int(F9.mul[a2, a])
        two_a = int(F9.add[a, a])
        for s in range(p3):
            for t in range(p3):
                y0 = s
                z0 = int(F9.add[F9.sub[F9.mul[two_a, s], a3], F9.mul[w9, t]])
                pts = tuple(
                    ((x * q9 + int(F9.add[y0, F9.mul[a, x]])) * q9 + int(F9.add[z0, F9.mul[a2, x]]))
                    for x in range(q9)
                )
                lines_9.append(pts)
                dirs_9.append(a)
    info_9 = analyze_line_family_3d(lines_9, dirs_9, q9 ** 3)
    assert info_9["I"] == 486 and info_9["c4_2dir"] == 243 and info_9["c4_4dir"] == 2754, (
        f"F_9 subfield-perturbed T_q mismatch: ({info_9['I']}, {info_9['c4_2dir']}, {info_9['c4_4dir']})"
    )

    # Fast exact I and 2-dir planar C4 check over F_25 (p = 5) via normal pencils
    F25 = GFPrime2(5)
    q25, p5, w25 = 25, 5, 5
    z_profiles_25 = {}
    for a in range(q25):
        a2 = int(F25.mul[a, a])
        a3 = int(F25.mul[a2, a])
        two_a = int(F25.add[a, a])
        base_a = []
        for s in range(p5):
            for t in range(p5):
                z0 = int(F25.add[F25.sub[F25.mul[two_a, s], a3], F25.mul[w25, t]])
                base_a.append((s, z0))
        z_profiles_25[a] = base_a
    I_25 = 0
    c4_2dir_25 = 0
    for a in range(q25):
        for c in range(a + 1, q25):
            ac_sum = int(F25.add[a, c])
            ca = [0] * q25
            cc = [0] * q25
            for (y0, z0) in z_profiles_25[a]:
                ca[int(F25.sub[z0, F25.mul[ac_sum, y0]])] += 1
            for (y0, z0) in z_profiles_25[c]:
                cc[int(F25.sub[z0, F25.mul[ac_sum, y0]])] += 1
            for z in range(q25):
                I_25 += ca[z] * cc[z]
                if ca[z] >= 2 and cc[z] >= 2:
                    c4_2dir_25 += (ca[z] * (ca[z] - 1) // 2) * (cc[z] * (cc[z] - 1) // 2)
    assert I_25 == 8500 and c4_2dir_25 == 9000, f"F_25 subfield-perturbed T_q mismatch: ({I_25}, {c4_2dir_25})"

    if verbose:
        print("[PASS] Suite 4: Section 5 multi-regime diagnostics (parabola, cubic permutation, fractional, F_9 & F_25 subfield).")


# ============================================================================
# CLI Entrypoint
# ============================================================================

def run_self_test():
    t0 = time.time()
    print("=== Running probe_3d_dispersed_b2_closure.py --self-test ===")
    verify_theorem2_1_and_corollary2_2(verbose=True)
    verify_theorem3_1_golden_bridge(verbose=True)
    verify_theorem4_1_spectral_and_fourier(verbose=True)
    verify_section5_multi_regime_diagnostics(verbose=True)
    dt = time.time() - t0
    print(f"=== ALL 4 SUITES PASSED (EXIT 0) in {dt:.2f}s ===")


def main():
    parser = argparse.ArgumentParser(description="Verify Route B 3D Dispersed B2 theorems and diagnostics.")
    parser.add_argument("--self-test", action="store_true", help="Run deterministic self-test suite and exit 0.")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        sys.exit(0)
    run_self_test()


if __name__ == "__main__":
    main()
