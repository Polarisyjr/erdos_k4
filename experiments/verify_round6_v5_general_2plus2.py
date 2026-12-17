#!/usr/bin/env python3
"""Independent standard-library verification for proofs/round6_v5_general_2plus2_power_saving.md.

Usage:
    python3 experiments/verify_round6_v5_general_2plus2.py --self-test
"""

from __future__ import annotations

import argparse
import cmath
import math
import random
import sys
import time


class GFq:
    """Explicit arithmetic over odd finite fields F_{p^r} using standard library only."""

    def __init__(self, p: int, mod_poly: tuple[int, ...]):
        assert p % 2 == 1 and p >= 3
        self.p = p
        self.r = len(mod_poly) - 1
        assert self.r >= 1 and mod_poly[-1] == 1
        self.mod_poly = mod_poly
        self.q = p ** self.r

        self.elems: list[tuple[int, ...]] = []
        for idx in range(self.q):
            coeffs = []
            tmp = idx
            for _ in range(self.r):
                coeffs.append(tmp % p)
                tmp //= p
            self.elems.append(tuple(coeffs))
        self.to_idx = {e: i for i, e in enumerate(self.elems)}
        self.zero = 0
        self.one = self.to_idx[(1,) + (0,) * (self.r - 1)]
        self.two = self.to_idx[(2 % p,) + (0,) * (self.r - 1)]

        self.add_tbl = [[0] * self.q for _ in range(self.q)]
        self.sub_tbl = [[0] * self.q for _ in range(self.q)]
        self.neg_tbl = [0] * self.q
        self.mul_tbl = [[0] * self.q for _ in range(self.q)]
        for i, a in enumerate(self.elems):
            self.neg_tbl[i] = self.to_idx[tuple((-c) % p for c in a)]
            for j, b in enumerate(self.elems):
                self.add_tbl[i][j] = self.to_idx[tuple((a[k] + b[k]) % p for k in range(self.r))]
                self.sub_tbl[i][j] = self.to_idx[tuple((a[k] - b[k]) % p for k in range(self.r))]
                prod = [0] * (2 * self.r - 1)
                for k1 in range(self.r):
                    for k2 in range(self.r):
                        prod[k1 + k2] = (prod[k1 + k2] + a[k1] * b[k2]) % p
                for deg in range(2 * self.r - 2, self.r - 1, -1):
                    coeff = prod[deg]
                    if coeff:
                        shift = deg - self.r
                        for k in range(self.r + 1):
                            prod[shift + k] = (prod[shift + k] - coeff * mod_poly[k]) % p
                self.mul_tbl[i][j] = self.to_idx[tuple(prod[: self.r])]

        self.inv_tbl = [0] * self.q
        for i in range(1, self.q):
            for j in range(1, self.q):
                if self.mul_tbl[i][j] == self.one:
                    self.inv_tbl[i] = j
                    break
            assert self.inv_tbl[i] != 0

        self.tr_tbl = [0] * self.q
        for i in range(self.q):
            acc = 0
            cur = i
            for _ in range(self.r):
                acc = self.add_tbl[acc][cur]
                pw = self.one
                base = cur
                e = p
                while e > 0:
                    if e & 1:
                        pw = self.mul_tbl[pw][base]
                    base = self.mul_tbl[base][base]
                    e >>= 1
                cur = pw
            tup = self.elems[acc]
            assert all(c == 0 for c in tup[1:])
            self.tr_tbl[i] = tup[0]

        self.gen = None
        for cand in range(1, self.q):
            seen = set()
            cur = self.one
            for _ in range(self.q - 1):
                seen.add(cur)
                cur = self.mul_tbl[cur][cand]
            if len(seen) == self.q - 1:
                self.gen = cand
                break
        assert self.gen is not None

        self.dlog = [-1] * self.q
        cur = self.one
        for k in range(self.q - 1):
            self.dlog[cur] = k
            cur = self.mul_tbl[cur][self.gen]

    def add(self, a: int, b: int) -> int:
        return self.add_tbl[a][b]

    def sub(self, a: int, b: int) -> int:
        return self.sub_tbl[a][b]

    def neg(self, a: int) -> int:
        return self.neg_tbl[a]

    def mul(self, a: int, b: int) -> int:
        return self.mul_tbl[a][b]

    def inv(self, a: int) -> int:
        assert a != 0
        return self.inv_tbl[a]

    def div(self, a: int, b: int) -> int:
        return self.mul_tbl[a][self.inv(b)]


def make_odd_field(q: int) -> GFq:
    prime_set = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}
    if q in prime_set:
        return GFq(q, (0, 1))
    if q == 9:
        # X^2 + 1 irreducible over F_3
        return GFq(3, (1, 0, 1))
    if q == 25:
        # X^2 + 2 irreducible over F_5 (-2 = 3 is non-square mod 5)
        return GFq(5, (2, 0, 1))
    if q == 27:
        # X^3 + 2X + 1 irreducible over F_3
        return GFq(3, (1, 2, 0, 1))
    raise ValueError("Unsupported field size q={}".format(q))


def popcount(x: int) -> int:
    return bin(x).count("1")


def cayley_generators(F: GFq) -> list[tuple[int, int]]:
    q = F.q
    minus_one = F.neg(F.one)
    gamma = []
    for delta in range(q):
        if delta in (0, F.one, minus_one):
            continue
        num = F.add(F.one, delta)
        den = F.sub(F.one, delta)
        gamma.append((delta, F.div(num, den)))
    return gamma


def suite1_4d_geometry_gauge_and_psi() -> None:
    """Verify Lemma 1.1 (Phi_{X_0}) and Lemma 2.1 (Psi_{s_1 -> s_2}) in 4D over q in {5, 7, 9}."""
    print("[Suite 1] Testing 4D v5 geometry, gauge automorphism Phi_{X_0}, and Psi closure...")
    expected_tuples = {5: 160, 7: 1008, 9: 3456}

    for q in (5, 7, 9):
        F = make_odd_field(q)

        def line_pts(a: int, b: int, d: int, e: int) -> list[tuple[int, int, int, int]]:
            a2 = F.mul(a, a)
            return [
                (
                    x,
                    F.add(F.mul(a, x), b),
                    F.add(F.mul(a2, x), d),
                    F.add(F.mul(b, x), e),
                )
                for x in range(q)
            ]

        def L_s_params(s: int, x: int, m: int) -> tuple[int, int, int, int]:
            b = F.mul(F.sub(s, m), x)
            d = F.mul(F.sub(F.mul(s, s), F.mul(m, m)), x)
            e = F.neg(F.mul(b, x))
            return (m, b, d, e)

        # Test Phi_{X_0} on basepoints and lines
        rng = random.Random(100 + q)
        basepoints = (
            [(x0, y0, z0, w0) for x0 in range(q) for y0 in range(q) for z0 in range(q) for w0 in range(q)]
            if q == 5
            else [tuple(rng.randrange(q) for _ in range(4)) for _ in range(40)]
        )
        sample_lines = [tuple(rng.randrange(q) for _ in range(4)) for _ in range(25)]
        for x0, y0, z0, w0 in basepoints:
            def phi(pt: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
                x, y, z, w = pt
                dx = F.sub(x, x0)
                dy = F.sub(y, y0)
                dz = F.sub(z, z0)
                term = F.sub(F.mul(x0, dy), F.mul(y0, dx))
                dw = F.sub(F.add(w, term), w0)
                return (dx, dy, dz, dw)

            assert phi((x0, y0, z0, w0)) == (0, 0, 0, 0)
            for a, b, d, e in sample_lines:
                a2 = F.mul(a, a)
                bp = F.sub(F.add(F.mul(a, x0), b), y0)
                dp = F.sub(F.add(F.mul(a2, x0), d), z0)
                ep = F.sub(F.add(F.add(F.mul(b, x0), e), F.mul(x0, bp)), w0)
                mapped = {phi(pt) for pt in line_pts(a, b, d, e)}
                target = set(line_pts(a, bp, dp, ep))
                assert mapped == target

        # Exhaustively test Psi_{s_1 -> s_2} over all valid (s_1, s_2, x_4, m)
        checked = 0
        for s1 in range(q):
            for s2 in range(q):
                if s1 == s2:
                    continue
                forbid_m = F.sub(F.mul(F.two, s1), s2)
                for x4 in range(1, q):
                    for m in range(q):
                        if m in (s1, s2, forbid_m):
                            continue
                        num = F.sub(F.add(m, s2), F.mul(F.two, s1))
                        den = F.sub(m, s2)
                        x2 = F.mul(F.div(num, den), x4)
                        m3 = F.sub(F.add(m, s2), s1)
                        assert x2 != 0 and m3 != s2

                        l1 = (s1, 0, 0, 0)
                        l2 = (s2, 0, 0, 0)
                        l3 = L_s_params(s2, x2, m3)
                        l4 = L_s_params(s1, x4, m)
                        assert len({l1, l2, l3, l4}) == 4

                        p1 = set(line_pts(*l1))
                        p2 = set(line_pts(*l2))
                        p3 = set(line_pts(*l3))
                        p4 = set(line_pts(*l4))
                        i12 = p1 & p2
                        i23 = p2 & p3
                        i34 = p3 & p4
                        i41 = p4 & p1
                        assert len(i12) == 1 and len(i23) == 1 and len(i34) == 1 and len(i41) == 1

                        v1 = next(iter(i12))
                        v2 = next(iter(i23))
                        v3 = next(iter(i34))
                        v4 = next(iter(i41))
                        assert len({v1, v2, v3, v4}) == 4
                        assert v1 == (0, 0, 0, 0)
                        assert v2[0] == x2 and v4[0] == x4
                        assert v3[0] == F.add(x2, x4)
                        assert v3[0] == F.mul(F.div(F.mul(F.two, F.sub(m, s1)), F.sub(m, s2)), x4)
                        checked += 1

        assert checked == expected_tuples[q]
        print("  q={:2d}: Phi_{{X_0}} gauge OK; all {:4d} Psi_{{s1->s2}} C_4 closures verified.".format(q, checked))


def enumerate_v5_host_and_c4s(p: int):
    """Build full v5 host over prime F_p and enumerate all unordered geometric quadrangles."""
    q = p
    n_pts = q ** 4
    n_lines = q ** 4

    def pt_id(x: int, y: int, z: int, w: int) -> int:
        return ((x * q + y) * q + z) * q + w

    def line_id(a: int, b: int, d: int, e: int) -> int:
        return ((a * q + b) * q + d) * q + e

    line_params: list[tuple[int, int, int, int]] = [None] * n_lines  # type: ignore[list-item]
    pt_lines: list[list[int]] = [[] for _ in range(n_pts)]
    for a in range(q):
        a2 = (a * a) % q
        for b in range(q):
            for d in range(q):
                for e in range(q):
                    lid = line_id(a, b, d, e)
                    line_params[lid] = (a, b, d, e)
                    for x in range(q):
                        pid = pt_id(x, (a * x + b) % q, (a2 * x + d) % q, (b * x + e) % q)
                        pt_lines[pid].append(lid)

    # Enumerate unordered C_4s (L1, L2, L3, L4) canonically via v5 §3 parameterization:
    # Each unordered C_4 has 8 cyclic orientations; collect unique 4-frozensets or cyclic tuples.
    # Direct incidence enumeration of 2-step paths from X1 to X3 with X1 < X3:
    line_pts_list: list[list[int]] = [[] for _ in range(n_lines)]
    for pid in range(n_pts):
        for lid in pt_lines[pid]:
            line_pts_list[lid].append(pid)

    c4_cycles: list[tuple[int, int, int, int]] = []
    seen_sets: set[frozenset[int]] = set()
    for x1 in range(n_pts):
        # Map endpoint x3 > x1 to list of (line_from_x1, mid_pt, line_to_x3)
        two_step: dict[int, list[tuple[int, int, int]]] = {}
        for l1 in pt_lines[x1]:
            for mid in line_pts_list[l1]:
                if mid == x1:
                    continue
                for l2 in pt_lines[mid]:
                    if l2 == l1:
                        continue
                    for x3 in line_pts_list[l2]:
                        if x3 > x1:
                            two_step.setdefault(x3, []).append((l1, mid, l2))
        for x3, paths in two_step.items():
            if len(paths) < 2:
                continue
            m = len(paths)
            for i in range(m):
                la, mida, lb = paths[i]
                for j in range(i + 1, m):
                    lc, midc, ld = paths[j]
                    if midc == mida:
                        continue
                    if len({la, lb, ld, lc}) == 4:
                        fset = frozenset((la, lb, ld, lc))
                        if fset not in seen_sets:
                            seen_sets.add(fset)
                            # Cyclic order: x1 --la--> mida --lb--> x3 --ld--> midc --lc--> x1
                            c4_cycles.append((la, lb, ld, lc))

    expected_c4 = q ** 5 * (q - 1) ** 2 * (q - 3) // 8
    assert len(c4_cycles) == expected_c4, "Expected {} C_4s, got {}".format(expected_c4, len(c4_cycles))
    return line_id, line_params, pt_lines, c4_cycles


def count_c4_types(color: list[int], c4_cycles: list[tuple[int, int, int, int]]) -> tuple[int, int]:
    """color[lid] in {0 (uncolored), 1 (R), 2 (B)}. Return (n_alt, n_pair)."""
    n_alt = 0
    n_pair = 0
    for l1, l2, l3, l4 in c4_cycles:
        c1, c2, c3, c4 = color[l1], color[l2], color[l3], color[l4]
        if 0 in (c1, c2, c3, c4):
            continue
        if c1 + c2 + c3 + c4 != 6:  # two 1s and two 2s sum to 6
            continue
        if c1 == c3 and c2 == c4:
            n_alt += 1
        else:
            n_pair += 1
    return n_alt, n_pair


def compute_irb(color: list[int], pt_lines: list[list[int]]) -> int:
    irb = 0
    for lids in pt_lines:
        dr = sum(1 for lid in lids if color[lid] == 1)
        db = sum(1 for lid in lids if color[lid] == 2)
        irb += dr * db
    return irb


def check_double_count_and_cayley_slices(p: int, color: list[int], line_id) -> tuple[int, int]:
    """Compute sum_{X_0, k} |A^{(k)}(X_0)| and total internal edges in G_p across all slices."""
    q = p
    F = make_odd_field(q)
    gamma_set = set(cayley_generators(F))

    total_slice_elems = 0
    total_internal_edges = 0

    for x0 in range(q):
        for y0 in range(q):
            for z0 in range(q):
                for w0 in range(q):
                    # Inverse of Phi_{X_0} on line parameters:
                    # Given transformed line L(a, b', d', e'), original line L(a, b, d, e) satisfies:
                    # b = b' + y0 - a*x0
                    # d = d' + z0 - a^2*x0
                    # e = e' + w0 - x0*b' - b*x0
                    def orig_lid(a: int, bp: int, dp: int, ep: int) -> int:
                        b = (bp + y0 - a * x0) % q
                        d = (dp + z0 - a * a * x0) % q
                        e = (ep + w0 - x0 * bp - b * x0) % q
                        return line_id(a, b, d, e)

                    # Determine R_0(X_0) and B_0(X_0)
                    c0 = [color[orig_lid(s, 0, 0, 0)] for s in range(q)]
                    # Build A^{(k)}(X_0) for each k in 1..q-1
                    slices: list[list[tuple[int, int]]] = [[] for _ in range(q)]
                    for s in range(q):
                        cs = c0[s]
                        if cs == 0:
                            continue
                        opp = 3 - cs
                        for x in range(1, q):
                            for m in range(q):
                                if m == s:
                                    continue
                                bp = ((s - m) * x) % q
                                dp = ((s * s - m * m) * x) % q
                                ep = (-bp * x) % q
                                if color[orig_lid(m, bp, dp, ep)] == opp:
                                    k = (m - s) % q
                                    u = (s * pow(k, q - 2, q)) % q
                                    slices[k].append((u, x))

                    for k in range(1, q):
                        ak = slices[k]
                        total_slice_elems += len(ak)
                        m_len = len(ak)
                        for i in range(m_len):
                            u1, x1 = ak[i]
                            inv_x1 = pow(x1, q - 2, q)
                            for j in range(i + 1, m_len):
                                u2, x2 = ak[j]
                                d_u = (u2 - u1) % q
                                r_x = (x2 * inv_x1) % q
                                if (d_u, r_x) in gamma_set:
                                    total_internal_edges += 1

    return total_slice_elems, total_internal_edges


def build_greedy_general_2plus2_free_coloring(
    n_lines: int,
    line_params: list[tuple[int, int, int, int]],
    c4_cycles: list[tuple[int, int, int, int]],
    seed: int,
) -> list[int]:
    """Construct a genuinely non-slope partial 2+2-free coloring via line-by-line greedy insertion."""
    line_c4s: list[list[tuple[int, int, int, int]]] = [[] for _ in range(n_lines)]
    for cyc in c4_cycles:
        for lid in cyc:
            line_c4s[lid].append(cyc)

    rng = random.Random(seed)
    order = list(range(n_lines))
    rng.shuffle(order)
    color = [0] * n_lines

    for lid in order:
        # Leave ~15% of lines uncolored on purpose to test partial colorings, then try random R/B
        if rng.random() < 0.15:
            continue
        choices = [1, 2] if rng.random() < 0.5 else [2, 1]
        for cand in choices:
            color[lid] = cand
            ok = True
            for l1, l2, l3, l4 in line_c4s[lid]:
                c1, c2, c3, c4 = color[l1], color[l2], color[l3], color[l4]
                if 0 not in (c1, c2, c3, c4) and (c1 + c2 + c3 + c4 == 6):
                    ok = False
                    break
            if ok:
                break
            color[lid] = 0

    # Verify it is genuinely non-slope (at least one slope contains all three states 0, 1, 2 or both 1 and 2)
    by_slope: dict[int, set[int]] = {}
    for lid, (a, _b, _d, _e) in enumerate(line_params):
        by_slope.setdefault(a, set()).add(color[lid])
    assert any({1, 2}.issubset(states) for states in by_slope.values())
    assert any(0 in states for states in by_slope.values())
    return color


def suite2_end_to_end_colorings_and_negative_control() -> None:
    """Verify Lemma 1.2 & Lemma 2.2 on extremal, Sidon, general partial 2+2-free colorings, plus A2 control."""
    print("[Suite 2] Testing double-counting identity, general partial 2+2-free colorings, and A2 control...")
    for p in (5, 7):
        line_id, line_params, pt_lines, c4_cycles = enumerate_v5_host_and_c4s(p)
        n_lines = p ** 4

        # (a) Extremal slope coloring: slope 0 red, slopes 1..p-1 blue
        col_ext = [1 if line_params[i][0] == 0 else 2 for i in range(n_lines)]
        assert count_c4_types(col_ext, c4_cycles) == (0, 0)
        irb_ext = compute_irb(col_ext, pt_lines)
        assert irb_ext == (p ** 4) * (p - 1)
        tot_ext, edges_ext = check_double_count_and_cayley_slices(p, col_ext, line_id)
        assert tot_ext == 2 * (p - 1) * irb_ext and edges_ext == 0

        # (b) Partial Sidon slope coloring (with uncolored lines)
        sidon_r = {0}
        sidon_b = {1, 3} if p == 7 else {1}
        col_sidon = [
            1 if line_params[i][0] in sidon_r else (2 if line_params[i][0] in sidon_b else 0)
            for i in range(n_lines)
        ]
        assert count_c4_types(col_sidon, c4_cycles) == (0, 0)
        irb_sidon = compute_irb(col_sidon, pt_lines)
        tot_sidon, edges_sidon = check_double_count_and_cayley_slices(p, col_sidon, line_id)
        assert tot_sidon == 2 * (p - 1) * irb_sidon and edges_sidon == 0

        # (c) General line-by-line non-slope partial 2+2-free coloring
        col_gen = build_greedy_general_2plus2_free_coloring(n_lines, line_params, c4_cycles, seed=2026 + p)
        assert count_c4_types(col_gen, c4_cycles) == (0, 0)
        irb_gen = compute_irb(col_gen, pt_lines)
        assert irb_gen > 0 and irb_gen < p ** 5.5
        tot_gen, edges_gen = check_double_count_and_cayley_slices(p, col_gen, line_id)
        assert tot_gen == 2 * (p - 1) * irb_gen and edges_gen == 0

        # (d) Negative control: Round 6 Theorem A2 coloring (alternating-free, NOT paired-free)
        # At p=7: m = floor(8/4) = 2 -> T_R = {0, 1}, T_B = {2, 3}.
        # At p=5: use T_R = {0, 1}, T_B = {2, 3} -> T_R+T_R = {0,1,2}, T_B+T_B = {4,0,1} overlaps at p=5,
        # whereas at p=7 T_R+T_R = {0,1,2} and T_B+T_B = {4,5,6} are disjoint!
        if p == 7:
            col_a2 = [
                1 if line_params[i][0] in (0, 1) else (2 if line_params[i][0] in (2, 3) else 0)
                for i in range(n_lines)
            ]
            n_alt_a2, n_pair_a2 = count_c4_types(col_a2, c4_cycles)
            assert n_alt_a2 == 0 and n_pair_a2 == 14406  # matches Round 6 §4 Table!
            irb_a2 = compute_irb(col_a2, pt_lines)
            tot_a2, edges_a2 = check_double_count_and_cayley_slices(p, col_a2, line_id)
            assert tot_a2 == 2 * (p - 1) * irb_a2
            assert edges_a2 > 0  # Same-color RRBB pairs violate Cayley independence!

        n_r = sum(1 for c in col_gen if c == 1)
        n_b = sum(1 for c in col_gen if c == 2)
        n_u = sum(1 for c in col_gen if c == 0)
        print(
            "  p={}: C_4={} OK; extremal I_RB={} OK; general partial (R={}, B={}, U={}) I_RB={} -> 0 Cayley edges.".format(
                p, len(c4_cycles), irb_ext, n_r, n_b, n_u, irb_gen
            )
        )


def suite3_cayley_spectrum_weil_and_hoffman() -> None:
    """Verify Lemma 3.1 & Lemma 3.2 across prime and extension odd fields q in {5..37}."""
    print("[Suite 3] Testing Cayley spectrum, identity (3.2), Weil bound, and Hoffman bound...")
    odd_prime_powers = (5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 31, 37)

    for q in odd_prime_powers:
        F = make_odd_field(q)
        p = F.p
        gamma = cayley_generators(F)
        assert len(gamma) == q - 3
        gamma_set = set(gamma)
        assert len(gamma_set) == q - 3
        assert (0, F.one) not in gamma_set
        for d, z in gamma:
            assert (F.neg(d), F.inv(z)) in gamma_set

        omega_p = cmath.exp(2j * math.pi / p)
        omega_qm1 = cmath.exp(2j * math.pi / (q - 1))

        def psi(u: int) -> complex:
            return omega_p ** F.tr_tbl[u]

        def chi(r: int, u: int) -> complex:
            if u == 0:
                return 0j
            return omega_qm1 ** ((r * F.dlog[u]) % (q - 1))

        max_nt_abs = 0.0
        min_eig = float("inf")
        minus_one = F.neg(F.one)

        for a in range(q):
            for r in range(q - 1):
                eig = sum(psi(F.mul(a, d)) * chi(r, z) for d, z in gamma)
                assert abs(eig.imag) < 1e-8
                val = eig.real
                if a == 0 and r == 0:
                    assert abs(val - (q - 3)) < 1e-8
                    continue

                max_nt_abs = max(max_nt_abs, abs(val))
                min_eig = min(min_eig, val)

                if a != 0 and r == 0:
                    expected_a0 = (-1.0 - psi(a) - psi(F.neg(a))).real
                    assert abs(val - expected_a0) < 1e-8
                    assert -3.0 - 1e-8 <= val <= 1.0 + 1e-8
                elif a == 0 and r != 0:
                    expected_0r = (-1.0 - chi(r, minus_one)).real
                    assert abs(val - expected_0r) < 1e-8
                    assert abs(val - (-2.0)) < 1e-8 or abs(val - 0.0) < 1e-8
                else:
                    # Identity (3.2) and Weil bound |S_{a, chi}| <= 2*sqrt(q)
                    neg_2a = F.neg(F.mul(F.two, a))
                    s_val = 0j
                    for v in range(1, q):
                        if v == F.one:
                            continue
                        s_val += (
                            psi(F.mul(neg_2a, v))
                            * chi(r, F.sub(F.one, v))
                            * chi(q - 1 - r, v)
                        )
                    assert abs(s_val) <= 2.0 * math.sqrt(q) + 1e-8
                    rhs = psi(a) * s_val - 1.0
                    assert abs(eig - rhs) < 1e-8

        weil_spec_ub = 2.0 * math.sqrt(q) + 1.0
        assert max_nt_abs <= weil_spec_ub + 1e-8
        hoffman_weil = q * (q - 1) * weil_spec_ub / (q - 2.0 + 2.0 * math.sqrt(q))
        assert hoffman_weil < 2.0 * (q ** 1.5)
        if q in (5, 9, 25, 27, 31, 37):
            print(
                "  q={:2d} (F_{}^{}): min_eig={:8.4f}, max|eig_nt|={:7.4f} <= {:7.4f}, Hoffman={:6.2f} < {:6.2f}".format(
                    q, p, F.r, min_eig, max_nt_abs, weil_spec_ub, hoffman_weil, 2.0 * (q ** 1.5)
                )
            )


def exact_cayley_alpha(F: GFq) -> tuple[int, list[tuple[int, int]]]:
    """Exact independence number alpha(G_q) via vertex-transitivity and greedy clique-cover pruning."""
    q = F.q
    gamma = cayley_generators(F)
    verts = [(u, x) for u in range(q) for x in range(1, q)]
    v_idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    adj = [0] * n
    for i, (u, x) in enumerate(verts):
        mask = 1 << i
        for d, z in gamma:
            mask |= 1 << v_idx[(F.add(u, d), F.mul(x, z))]
        adj[i] = mask

    def clique_cover_ub(avail: int) -> int:
        rem = avail
        ub = 0
        while rem:
            ub += 1
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            cc = rem & (adj[v] ^ (1 << v))
            rem ^= lsb
            while cc:
                l2 = cc & -cc
                w = l2.bit_length() - 1
                rem ^= l2
                cc &= adj[w] ^ (1 << w)
        return ub

    v0 = v_idx[(0, F.one)]
    best = 1
    best_mask = 1 << v0

    def dfs(avail: int, chosen: int, size: int) -> None:
        nonlocal best, best_mask
        if size > best:
            best = size
            best_mask = chosen
        if not avail or size + clique_cover_ub(avail) <= best:
            return
        tmp = avail
        pick = -1
        max_d = -1
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = popcount(adj[v] & avail)
            if deg > max_d:
                max_d = deg
                pick = v
            tmp ^= lsb
        dfs(avail & ~adj[pick], chosen | (1 << pick), size + 1)
        av2 = avail & ~(1 << pick)
        if size + clique_cover_ub(av2) > best:
            dfs(av2, chosen, size)

    dfs(((1 << n) - 1) & ~adj[v0], 1 << v0, 1)
    witness = [verts[i] for i in range(n) if (best_mask >> i) & 1]

    # Independently verify witness has zero internal edges
    gamma_set = set(gamma)
    for i in range(len(witness)):
        u1, x1 = witness[i]
        for j in range(i + 1, len(witness)):
            u2, x2 = witness[j]
            assert (F.sub(u2, u1), F.div(x2, x1)) not in gamma_set
    return best, witness


def suite4_exact_alpha_table() -> None:
    """Verify Table 1 exact independence numbers alpha(G_q) and Hoffman columns for q in {5, 7, 9, 11}."""
    print("[Suite 4] Computing and verifying exact alpha(G_q) and Table 1 entries for q in {5, 7, 9, 11}...")
    expected_table = {
        5: (10, 10.00, 14.65, 22.36),
        7: (16, 19.43, 25.68, 37.04),
        9: (27, 33.00, 38.77, 54.00),
        11: (39, 49.25, 53.71, 72.97),
    }
    for q, (exp_alpha, exp_he, exp_hw, exp_ub) in expected_table.items():
        F = make_odd_field(q)
        alpha, witness = exact_cayley_alpha(F)
        assert alpha == exp_alpha and len(witness) == exp_alpha

        gamma = cayley_generators(F)
        op = cmath.exp(2j * math.pi / F.p)
        oq = cmath.exp(2j * math.pi / (q - 1))
        min_eig = min(
            sum((op ** F.tr_tbl[F.mul(a, d)]) * (oq ** ((r * F.dlog[z]) % (q - 1))) for d, z in gamma).real
            for a in range(q)
            for r in range(q - 1)
            if not (a == 0 and r == 0)
        )
        he = q * (q - 1) * (-min_eig) / (q - 3 - min_eig)
        hw = q * (q - 1) * (2.0 * math.sqrt(q) + 1.0) / (q - 2.0 + 2.0 * math.sqrt(q))
        ub = 2.0 * (q ** 1.5)
        assert round(he, 2) == exp_he and round(hw, 2) == exp_hw and round(ub, 2) == exp_ub
        assert 2 * (q - 1) < alpha <= he + 1e-8 < hw < ub
        print(
            "  q={:2d}: exact alpha(G_q) = {:2d} > 2(q-1) = {:2d}; Hoffman={:.2f} <= {:.2f} < {:.2f} (OK).".format(
                q, alpha, 2 * (q - 1), he, hw, ub
            )
        )


def run_self_test() -> None:
    t0 = time.time()
    suite1_4d_geometry_gauge_and_psi()
    suite2_end_to_end_colorings_and_negative_control()
    suite3_cayley_spectrum_weil_and_hoffman()
    suite4_exact_alpha_table()
    elapsed = time.time() - t0
    print("\nALL 4 SUITES PASSED in {:.2f}s.".format(elapsed))


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Round 6 v5 general 2+2 power-saving proof.")
    parser.add_argument("--self-test", action="store_true", help="Run all deterministic verification suites.")
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        return 0
    parser.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
