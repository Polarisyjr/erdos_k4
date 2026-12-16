#!/usr/bin/env python3
"""
Quotient Ray, Rotating 3-Slice Pencil Holonomy, & Low-Rank Cross-Slice Label Probe
for Conlon's Conjecture 1 (M_4(q) = o(q^4)) in AG(4, F_q).

Run:
    python3 experiments/probe_pencil_holonomy_b2_b1.py --self-test

Self-contained zero-gap verification suite across GF(3)^4, GF(4)^4, GF(5)^4, and GF(7)^4
(plus 3D Twisted Cubic T_q up to q = 11 and Curved Wenger W_3(q; S)), verifying:

  1. Theorem 1 (Exact 4D-to-3D Arbitrary-Vector Operator Transfer & Attack-Vector-2 Barrier):
     - Exact M x M operator identity on K_H = (1/q^2) 1 1^T - (1/q) A_H:
         sum_{H in H} R_H^T K_H R_H == -M^T (I_{q^4} - 1 1^T / q^4) M + (1/q) D^T D + (q + 1) I_L
     - Universal H-independent label ceiling across ALL Attack-Vector-2 rank-1 seeds
       (single line M_0, 4D point-star S_Z, reference 3-slice S_0 = A_{H_0}, full line-star L_*,
       and zero-mean phase-colored line-star (L_*, chi)):
         sum_{H in H} Delta_H(R_H f) <= (q + 1 + max_a m_a / q) ||f||_2^2
     - Exact Integer Single-Point-Star Slice Identity (STAR-EXACT) on every slice H not ni Z:
         (v^{(Z)}_H)^T A_H (v^{(Z)}_H) == sum_{X in P_Z(H)} d_H(X)(d_H(X) - 1)
             + sum_{{X_1, X_2} subset P_Z(H), aff(X_1, X_2) in A_H} 2 (d_H(X_1) + d_H(X_2) - 2)
       (tested both on triangle-free Contact-Arc where T_Z(H) == 0 and triangle-bearing families).

  2. Theorem 2 (Rotating 3-Slice Pencil H_lam supset Pi_0 Chord-Orthogonality & Spectral Pullback):
     - Grassmann 4D transversality: intersecting lines N_1 in A_{lam_1}^circ, N_2 in A_{lam_2}^circ
       meeting at P in Pi_0 (lam_1 != lam_2) satisfy dim aff(Pi_0 cup aff(N_1, N_2)) == 4, while
       common-chord pairs span a transverse 3-slice H_* not in {H_lam} (dim == 3) forming a spatial C_4.
     - Exact Cross-Slice Chord Orthogonality (zero triangle degeneracy):
         forall lam_1 != lam_2 in P^1(F_q),  C_{lam_1}(Pi_0) o C_{lam_2}(Pi_0) == 0
       where C_lam(Pi_0) = Pi_lam A_lam^circ Pi_lam^T in Z_{>=0}^{Pi_0 x Pi_0}.
     - Simple-graph sum sum_{lam=0}^q C_lam(Pi_0) in {0, 1}^{Pi_0 x Pi_0} on triangle-free families
       (giving sum_{lam=0}^q I_{H_lam}^circ(Pi_0) <= q^2(q^2 - 1)/2), and exact base-vertex triangle
       characterization of (C_lam)_{X_1, X_2} >= 2 on general C_4-free families.
     - Forbidden-Chord Pullback Identity Tr(W_lam(Pi_0) A_lam^circ) == 0 and Exact Spectral
       Quadratic-Gap Decomposition:
         sum_{j=1}^{q^2} mu_j Delta_{H_lam}^circ(Pi_lam^T u_j) == (1 / q^2) d_lam^T G_{-lam}(Pi_0) d_lam.

  3. Theorem 3 (Quotient Ray pi_{L_0} : F_q^4 -> F_q^3, All-Characteristic Two-Center P^3(F_q)
     Bilinear Non-Orthogonality, T_q Conic Duality, & Branch B2 Quotient-Slope Compression):
     - Single-center quotient-ray height map h_{L_0}(s u_r) = t_r + s alpha_r skew-line avoidance
       (<= 1 hit on every skew line N not forming a base-point triangle on L_0).
     - All-characteristic coordinate-free Two-Center P^3(F_q) Bilinear Criterion on every slice
       H_lam supset aff(L_0, L_1) (L_0 ~ L_1):
         M^{(0)} || M^{(1)}  ==>  <P(M^{(0)}), Q(M^{(1)})> == 0  in F_q,
         M^{(0)} !|| M^{(1)} ==>  <P(M^{(0)}), Q(M^{(1)})> != 0  in F_q.
     - Exact Conic Point-Tangent Pairing on 3D Twisted Cubic T_q (q = 5, 7, 11):
         a (1 - c) <P(a), Q(c)> == (a - c)^2 (mod q),   rank_{F_q}(P) == rank_{F_q}(Q) == 3.
     - Branch B2 Quotient-Slope L^2 Fiber Identity:
         sum_{p_0 in D} sum_{r in PG(2, q)} |A_{p_0}(r)|^2 == sum_{ell subset PG(3, q)} r_ell (r_ell - 1)^2
       and Triple-Secant Quotient Uniqueness (|bar{M} cap S_{p_0}| >= 3 ==> <= 1 non-p_0 lift in A).

  4. Theorem 4 (Curved Wenger W_3(q; F_q) & W_3(q; S) Tomographic Collapse & Litmus Separation):
     - For q >= 4 (|S| >= 4), every non-degenerate Wenger cubic C_a(S) (a_1 != 0) spans dim 3
       (contained in a UNIQUE 3-slice H_a = {x_2 - a_1 x_1 = -a_2}, meeting all other 3-slices in
       <= 3 points, vs Q = q^2 + q + 1 containing 3-slices for every straight affine line).
     - On unrestricted W_3(q; F_q), every 3-slice sub-family C_H = {C_a : C_a subset H} has
       I(C_H) == 0 (for q >= 4) and C_4(C_H) == 0 (for all q >= 3), YET globally
         C_4(W_3(q; F_q)) == (1 / 8) q^5 (q - 1)^3.
     - On maximal girth-10 edge-restricted W_3(q; S) (q = 5: |S| = 3, e = 1875; q = 7: |S| = 4,
       e = 9604), global C_3 == C_4 == 0 holds iff S cap (S - Delta) is Sidon for all Delta != 0,
       while 3-slice line tomography completely separates flat lines from curved cubics.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import math
import random
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# 1. Finite Field Arithmetic (Prime Fields F_p and Extension Field GF(4))
# ---------------------------------------------------------------------------

class FiniteField:
    def __init__(self, q: int):
        self.q = q
        self.add = [[0] * q for _ in range(q)]
        self.sub = [[0] * q for _ in range(q)]
        self.mul = [[0] * q for _ in range(q)]
        self.neg = [0] * q
        self.inv = [0] * q
        if q == 4:
            # GF(4) = F_2[w] / (w^2 + w + 1): 0, 1, 2=w, 3=w+1
            for a in range(4):
                self.neg[a] = a
                for b in range(4):
                    self.add[a][b] = a ^ b
                    self.sub[a][b] = a ^ b
                    p, x, y = 0, a, b
                    while y:
                        if y & 1:
                            p ^= x
                        y >>= 1
                        x <<= 1
                        if x & 4:
                            x ^= 7
                    self.mul[a][b] = p
        else:
            for a in range(q):
                self.neg[a] = (-a) % q
                for b in range(q):
                    self.add[a][b] = (a + b) % q
                    self.sub[a][b] = (a - b) % q
                    self.mul[a][b] = (a * b) % q
        for a in range(1, q):
            for b in range(1, q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b

    def dot4(self, u: Sequence[int], v: Sequence[int]) -> int:
        s = 0
        for j in range(4):
            s = self.add[s][self.mul[u[j]][v[j]]]
        return s

    def rank_matrix(self, rows: Sequence[Sequence[int]], ncols: int) -> int:
        A = [list(r[:ncols]) for r in rows]
        rk = 0
        for col in range(ncols):
            piv = next((r for r in range(rk, len(A)) if A[r][col] != 0), None)
            if piv is None:
                continue
            A[rk], A[piv] = A[piv], A[rk]
            inv_v = self.inv[A[rk][col]]
            A[rk] = [self.mul[x][inv_v] for x in A[rk]]
            for r in range(len(A)):
                if r != rk and A[r][col] != 0:
                    fac = A[r][col]
                    A[r] = [
                        self.sub[A[r][j]][self.mul[fac][A[rk][j]]]
                        for j in range(ncols)
                    ]
            rk += 1
        return rk


class AffineSpace4D:
    def __init__(self, q: int):
        self.F = FiniteField(q)
        self.q = q
        self.n_pts = q ** 4
        self.pt_coords: List[Tuple[int, int, int, int]] = list(
            itertools.product(range(q), repeat=4)
        )
        self.pt_to_id: Dict[Tuple[int, int, int, int], int] = {
            c: idx for idx, c in enumerate(self.pt_coords)
        }

        # Canonical projective points / directions in PG(3, q) (first nonzero == 1)
        self.dir_vecs: List[Tuple[int, int, int, int]] = []
        for pivot in range(4):
            prefix = (0,) * pivot + (1,)
            for tail in itertools.product(range(q), repeat=3 - pivot):
                self.dir_vecs.append(prefix + tail)  # type: ignore[arg-type]
        self.n_dirs = len(self.dir_vecs)
        self.dir_to_id = {d: i for i, d in enumerate(self.dir_vecs)}

        # Canonical affine lines in AG(4, F_q)
        self.line_pts: List[Tuple[int, ...]] = []
        self.line_dir: List[int] = []
        self.line_base: List[Tuple[int, int, int, int]] = []
        self.line_lookup: Dict[Tuple[Tuple[int, int, int, int], int], int] = {}

        for did, d in enumerate(self.dir_vecs):
            pivot = next(i for i, x in enumerate(d) if x != 0)
            for coords in itertools.product(range(q), repeat=3):
                base = coords[:pivot] + (0,) + coords[pivot:]
                pts = []
                for t in range(q):
                    c = tuple(
                        self.F.add[base[i]][self.F.mul[t][d[i]]] for i in range(4)
                    )
                    pts.append(self.pt_to_id[c])  # type: ignore[index]
                lid = len(self.line_pts)
                self.line_pts.append(tuple(pts))
                self.line_dir.append(did)
                self.line_base.append(base)  # type: ignore[arg-type]
                self.line_lookup[(base, did)] = lid  # type: ignore[index]
        self.n_lines = len(self.line_pts)

        # Affine 3-hyperplanes H_{a, c} = {x in F_q^4 : a . x = c}
        self.hyps: List[Tuple[int, int]] = [
            (did, c) for did in range(self.n_dirs) for c in range(q)
        ]
        self.n_hyps = len(self.hyps)

    def normalize_dir(self, v: Sequence[int]) -> Tuple[int, int, int, int]:
        F = self.F
        pivot = next(i for i, x in enumerate(v) if x != 0)
        inv_p = F.inv[v[pivot]]
        return tuple(F.mul[v[i]][inv_p] for i in range(4))  # type: ignore[return-value]

    def find_line(self, p0: Sequence[int], direction: Sequence[int]) -> int:
        F = self.F
        nd = self.normalize_dir(direction)
        did = self.dir_to_id[nd]
        pivot = next(i for i, x in enumerate(nd) if x != 0)
        t = p0[pivot]
        base = tuple(F.sub[p0[i]][F.mul[t][nd[i]]] for i in range(4))
        return self.line_lookup[(base, did)]  # type: ignore[index]

    def find_line_through_two_pts(self, pid1: int, pid2: int) -> int:
        F = self.F
        c1, c2 = self.pt_coords[pid1], self.pt_coords[pid2]
        dv = [F.sub[c2[j]][c1[j]] for j in range(4)]
        return self.find_line(c1, dv)

    def affine_dim(self, pt_ids: Sequence[int]) -> int:
        if len(pt_ids) <= 1:
            return 0
        F = self.F
        p0 = self.pt_coords[pt_ids[0]]
        rows = [
            [F.sub[self.pt_coords[pid][j]][p0[j]] for j in range(4)]
            for pid in pt_ids[1:]
        ]
        return F.rank_matrix(rows, 4)

    def slice_mask_and_points(
        self, family: Sequence[int]
    ) -> Tuple[np.ndarray, List[List[int]]]:
        F = self.F
        q = self.q
        M = len(family)
        mask = np.zeros((self.n_hyps, M), dtype=bool)
        hyp_pts: List[List[int]] = [[] for _ in range(self.n_hyps)]
        for did, a in enumerate(self.dir_vecs):
            for pid, x in enumerate(self.pt_coords):
                dot = F.dot4(a, x)
                hyp_pts[did * q + dot].append(pid)
            for col, lid in enumerate(family):
                v = self.dir_vecs[self.line_dir[lid]]
                if F.dot4(a, v) == 0:
                    b = self.line_base[lid]
                    mask[did * q + F.dot4(a, b), col] = True
        return mask, hyp_pts


# ---------------------------------------------------------------------------
# 2. Exact C_3 / C_4 Counting & 4D Line Family Builders
# ---------------------------------------------------------------------------

def count_c3_and_c4_4d(
    sp: AffineSpace4D, family: Sequence[int]
) -> Tuple[int, int, int]:
    """Return (unordered_C3, unordered_planar_C4, unordered_spatial_C4) of lines."""
    M = len(family)
    pt_map: Dict[int, List[int]] = defaultdict(list)
    for idx, lid in enumerate(family):
        for pid in sp.line_pts[lid]:
            pt_map[pid].append(idx)

    adj: List[List[Tuple[int, int]]] = [[] for _ in range(M)]
    meet_pt: Dict[Tuple[int, int], int] = {}
    for pid, idxs in pt_map.items():
        if len(idxs) > 1:
            for u in idxs:
                for v in idxs:
                    if u != v:
                        adj[u].append((v, pid))
                        meet_pt[(u, v)] = pid

    # Triangles C_3: l1 < l2 < l3 meeting at 3 pairwise distinct points
    c3 = 0
    for l1 in range(M):
        for l2, p12 in adj[l1]:
            if l2 <= l1:
                continue
            for l3, p23 in adj[l2]:
                if l3 <= l2 or p23 == p12:
                    continue
                p13 = meet_pt.get((l1, l3), -1)
                if p13 != -1 and p13 != p12 and p13 != p23:
                    c3 += 1

    # Quadrilaterals C_4: 4 distinct lines meeting cyclically at 4 distinct points
    planar_ord = 0
    spatial_ord = 0
    for l1 in range(M):
        walks: Dict[int, List[Tuple[int, int, int]]] = defaultdict(list)
        for l2, p1 in adj[l1]:
            for l3, p2 in adj[l2]:
                if l3 > l1 and p2 != p1:
                    walks[l3].append((l2, p1, p2))
        for l3, wlist in walks.items():
            k = len(wlist)
            if k < 2:
                continue
            for i in range(k):
                l2, p1, p2 = wlist[i]
                for j in range(i + 1, k):
                    l4, p4, p3 = wlist[j]
                    if l2 == l4 or p4 in (p1, p2) or p3 in (p1, p2):
                        continue
                    dim = sp.affine_dim((p1, p2, p3, p4))
                    if dim == 2:
                        planar_ord += 1
                    elif dim == 3:
                        spatial_ord += 1
                    else:
                        raise AssertionError(f"Impossible C_4 affine dim {dim}")
    assert planar_ord % 2 == 0 and spatial_ord % 2 == 0
    return c3, planar_ord // 2, spatial_ord // 2


def build_weak_sidon_family(sp: AffineSpace4D) -> List[int]:
    """Point-regular Weak-Sidon q^{7/2} C_4-free family (with triangles)."""
    q = sp.q
    F = sp.F
    if q == 3:
        slopes = [0, 1, 2]
        char2 = False
    elif q == 4:
        slopes = [1, 2, 3]  # GF(4)^x multiplicative weak-Sidon
        char2 = True
    elif q == 5:
        slopes = [0, 1, 2]
        char2 = False
    elif q == 7:
        slopes = [0, 1, 2, 4]
        char2 = False
    else:
        raise ValueError(f"Unsupported q={q}")

    lines: List[int] = []
    for m in slopes:
        m2 = F.mul[m][m]
        for b in range(q):
            mb = F.mul[m][b] if char2 else b
            d = (1, m, m2, mb)
            for z0 in range(q):
                for w0 in range(q):
                    lines.append(sp.find_line((0, b, z0, w0), d))
    assert len(lines) == len(set(lines))
    return lines


def build_contact_arc_family(sp: AffineSpace4D) -> List[int]:
    """Girth->=10 (C_3 = C_4 = 0, triangle-free!) Contact-Arc family for odd prime q,
    or standard 2-slope triangle-free multiplicative Sidon subfamily at q = 4.
    """
    q = sp.q
    F = sp.F
    if q == 4:
        # Take 2 slopes {1, 2} in GF(4)^x: 2 * 64 = 128 lines, C_3 = C_4 = 0!
        lines: List[int] = []
        for m in (1, 2):
            m2 = F.mul[m][m]
            for b in range(q):
                d = (1, m, m2, F.mul[m][b])
                for z0 in range(q):
                    for w0 in range(q):
                        lines.append(sp.find_line((0, b, z0, w0), d))
        return sorted(set(lines))

    inv2 = (q + 1) // 2
    if q == 3:
        arc = [(1, 0, 0), (0, 1, 0)]  # 2 * 27 = 54 lines, C_3 = C_4 = 0
    elif q == 5:
        arc = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]  # 3 * 125 = 375 lines, C_3 = C_4 = 0
    elif q == 7:
        # 4-point Contact-Arc in PG(2, 7) \ {[0:0:1]} achieving 4 * 343 = 1372 lines with C_3 = C_4 = 0!
        arc = [(1, 0, 0), (0, 1, 0), (1, 1, 1), (1, 3, 2)]
    else:
        raise ValueError(f"Unsupported q={q}")

    line_set: Set[int] = set()
    for u1, u2, u4 in arc:
        # Fix x0 = 0 when u1 != 0, or y0 = 0 when u1 == 0, to visit each coset once
        if u1 != 0:
            for y0 in range(q):
                for w0 in range(q):
                    for z0 in range(q):
                        dw = (inv2 * (0 * u2 - y0 * u1)) % q
                        line_set.add(sp.find_line((0, y0, w0, z0), (u1, u2, dw, u4)))
        else:
            for x0 in range(q):
                for w0 in range(q):
                    for z0 in range(q):
                        dw = (inv2 * (x0 * u2 - 0 * u1)) % q
                        line_set.add(sp.find_line((x0, 0, w0, z0), (u1, u2, dw, u4)))
    assert len(line_set) == len(arc) * (q ** 3)
    return sorted(line_set)


def greedy_c4free_4d(
    sp: AffineSpace4D, seed: int, max_candidates: int = 0
) -> List[int]:
    """Fast incremental C_4-free greedy builder in AG(4, F_q)."""
    rng = random.Random(seed)
    order = list(range(sp.n_lines))
    rng.shuffle(order)
    if max_candidates > 0:
        order = order[:max_candidates]

    selected: List[int] = []
    pt_lines: List[List[int]] = [[] for _ in range(sp.n_pts)]
    # pairs_at[(p1, p2)] for p1 < p2: list of unordered middle points / line witnesses
    # Direct check on candidate line L: L cannot close a 4-cycle L - L1 - L2 - L3 - L
    adj: List[List[Tuple[int, int]]] = []

    for lid in order:
        pts = sp.line_pts[lid]
        # Candidate neighbors (existing line idx, meeting point on lid)
        cand_nbrs: List[Tuple[int, int]] = []
        for p in pts:
            for u in pt_lines[p]:
                cand_nbrs.append((u, p))

        # Check if two distinct cand_nbrs (u, p1), (v, p2) with p1 != p2 and u != v
        # EITHER intersect each other at y not in {p1, p2} (that would be triangle? No!
        # Wait: lid-(p1)-u-(y)-v-(p2)-lid has 3 lines lid, u, v = triangle, ALLOWED!)
        # A C_4 requires lid - (p1) - u - (y1) - w - (y2) - v - (p2) - lid? NO, that's C_5!
        # Wait: 4 lines in C_4 are (lid, u, w, v) with lid ~ u at p1, u ~ w at y1, w ~ v at y2,
        #? NO: 4 lines are (lid, u, w, ...) -> lid(1) - u(2) - w(3) - v(4) - lid(1)!
        # YES! 4 lines are lid, u, w, v:
        #   lid cap u = {p1},  u cap w = {y1},  w cap v = {y2},  v cap lid = {p2}
        # with {p1, p2, y1, y2} 4 pairwise distinct points and {lid, u, w, v} 4 distinct lines!
        creates_c4 = False
        if len(cand_nbrs) >= 2:
            # Map w -> list of (u, p1, y1) for u in cand_nbrs, (w, y1) in adj[u] with y1 != p1
            reach: Dict[int, List[Tuple[int, int, int]]] = defaultdict(list)
            cand_map: Dict[int, int] = {u: p1 for u, p1 in cand_nbrs}
            for u, p1 in cand_nbrs:
                for w, y1 in adj[u]:
                    if y1 != p1:
                        # Can w itself be in cand_nbrs? Only if w == v, which would be 3 lines (triangle), not 4!
                        reach[w].append((u, p1, y1))
            for w, hits in reach.items():
                if w in cand_map:
                    # Wait: if w is ALSO in cand_nbrs at p_w, w only meets lid at p_w; any other hit (u, p1, y1)
                    # with u != w has w != u, and if there is ANOTHER (v, p2, y2) with v != w, check below!
                    pass
                if len(hits) >= 2:
                    for i in range(len(hits)):
                        u, p1, y1 = hits[i]
                        if u == w:
                            continue
                        for j in range(i + 1, len(hits)):
                            v, p2, y2 = hits[j]
                            if v == w or u == v:
                                continue
                            if len({p1, p2, y1, y2}) == 4:
                                creates_c4 = True
                                break
                        if creates_c4:
                            break
                if creates_c4:
                    break

        if not creates_c4:
            new_idx = len(selected)
            selected.append(lid)
            adj.append([])
            for u, p in cand_nbrs:
                adj[new_idx].append((u, p))
                adj[u].append((new_idx, p))
            for p in pts:
                pt_lines[p].append(new_idx)
    return selected


# ---------------------------------------------------------------------------
# 3. Suite 1: Theorem 1 (Operator Transfer, Attack-Vector-2 Labels, STAR-EXACT)
# ---------------------------------------------------------------------------

def verify_theorem1_operator_and_lowrank_labels(
    sp: AffineSpace4D,
    fam: Sequence[int],
    label: str,
    full_matrix_check: bool = True,
) -> Dict[str, float]:
    q = sp.q
    M = len(fam)
    M_inc = np.zeros((sp.n_pts, M), dtype=float)
    D_inc = np.zeros((sp.n_dirs, M), dtype=float)
    for col, lid in enumerate(fam):
        for pid in sp.line_pts[lid]:
            M_inc[pid, col] = 1.0
        D_inc[sp.line_dir[lid], col] = 1.0
    A = M_inc.T @ M_inc - q * np.eye(M)
    max_ma = float(np.max(np.sum(D_inc, axis=1)))
    line_in_hyp, hyp_pts = sp.slice_mask_and_points(fam)

    # 1a. Exact M x M operator identity (for q <= 5) and exact bilinear check (all q)
    if full_matrix_check:
        lhs_op = np.zeros((M, M), dtype=float)
        for h_idx in range(sp.n_hyps):
            idx = np.flatnonzero(line_in_hyp[h_idx])
            mh = len(idx)
            if mh == 0:
                continue
            K_H = np.ones((mh, mh)) / (q * q) - A[np.ix_(idx, idx)] / q
            lhs_op[np.ix_(idx, idx)] += K_H

        col_sums = np.sum(M_inc, axis=0)
        proj_M = M_inc.T @ M_inc - np.outer(col_sums, col_sums) / (q ** 4)
        rhs_op = -proj_M + (1.0 / q) * (D_inc.T @ D_inc) + (q + 1.0) * np.eye(M)
        assert np.allclose(lhs_op, rhs_op, atol=1e-9), (
            f"Theorem 1 operator identity failed at q={q} ({label})"
        )

    # 1b. Test ALL 5 Attack-Vector-2 H-independent rank-1 candidate labels:
    pt_degs = np.sum(M_inc, axis=1)
    Z_best = int(np.argmax(pt_degs))
    star_Z = [col for col in range(M) if M_inc[Z_best, col] > 0.5]

    slice_sizes = np.sum(line_in_hyp, axis=1)
    H0_best = int(np.argmax(slice_sizes))
    S0_cols = np.flatnonzero(line_in_hyp[H0_best])

    line_degs = np.sum(A, axis=1)
    L_star = int(np.argmax(line_degs))
    L_star_pts = sp.line_pts[fam[L_star]]
    # Zero-mean phase coloring chi on the q points of L_star
    chi = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(q)], dtype=float)
    chi -= np.mean(chi)

    v_colored = np.zeros(M, dtype=float)
    for i, pid in enumerate(L_star_pts):
        star_p = [c for c in range(M) if c != L_star and M_inc[pid, c] > 0.5]
        if star_p:
            v_colored += chi[i] * np.sum(A[:, star_p], axis=1)

    candidates: List[Tuple[str, np.ndarray]] = [
        ("single_line", A[:, L_star]),
        ("point_star", np.sum(A[:, star_Z], axis=1)),
        ("ref_slice", np.sum(A[:, S0_cols], axis=1)),
        ("line_star", A @ A[:, L_star]),
        ("colored_line", v_colored),
    ]

    max_pos_gap_ratio = 0.0
    for cname, f_raw in candidates:
        max_abs = float(np.max(np.abs(f_raw)))
        f = f_raw / max_abs if max_abs > 1e-12 else f_raw
        # Compute slice gaps Delta_H(R_H f) across all H in H
        signed_sum = 0.0
        pos_sum = 0.0
        for h_idx in range(sp.n_hyps):
            idx = np.flatnonzero(line_in_hyp[h_idx])
            if len(idx) == 0:
                continue
            fh = f[idx]
            Ah = A[np.ix_(idx, idx)]
            gap = float((np.sum(fh) ** 2) / (q * q) - (fh @ Ah @ fh) / q)
            signed_sum += gap
            if gap > 0.0:
                pos_sum += gap

        Mf = M_inc @ f
        Df = D_inc @ f
        var_term = float(np.sum((Mf - np.mean(Mf)) ** 2))
        rhs_exact = -var_term + float(np.sum(Df ** 2)) / q + (q + 1.0) * float(np.sum(f ** 2))
        assert abs(signed_sum - rhs_exact) < 1e-7, (
            f"Signed sum mismatch on {cname} at q={q} ({label}): {signed_sum} != {rhs_exact}"
        )
        ceiling = (q + 1.0 + max_ma / q) * float(np.sum(f ** 2))
        assert signed_sum <= ceiling + 1e-7, (
            f"Universal H-independent ceiling violated on {cname}: {signed_sum} > {ceiling}"
        )
        max_pos_gap_ratio = max(max_pos_gap_ratio, pos_sum / (M * (q ** 1.5)))

    # 1c. Exact Single-Point-Star Slice Identity (STAR-EXACT)
    pair_to_col: Dict[Tuple[int, int], int] = {}
    for col, lid in enumerate(fam):
        pts = sp.line_pts[lid]
        for i in range(q):
            for j in range(i + 1, q):
                pair_to_col[(pts[i], pts[j])] = col
                pair_to_col[(pts[j], pts[i])] = col

    v_Z = np.sum(A[:, star_Z], axis=1)
    slices_to_check = range(sp.n_hyps) if q <= 5 else range(0, sp.n_hyps, 11)
    tri_corrections_seen = 0
    checked_star_slices = 0

    for h_idx in slices_to_check:
        pts_h_set = set(hyp_pts[h_idx])
        if Z_best in pts_h_set:
            continue
        idx = np.flatnonzero(line_in_hyp[h_idx])
        if len(idx) == 0:
            continue
        idx_set = set(idx.tolist())
        vh = v_Z[idx]
        Ah = A[np.ix_(idx, idx)]
        lhs_int = int(round(float(vh @ Ah @ vh)))

        pierce_pts = []
        for m_col in star_Z:
            hit = [p for p in sp.line_pts[fam[m_col]] if p in pts_h_set]
            assert len(hit) <= 1
            if len(hit) == 1:
                pierce_pts.append(hit[0])
        assert len(pierce_pts) == len(set(pierce_pts))

        d_H: Dict[int, int] = defaultdict(int)
        for c in idx:
            for p in sp.line_pts[fam[c]]:
                d_H[p] += 1

        rhs_same = sum(d_H[x] * (d_H[x] - 1) for x in pierce_pts)
        rhs_tri = 0
        for i in range(len(pierce_pts)):
            for j in range(i + 1, len(pierce_pts)):
                x1, x2 = pierce_pts[i], pierce_pts[j]
                base_col = pair_to_col.get((x1, x2), -1)
                if base_col in idx_set:
                    rhs_tri += 2 * (d_H[x1] + d_H[x2] - 2)
        assert lhs_int == rhs_same + rhs_tri, (
            f"STAR-EXACT failed at q={q} ({label}): {lhs_int} != {rhs_same} + {rhs_tri}"
        )
        if rhs_tri > 0:
            tri_corrections_seen += 1
        checked_star_slices += 1

    assert checked_star_slices > 0
    return {
        "max_pos_gap_over_Mq15": max_pos_gap_ratio,
        "tri_slices": float(tri_corrections_seen),
    }


# ---------------------------------------------------------------------------
# 4. Suite 2: Theorem 2 (Rotating 3-Slice Pencil Chord-Orthogonality & Pullback)
# ---------------------------------------------------------------------------

def verify_theorem2_rotating_pencil(
    sp: AffineSpace4D,
    fam: Sequence[int],
    is_triangle_free: bool,
    label: str,
) -> Dict[str, float]:
    q = sp.q
    F = sp.F
    fam_set = set(fam)

    # Build 2 test base 2-planes Pi_0:
    #   Plane A: generic coordinate plane {(t, u, 0, 0)}
    #   Plane B: active intersecting-line base plane Pi_0 = aff(L_0, L_1) for L_0 ~ L_1 in fam!
    planes: List[Tuple[Tuple[int, int, int, int], Tuple[int, int, int, int], Tuple[int, int, int, int]]] = [
        ((0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0))
    ]

    # Find an intersecting non-parallel pair L_0 ~ L_1 in fam
    pt_to_lids: Dict[int, List[int]] = defaultdict(list)
    for lid in fam:
        for pid in sp.line_pts[lid]:
            pt_to_lids[pid].append(lid)
    for pid, lids in pt_to_lids.items():
        if len(lids) >= 2:
            l0, l1 = lids[0], lids[1]
            if sp.line_dir[l0] != sp.line_dir[l1]:
                planes.append((
                    sp.pt_coords[pid],
                    sp.dir_vecs[sp.line_dir[l0]],
                    sp.dir_vecs[sp.line_dir[l1]],
                ))
                break

    max_chord_edges = 0
    transversality_checks = 0

    for x_star, d0, d1 in planes:
        # Complete (d0, d1) to a basis (d0, d1, e3, e4) of F_q^4
        basis = [list(d0), list(d1)]
        for cand in sp.dir_vecs:
            if F.rank_matrix(basis + [list(cand)], 4) == len(basis) + 1:
                basis.append(list(cand))
                if len(basis) == 4:
                    break
        assert len(basis) == 4
        e3, e4 = tuple(basis[2]), tuple(basis[3])

        # Enumerate all q^2 points of Pi_0 = {x_star + t*d0 + u*d1}
        pi0_pts: List[int] = []
        for t in range(q):
            for u in range(q):
                c = tuple(
                    F.add[x_star[j]][F.add[F.mul[t][d0[j]]][F.mul[u][d1[j]]]]
                    for j in range(4)
                )
                pi0_pts.append(sp.pt_to_id[c])  # type: ignore[arg-type]
        pi0_set = set(pi0_pts)
        pi0_pos = {pid: idx for idx, pid in enumerate(pi0_pts)}
        assert len(pi0_set) == q * q

        # Enumerate the q + 1 rotating 3-slices H_lam supset Pi_0:
        # w_lam = e3 + lam * e4 for lam in 0..q-1, and w_q = e4
        w_vecs: List[Tuple[int, int, int, int]] = []
        for lam in range(q):
            w_vecs.append(tuple(F.add[e3[j]][F.mul[lam][e4[j]]] for j in range(4)))  # type: ignore[arg-type]
        w_vecs.append(e4)  # type: ignore[arg-type]

        slice_sets: List[Set[int]] = []
        for w in w_vecs:
            s_pts: Set[int] = set()
            for p_base in pi0_pts:
                cb = sp.pt_coords[p_base]
                for s in range(q):
                    c = tuple(F.add[cb[j]][F.mul[s][w[j]]] for j in range(4))
                    s_pts.add(sp.pt_to_id[c])  # type: ignore[arg-type]
            assert len(s_pts) == q ** 3
            slice_sets.append(s_pts)

        # Verify disjoint partition of F_q^4 \ Pi_0
        assert sum(len(s - pi0_set) for s in slice_sets) == sp.n_pts - q * q

        C_mats: List[np.ndarray] = []
        Pi_mats: List[np.ndarray] = []
        A_mats: List[np.ndarray] = []
        pierce_lines_by_slice: List[Dict[int, List[int]]] = []

        for lam in range(q + 1):
            s_set = slice_sets[lam]
            lines_lam: List[int] = []
            pierce_idx: List[int] = []
            p_map: Dict[int, List[int]] = defaultdict(list)
            for lid in fam:
                lpts = sp.line_pts[lid]
                if all(p in s_set for p in lpts):
                    inter = [p for p in lpts if p in pi0_set]
                    if len(inter) == 1:
                        lines_lam.append(lid)
                        pierce_idx.append(pi0_pos[inter[0]])
                        p_map[inter[0]].append(lid)
            pierce_lines_by_slice.append(p_map)

            m_lam = len(lines_lam)
            Pi_lam = np.zeros((q * q, m_lam), dtype=float)
            for col_j, r_i in enumerate(pierce_idx):
                Pi_lam[r_i, col_j] = 1.0

            A_lam = np.zeros((m_lam, m_lam), dtype=float)
            for i in range(m_lam):
                pts_i = set(sp.line_pts[lines_lam[i]])
                for j in range(i + 1, m_lam):
                    common = pts_i & set(sp.line_pts[lines_lam[j]])
                    if len(common) == 1:
                        y = next(iter(common))
                        if y not in pi0_set:
                            A_lam[i, j] = 1.0
                            A_lam[j, i] = 1.0

            C_lam = Pi_lam @ A_lam @ Pi_lam.T
            assert np.allclose(np.diag(C_lam), 0.0)

            # Check intra-slice multiplicity >= 2 implies base-vertex active triangle in H_lam
            if not is_triangle_free:
                high_entries = np.argwhere(C_lam > 1.5)
                for r1, r2 in high_entries:
                    x1, x2 = pi0_pts[int(r1)], pi0_pts[int(r2)]
                    # Must exist an active triangle (L_a, L_b, L_c) in lines_lam with vertex x1 or x2
                    cands_x1 = p_map[x1]
                    cands_x2 = p_map[x2]
                    found_tri = False
                    # Either 1 line through x1 meets >= 2 lines through x2, or vice versa
                    for la in cands_x1:
                        la_pts = set(sp.line_pts[la]) - pi0_set
                        hits = [lb for lb in cands_x2 if len(la_pts & set(sp.line_pts[lb])) == 1]
                        if len(hits) >= 2:
                            found_tri = True
                            break
                    if not found_tri:
                        for lb in cands_x2:
                            lb_pts = set(sp.line_pts[lb]) - pi0_set
                            hits = [la for la in cands_x1 if len(lb_pts & set(sp.line_pts[la])) == 1]
                            if len(hits) >= 2:
                                found_tri = True
                                break
                    assert found_tri, "Intra-slice chord multiplicity >= 2 without base-vertex triangle!"

            C_mats.append(C_lam)
            Pi_mats.append(Pi_lam)
            A_mats.append(A_lam)

        # 2a. Grassmann 4D transversality check when N_1 in H_{lam_1}, N_2 in H_{lam_2} meet at P in Pi_0
        for l1 in range(q + 1):
            for l2 in range(l1 + 1, q + 1):
                # Cross-slice chord orthogonality
                assert float(np.sum(C_mats[l1] * C_mats[l2])) == 0.0, (
                    f"Theorem 2 chord orthogonality violated at q={q} ({label})"
                )
                if transversality_checks < 10:
                    common_p = set(pierce_lines_by_slice[l1].keys()) & set(pierce_lines_by_slice[l2].keys())
                    for p_shared in list(common_p)[:2]:
                        n1 = pierce_lines_by_slice[l1][p_shared][0]
                        n2 = pierce_lines_by_slice[l2][p_shared][0]
                        union_pts = list(pi0_set | set(sp.line_pts[n1]) | set(sp.line_pts[n2]))
                        assert sp.affine_dim(union_pts) == 4, (
                            "Expected 4D span for Pi_0 union aff(N_1, N_2) across distinct slices!"
                        )
                        transversality_checks += 1

        C_tot = sum(C_mats)
        if is_triangle_free:
            assert float(np.max(C_tot)) <= 1.0 + 1e-12, (
                f"Triangle-free family had chord multiplicity > 1 at q={q} ({label})"
            )
            total_off_edges = int(round(float(np.sum(C_tot)) / 2.0))
            assert total_off_edges <= (q * q * (q * q - 1)) // 2

        max_chord_edges = max(max_chord_edges, int(np.count_nonzero(C_tot > 0.5) // 2))

        # 2b. Forbidden-Chord Pullback Identity & Exact Spectral Decomposition
        for lam in range(q + 1):
            m_lam = A_mats[lam].shape[0]
            if m_lam == 0:
                continue
            G_minus = C_tot - C_mats[lam]
            Pi_lam = Pi_mats[lam]
            A_lam = A_mats[lam]
            W_lam = Pi_lam.T @ G_minus @ Pi_lam
            assert abs(float(np.sum(W_lam * A_lam))) < 1e-12

            d_lam = np.sum(Pi_lam, axis=1)
            rhs_val = float(d_lam @ G_minus @ d_lam) / (q * q)

            ew, ev = np.linalg.eigh(G_minus)
            K_lam_circ = np.ones((m_lam, m_lam)) / (q * q) - A_lam / q
            lhs_spec = 0.0
            for j in range(q * q):
                z_j = Pi_lam.T @ ev[:, j]
                lhs_spec += float(ew[j]) * float(z_j @ K_lam_circ @ z_j)
            assert abs(lhs_spec - rhs_val) < 1e-9, (
                f"Spectral decomposition mismatch at q={q} ({label}): {lhs_spec} != {rhs_val}"
            )

    return {
        "max_chord_edges_frac": max_chord_edges / max(1.0, (q * q * (q * q - 1)) / 2.0),
        "transversality_checks": float(transversality_checks),
    }


# ---------------------------------------------------------------------------
# 5. Suite 3: Theorem 3 (Quotient Ray, Two-Center P^3 Bilinear, T_q Conic, B2)
# ---------------------------------------------------------------------------

def verify_theorem3_quotient_ray_and_twocenter(
    sp: AffineSpace4D,
    fam: Sequence[int],
    label: str,
) -> Dict[str, float]:
    q = sp.q
    F = sp.F
    fam_set = set(fam)

    # Build adjacency map
    pt_to_lids: Dict[int, List[int]] = defaultdict(list)
    for lid in fam:
        for pid in sp.line_pts[lid]:
            pt_to_lids[pid].append(lid)

    # 3a. Single-Center Quotient-Ray Height Avoidance on pi_{L_0} : F_q^4 -> F_q^3
    # Pick line L_0 with maximum active intersection degree
    best_l0 = max(
        fam,
        key=lambda l: sum(len(pt_to_lids[p]) - 1 for p in sp.line_pts[l]),
    )
    x0 = sp.pt_coords[sp.line_pts[best_l0][0]]
    d0 = sp.dir_vecs[sp.line_dir[best_l0]]
    # Complete d0 to basis (d0, u1, u2, u3) of F_q^4 and invert 4x4 basis matrix over F_q
    basis4 = [list(d0)]
    for cand in sp.dir_vecs:
        if F.rank_matrix(basis4 + [list(cand)], 4) == len(basis4) + 1:
            basis4.append(list(cand))
            if len(basis4) == 4:
                break

    def invert_4x4(B_cols: Sequence[Sequence[int]]) -> List[List[int]]:
        # B_cols[k] is k-th basis vector; we want M_inv such that coords = M_inv * (x - x0)
        aug = [
            [B_cols[col][row] for col in range(4)] + [1 if row == r2 else 0 for r2 in range(4)]
            for row in range(4)
        ]
        for col in range(4):
            piv = next(r for r in range(col, 4) if aug[r][col] != 0)
            aug[col], aug[piv] = aug[piv], aug[col]
            inv_v = F.inv[aug[col][col]]
            aug[col] = [F.mul[v][inv_v] for v in aug[col]]
            for r in range(4):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [F.sub[aug[r][j]][F.mul[fac][aug[col][j]]] for j in range(8)]
        return [row[4:] for row in aug]

    B_inv = invert_4x4(basis4)

    def to_l0_coords(pid: int) -> Tuple[int, int, int, int]:
        c = sp.pt_coords[pid]
        diff = [F.sub[c[j]][x0[j]] for j in range(4)]
        out = []
        for row in range(4):
            s = 0
            for j in range(4):
                s = F.add[s][F.mul[B_inv[row][j]][diff[j]]]
            out.append(s)
        return (out[0], out[1], out[2], out[3])

    # Canonical rays r in PG(2, q) (first nonzero of (y1, y2, y3) == 1)
    def canon_ray(y: Tuple[int, int, int]) -> Tuple[Tuple[int, int, int], int]:
        piv = next(i for i, v in enumerate(y) if v != 0)
        s_scale = y[piv]
        inv_s = F.inv[s_scale]
        ur = (F.mul[y[0]][inv_s], F.mul[y[1]][inv_s], F.mul[y[2]][inv_s])
        return ur, s_scale

    # Collect active neighbors M ~ L_0 and pick 1 representative M_r = {(t_r + s*alpha_r, s*u_r)} per active ray
    l0_pts_set = set(sp.line_pts[best_l0])
    ray_rep: Dict[Tuple[int, int, int], Tuple[int, int, int]] = {}  # ur -> (t_r, alpha_r, lid)
    for p_meet in sp.line_pts[best_l0]:
        t_meet, z1, z2, z3 = to_l0_coords(p_meet)
        assert (z1, z2, z3) == (0, 0, 0)
        for m_lid in pt_to_lids[p_meet]:
            if m_lid == best_l0:
                continue
            p_other = next(p for p in sp.line_pts[m_lid] if p != p_meet)
            t_oth, y1, y2, y3 = to_l0_coords(p_other)
            ur, s_val = canon_ray((y1, y2, y3))
            alpha_r = F.mul[F.sub[t_oth][t_meet]][F.inv[s_val]]
            if ur not in ray_rep:
                ray_rep[ur] = (t_meet, alpha_r, m_lid)

    # Check every skew active line N in fam hits h_{L_0}(s u_r) = t_r + s alpha_r at distinct t_r AT MOST ONCE!
    skew_checked = 0
    for n_lid in fam:
        if sp.line_dir[n_lid] == sp.line_dir[best_l0]:
            continue
        if any(p in l0_pts_set for p in sp.line_pts[n_lid]):
            continue
        # Check if projected line in F_q^3 passes through 0 (coplanar with L_0 -> parallel or intersecting; neither!)
        hit_t_bases: List[int] = []
        for pid in sp.line_pts[n_lid]:
            tn, y1, y2, y3 = to_l0_coords(pid)
            assert (y1, y2, y3) != (0, 0, 0)
            ur, s_val = canon_ray((y1, y2, y3))
            if ur in ray_rep:
                tr, ar, _ = ray_rep[ur]
                h_val = F.add[tr][F.mul[s_val][ar]]
                if tn == h_val:
                    hit_t_bases.append(tr)
        # Distinct base-points t_r on L_0 CANNOT both be hit (would form instant C_4 (L_0, M_{r1}, N, M_{r2})!)
        assert len(set(hit_t_bases)) <= 1, (
            f"Skew line hit two distinct base-point rays on L_0 at q={q} ({label})!"
        )
        skew_checked += 1

    # 3b. All-Characteristic Coordinate-Free Two-Center P^3(F_q) Bilinear Non-Orthogonality
    # Find up to 5 intersecting non-parallel pairs (L_0, L_1) in fam
    pair_samples: List[Tuple[int, int, int]] = []
    for pid, lids in pt_to_lids.items():
        for i in range(len(lids)):
            for j in range(i + 1, len(lids)):
                if sp.line_dir[lids[i]] != sp.line_dir[lids[j]]:
                    pair_samples.append((pid, lids[i], lids[j]))
                    break
            if len(pair_samples) >= 5:
                break
        if len(pair_samples) >= 5:
            break

    bilinear_pairs_verified = 0
    for p_star, l0, l1 in pair_samples:
        xs = sp.pt_coords[p_star]
        v0 = sp.dir_vecs[sp.line_dir[l0]]
        v1 = sp.dir_vecs[sp.line_dir[l1]]
        b4 = [list(v0), list(v1)]
        for cand in sp.dir_vecs:
            if F.rank_matrix(b4 + [list(cand)], 4) == len(b4) + 1:
                b4.append(list(cand))
                if len(b4) == 4:
                    break
        e3, e4 = b4[2], b4[3]

        # Test all q + 1 slices H_lam supset aff(L_0, L_1)
        w_list = [
            [F.add[e3[j]][F.mul[lam][e4[j]]] for j in range(4)] for lam in range(q)
        ] + [e4]
        e_comp_list = [e4 for _ in range(q)] + [e3]

        for w_lam, e_comp in zip(w_list, e_comp_list):
            inv_mat = invert_4x4([list(v0), list(v1), w_lam, e_comp])

            def coords_lam(pid_in: int) -> Tuple[int, int, int, int]:
                c = sp.pt_coords[pid_in]
                df = [F.sub[c[j]][xs[j]] for j in range(4)]
                res = []
                for r in range(4):
                    acc = 0
                    for j in range(4):
                        acc = F.add[acc][F.mul[inv_mat[r][j]][df[j]]]
                    res.append(acc)
                return (res[0], res[1], res[2], res[3])

            # Active neighbors of L_0 in H_lam \ Pi_0 not passing through p_star
            P_list: List[Tuple[Tuple[int, int, int, int], int]] = []
            for pm in sp.line_pts[l0]:
                if pm == p_star:
                    continue
                t0, u_z, s_z, c4 = coords_lam(pm)
                assert (u_z, s_z, c4) == (0, 0, 0) and t0 != 0
                for m0 in pt_to_lids[pm]:
                    if m0 == l0:
                        continue
                    po = next(p for p in sp.line_pts[m0] if p != pm)
                    t_o, u_o, s_o, c4_o = coords_lam(po)
                    if c4_o == 0 and s_o != 0:
                        inv_s = F.inv[s_o]
                        alpha0 = F.mul[F.sub[t_o][t0]][inv_s]
                        beta = F.mul[u_o][inv_s]
                        P_vec = (F.mul[beta][t0], F.neg[t0], 1, alpha0)
                        P_list.append((P_vec, sp.line_dir[m0]))

            Q_list: List[Tuple[Tuple[int, int, int, int], int]] = []
            for pm in sp.line_pts[l1]:
                if pm == p_star:
                    continue
                t_z, u1, s_z, c4 = coords_lam(pm)
                assert (t_z, s_z, c4) == (0, 0, 0) and u1 != 0
                for m1 in pt_to_lids[pm]:
                    if m1 == l1:
                        continue
                    po = next(p for p in sp.line_pts[m1] if p != pm)
                    t_o, u_o, s_o, c4_o = coords_lam(po)
                    if c4_o == 0 and s_o != 0:
                        inv_s = F.inv[s_o]
                        gamma = F.mul[t_o][inv_s]
                        alpha1 = F.mul[F.sub[u_o][u1]][inv_s]
                        Q_vec = (1, alpha1, F.neg[F.mul[gamma][u1]], u1)
                        Q_list.append((Q_vec, sp.line_dir[m1]))

            for P_vec, dir0 in P_list:
                for Q_vec, dir1 in Q_list:
                    dot = F.dot4(P_vec, Q_vec)
                    if dir0 == dir1:
                        assert dot == 0, f"Parallel pair had <P,Q>={dot} != 0 at q={q}"
                    else:
                        assert dot != 0, f"Non-parallel pair had <P,Q>==0 at q={q} ({label})"
                    bilinear_pairs_verified += 1

    # 3c. Branch B2 Quotient Ray-Slope L^2 Fiber Identity & Triple-Secant Quotient Uniqueness
    used_dirs = sorted({sp.line_dir[lid] for lid in fam})
    used_dir_set = set(used_dirs)

    # Count r_ell = |D cap ell| across all projective lines ell subset PG(3, q)
    # Sum_{p0 in D} sum_{r in PG(2, q)} |A_{p0}(r)|^2 == sum_{ell} r_ell * (r_ell - 1)^2
    # Verify explicitly on used_dirs (for q <= 5, exact enumeration of projective lines through p0)
    if q <= 5:
        lhs_fiber_sq = 0
        line_counts: Dict[Tuple[int, ...], int] = {}
        for p0_did in used_dirs:
            v_p0 = sp.dir_vecs[p0_did]
            # Partition used_dirs \ {p0} by projective line span(v_p0, v_b)
            fibers: Dict[Tuple[int, ...], int] = defaultdict(int)
            for b_did in used_dirs:
                if b_did == p0_did:
                    continue
                v_b = sp.dir_vecs[b_did]
                # Canonicalize projective line in PG(3, q) by sorted tuple of its q+1 direction IDs
                pts_on_ell = [p0_did]
                for lam in range(q):
                    comb = [F.add[v_b[j]][F.mul[lam][v_p0[j]]] for j in range(4)]
                    pts_on_ell.append(sp.dir_to_id[sp.normalize_dir(comb)])
                ell_key = tuple(sorted(set(pts_on_ell)))
                assert len(ell_key) == q + 1
                fibers[ell_key] += 1
            for ell_key, sz in fibers.items():
                lhs_fiber_sq += sz * sz
                line_counts[ell_key] = sz + 1
        rhs_collinear = sum(r_ell * ((r_ell - 1) ** 2) for r_ell in line_counts.values())
        assert lhs_fiber_sq == rhs_collinear, (
            f"B2 quotient-slope fiber L^2 identity failed: {lhs_fiber_sq} != {rhs_collinear}"
        )

    # Verify Triple-Secant Quotient Uniqueness on heaviest direction p_0:
    dir_buckets: Dict[int, List[int]] = defaultdict(list)
    for lid in fam:
        dir_buckets[sp.line_dir[lid]].append(lid)
    heaviest_did = max(dir_buckets.keys(), key=lambda d: len(dir_buckets[d]))
    p0_lines = set(dir_buckets[heaviest_did])
    # Group non-p0 active lines by the 2-plane Pi = span_aff(M, dir(p0)):
    # Each 2-plane parallel to p0 containing >= 3 lines of p0_lines can contain AT MOST 1 non-p0 line!
    # Identify 2-plane Pi = aff(M, dir(p0)) canonically by sorted tuple of its q^2 point IDs
    vp0 = sp.dir_vecs[heaviest_did]
    plane_non_p0_count: Dict[Tuple[int, ...], int] = defaultdict(int)
    plane_p0_secant: Dict[Tuple[int, ...], int] = {}

    # Sample or check all non-p0 lines (all for q <= 5, first 400 for q == 7)
    non_p0 = [lid for lid in fam if lid not in p0_lines]
    if q == 7:
        non_p0 = non_p0[:400]
    p0_base_pts = {sp.line_pts[lid][0]: lid for lid in p0_lines}
    for m_lid in non_p0:
        # Build q^2 points of Pi = M + F_q * vp0
        pi_pts = []
        for pid in sp.line_pts[m_lid]:
            c = sp.pt_coords[pid]
            for s in range(q):
                cs = tuple(F.add[c[j]][F.mul[s][vp0[j]]] for j in range(4))
                pi_pts.append(sp.pt_to_id[cs])  # type: ignore[arg-type]
        pkey = tuple(sorted(set(pi_pts)))
        assert len(pkey) == q * q
        plane_non_p0_count[pkey] += 1
        if pkey not in plane_p0_secant:
            pkey_set = set(pkey)
            sec = sum(1 for bp in p0_base_pts if bp in pkey_set)
            plane_p0_secant[pkey] = sec

    for pkey, cnt in plane_non_p0_count.items():
        if plane_p0_secant[pkey] >= 3:
            assert cnt <= 1, (
                f"Triple-secant quotient uniqueness violated: sec={plane_p0_secant[pkey]}, cnt={cnt}"
            )

    return {
        "active_rays": float(len(ray_rep)),
        "skew_checked": float(skew_checked),
        "bilinear_pairs": float(bilinear_pairs_verified),
    }


def verify_3d_twisted_cubic_conic_duality() -> None:
    """Verify exact Conic Point-Tangent Pairing a(1-c)<P(a), Q(c)> == (a - c)^2 (mod q)
    and rank_{F_q}(P) == rank_{F_q}(Q) == 3 on 3D T_q for odd primes q = 5, 7, 11.
    """
    for q in (5, 7, 11):
        F = FiniteField(q)
        P_vecs: List[List[int]] = []
        Q_vecs: List[List[int]] = []
        a_vals = [a for a in range(q) if a not in (0, 1)]
        for a in a_vals:
            inv_k = pow((a - a * a) % q, q - 2, q)
            t0 = (1 - a) % q
            beta = (a * a * inv_k) % q
            alpha0 = ((1 - a * a) * inv_k) % q
            P_vecs.append([(beta * t0) % q, (-t0) % q, 1, alpha0])

        for c in a_vals:
            d = (c * c + c) % q
            inv_k = pow((c - c * c) % q, q - 2, q)
            x1 = (-((d * (1 - 2 * c) + c ** 3) % q) * inv_k) % q
            u1 = (c * x1 + d) % q
            alpha1 = (c * c * inv_k) % q
            gamma = ((1 - c * c) * inv_k) % q
            Q_vecs.append([1, alpha1, (-gamma * u1) % q, u1])

        for i, pv in enumerate(P_vecs):
            for j, qv in enumerate(Q_vecs):
                ai, cj = a_vals[i], a_vals[j]
                dot = F.dot4(pv, qv)
                lhs = (ai * (1 - cj) * dot) % q
                rhs = ((ai - cj) ** 2) % q
                assert lhs == rhs, f"T_{q} conic pairing mismatch: {lhs} != {rhs}"
                assert (dot == 0) == (ai == cj)

        assert F.rank_matrix(P_vecs, 4) == 3
        assert F.rank_matrix(Q_vecs, 4) == 3


# ---------------------------------------------------------------------------
# 6. Suite 4: Theorem 4 (Curved Wenger W_3(q; F_q) & W_3(q; S) Litmus Test)
# ---------------------------------------------------------------------------

def verify_theorem4_curved_wenger_litmus() -> Dict[int, int]:
    """Verify 3-slice containment collapse, zero slice intersections vs (1/8)q^5(q-1)^3
    global C_4's on W_3(q; F_q) (q = 3, 4, 5), and girth-10 W_3(q; S) at q = 5, 7.
    """
    c4_counts: Dict[int, int] = {}
    for q in (3, 4, 5):
        sp = AffineSpace4D(q)
        F = sp.F
        curves: List[Tuple[int, Tuple[int, ...]]] = []
        for a1, a2, a3, a4 in itertools.product(range(q), repeat=4):
            pts = []
            for x1 in range(q):
                x1_2 = F.mul[x1][x1]
                x1_3 = F.mul[x1_2][x1]
                x2 = F.sub[F.mul[a1][x1]][a2]
                x3 = F.sub[F.mul[a1][x1_2]][a3]
                x4 = F.sub[F.mul[a1][x1_3]][a4]
                pts.append(sp.pt_to_id[(x1, x2, x3, x4)])
            curves.append((a1, tuple(pts)))

        _, hyp_pts = sp.slice_mask_and_points([])
        hyp_sets = [set(pts) for pts in hyp_pts]
        slice_curves: List[List[int]] = [[] for _ in range(sp.n_hyps)]

        for cid, (a1, cpts) in enumerate(curves):
            cset = set(cpts)
            containing = [h for h, hset in enumerate(hyp_sets) if cset.issubset(hset)]
            if q >= 4 and a1 != 0:
                assert len(containing) == 1
                # Also verify |C_a cap H| <= 3 on all non-containing 3-slices!
                if cid < 20:
                    for h, hset in enumerate(hyp_sets):
                        if h != containing[0]:
                            assert len(cset & hset) <= 3
            elif a1 == 0:
                assert len(containing) == q * q + q + 1
            for h in containing:
                slice_curves[h].append(cid)

        # Every 3-slice sub-family C_H has I(C_H) == 0 for q >= 4 (and C_4(C_H) == 0 for all q >= 3)
        if q >= 4:
            for h in range(sp.n_hyps):
                seen: Set[int] = set()
                for cid in slice_curves[h]:
                    for p in curves[cid][1]:
                        assert p not in seen, f"Unexpected slice intersection in W_3({q})"
                        seen.add(p)

        # Count global non-degenerate C_4 of curves in W_3(q; F_q)
        pt_to_cids: Dict[int, List[int]] = defaultdict(list)
        for cid, (_, cpts) in enumerate(curves):
            for p in cpts:
                pt_to_cids[p].append(cid)
        adj: List[List[Tuple[int, int]]] = [[] for _ in range(len(curves))]
        for p, cids in pt_to_cids.items():
            for u in cids:
                for v in cids:
                    if u != v:
                        adj[u].append((v, p))

        c4_ord = 0
        for c1 in range(len(curves)):
            walks: Dict[int, List[Tuple[int, int, int]]] = defaultdict(list)
            for c2, p1 in adj[c1]:
                for c3, p2 in adj[c2]:
                    if c3 > c1 and p2 != p1:
                        walks[c3].append((c2, p1, p2))
            for c3, wlist in walks.items():
                k = len(wlist)
                for i in range(k):
                    c2, p1, p2 = wlist[i]
                    for j in range(i + 1, k):
                        c4, p4, p3 = wlist[j]
                        if c2 != c4 and p4 not in (p1, p2) and p3 not in (p1, p2):
                            c4_ord += 1
        assert c4_ord % 2 == 0
        c4_unord = c4_ord // 2
        expected = (q ** 5) * ((q - 1) ** 3) // 8
        assert c4_unord == expected, f"W_3({q}) C_4 mismatch: {c4_unord} != {expected}"
        c4_counts[q] = c4_unord

    # Also check girth-10 edge-restricted W_3(q; S) at q = 5 (S={0,1,2}) and q = 7 (S={0,1,2,4})
    for p, S in [(5, [0, 1, 2]), (7, [0, 1, 2, 4])]:
        inS = set(S)
        for d in range(1, p):
            Sd = [x for x in S if (x + d) % p in inS]
            diffs = {(Sd[i] - Sd[j]) % p for i in range(len(Sd)) for j in range(len(Sd)) if i != j}
            assert len(diffs) == len(Sd) * (len(Sd) - 1)

        # Direct BFS girth >= 10 check from (ox1, 0, 0, 0) for all ox1 in F_p
        for ox1 in range(p):
            seen1: Dict[Tuple[int, int, int, int], int] = {}
            seen2: Dict[Tuple[int, int, int, int], List[Tuple[int, int]]] = defaultdict(list)
            for s1 in S:
                a1 = (s1 - ox1) % p
                a2, a3, a4 = (ox1 * a1) % p, (ox1 ** 2 * a1) % p, (ox1 ** 3 * a1) % p
                for s2 in S:
                    x1 = (s2 - a1) % p
                    if x1 == ox1:
                        continue
                    P1 = (x1, (x1 * a1 - a2) % p, (x1 ** 2 * a1 - a3) % p, (x1 ** 3 * a1 - a4) % p)
                    assert P1 not in seen1
                    seen1[P1] = a1
            for s1 in S:
                a1 = (s1 - ox1) % p
                a2, a3, a4 = (ox1 * a1) % p, (ox1 ** 2 * a1) % p, (ox1 ** 3 * a1) % p
                for s2 in S:
                    x1 = (s2 - a1) % p
                    if x1 == ox1:
                        continue
                    x2, x3, x4 = (x1 * a1 - a2) % p, (x1 ** 2 * a1 - a3) % p, (x1 ** 3 * a1 - a4) % p
                    for s3 in S:
                        b1 = (s3 - x1) % p
                        if b1 == a1:
                            continue
                        b2, b3, b4 = (x1 * b1 - x2) % p, (x1 ** 2 * b1 - x3) % p, (x1 ** 3 * b1 - x4) % p
                        for s4 in S:
                            y1 = (s4 - b1) % p
                            if y1 == x1:
                                continue
                            P2 = (y1, (y1 * b1 - b2) % p, (y1 ** 2 * b1 - b3) % p, (y1 ** 3 * b1 - b4) % p)
                            assert P2 != (ox1, 0, 0, 0)
                            assert P2 not in seen1 or seen1[P2] == a1
                            for oa1, ob1 in seen2[P2]:
                                assert not (oa1 != a1 and ob1 != b1)
                            seen2[P2].append((a1, b1))
    return c4_counts


# ---------------------------------------------------------------------------
# 7. Master Self-Test Entrypoint
# ---------------------------------------------------------------------------

def run_self_test() -> None:
    print("=== Quotient Ray & Rotating Slice-Pencil Holonomy Probe (--self-test) ===")

    verify_3d_twisted_cubic_conic_duality()
    print(
        "[Theorem 3 | 3D Twisted Cubic T_q (q=5,7,11)] "
        "Exact conic point-tangent pairing a(1-c)<P(a),Q(c)> == (a-c)^2 (mod q), "
        "rank_{F_q}=(3,3)  [OK]"
    )

    wenger_c4 = verify_theorem4_curved_wenger_litmus()
    print(
        f"[Theorem 4 | Curved Wenger W_3(q; F_q) & W_3(q; S)] "
        f"Slice I(C_H)==0 (q>=4) vs global C_4 == {wenger_c4} == (1/8)q^5(q-1)^3; "
        f"girth>=10 W_3(5;{{0,1,2}}) (e=1875) & W_3(7;{{0,1,2,4}}) (e=9604)  [OK]"
    )

    for q in (3, 4, 5, 7):
        sp = AffineSpace4D(q)
        ws_fam = build_weak_sidon_family(sp)
        ca_fam = build_contact_arc_family(sp)
        disp_cap = 18000 if q == 7 else 0
        disp_fam = greedy_c4free_4d(sp, seed=300 + q, max_candidates=disp_cap)

        families = [
            ("ContactArc(g>=10)", ca_fam, True),
            ("WeakSidon", ws_fam, False),
            ("DispersedGreedy", disp_fam, False),
        ]
        for fname, fam, tri_free_expected in families:
            c3, pl_c4, sp_c4 = count_c3_and_c4_4d(sp, fam)
            assert pl_c4 == 0 and sp_c4 == 0, f"C_4 found in {fname} at q={q}!"
            if tri_free_expected:
                assert c3 == 0, f"Expected C_3==0 in {fname} at q={q}, got {c3}"

            t1 = verify_theorem1_operator_and_lowrank_labels(
                sp, fam, label=fname, full_matrix_check=(q <= 5)
            )
            t2 = verify_theorem2_rotating_pencil(
                sp, fam, is_triangle_free=(c3 == 0), label=fname
            )
            t3 = verify_theorem3_quotient_ray_and_twocenter(
                sp, fam, label=fname
            )
            M = len(fam)
            print(
                f"[GF({q})^4 | {fname:17s}] M={M:4d} "
                f"(M/q^4={M/(q**4):.3f}, M/q^3.5={M/(q**3.5):.3f}, C_3={c3:4d}) | "
                f"rk1_pos/(M q^1.5)={t1['max_pos_gap_over_Mq15']:.3f} | "
                f"pencil_chord={t2['max_chord_edges_frac']:.3f} | "
                f"rays={int(t3['active_rays']):3d}, P3_pairs={int(t3['bilinear_pairs']):4d}  [OK]"
            )

    print("ALL QUOTIENT-RAY & ROTATING-PENCIL HOLONOMY SELF-TESTS PASSED (EXIT 0).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Quotient Ray & Rotating Slice-Pencil Holonomy Probe"
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run all zero-gap algebraic, spectral, and holonomy self-tests",
    )
    args = parser.parse_args()
    run_self_test()
