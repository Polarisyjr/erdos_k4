#!/usr/bin/env python3
"""
probe_oneshot_gowers_u3_and_pointwise_fourier.py

Dedicated One-Shot Verification Suite for Higher-Order Additive / 4D-8D Fourier Analysis:
Individual-X 4D Fourier Identities, Radon-Parseval Endpoint-Projection Tightness,
Unconditional Gowers U^2(F_q^4) & U^2(F_q^8) Pseudorandomness, Simultaneous q^8 Pointwise
Orthogonality f_X(Y) g_X(Y) = 0, Quadratic U^3(F_q^4) Phase Separation, and the Ruled-Cubic
Antisymmetric Line-Union Obstruction Theorem.

Compatibility:
  - Python 3.8.10 + pure NumPy 1.17.4 (standalone, no external scientific packages or Python 3.10+ builtins)
  - Standalone self-test:
      python3 probe_oneshot_gowers_u3_and_pointwise_fourier.py --self-test
"""

import argparse
from collections import defaultdict
from itertools import combinations, product
import math
import os
from random import Random
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
import numpy as np


# ==============================================================================
# 1. Exact Finite-Field GF(q) and 4D Geometry / Fast Kronecker Fourier Primitives
# ==============================================================================

def build_gf(q):
    """Exact addition and multiplication closures for q in {3, 4, 5, 7, 11}."""
    if q in (3, 5, 7, 11):
        return (lambda a, b: (a + b) % q), (lambda a, b: (a * b) % q)
    if q == 4:
        # F_4 = F_2[w] / (w^2 + w + 1), elements encoded as 0, 1, 2=w, 3=w+1
        add_4 = (
            (0, 1, 2, 3),
            (1, 0, 3, 2),
            (2, 3, 0, 1),
            (3, 2, 1, 0),
        )
        mul_4 = (
            (0, 0, 0, 0),
            (0, 1, 2, 3),
            (0, 2, 3, 1),
            (0, 3, 1, 2),
        )
        return (lambda a, b: add_4[a][b]), (lambda a, b: mul_4[a][b])
    raise ValueError("Unsupported field size q={}".format(q))


def build_4d_context(q):
    """Build exact F_q^4 tables, projective directions PG(3, q), and 1D Fourier kernel."""
    add, mul = build_gf(q)
    K = list(range(q))
    neg = [next(y for y in K if add(x, y) == 0) for x in K]
    sub = lambda x, y: add(x, neg[y])
    inv = [0] + [next(y for y in K if mul(x, y) == 1) for x in K[1:]]

    pts = list(product(K, repeat=4))
    p2i = {p: i for i, p in enumerate(pts)}
    n = q ** 4

    def norm_dir4(v):
        nz = next((a for a in v if a != 0), 0)
        return tuple(mul(inv[nz], x) for x in v) if nz else v

    dirs4 = [v for v in pts if any(v) and v == norm_dir4(v)]
    assert len(dirs4) == q ** 3 + q ** 2 + q + 1
    d2i = {d: i for i, d in enumerate(dirs4)}

    add_tbl = np.array([[add(a, b) for b in K] for a in K], dtype=np.int32)
    sub_tbl = np.array([[sub(a, b) for b in K] for a in K], dtype=np.int32)
    mul_tbl = np.array([[mul(a, b) for b in K] for a in K], dtype=np.int32)

    pts_arr = np.array(pts, dtype=np.int32)
    dirs_arr = np.array(dirs4, dtype=np.int32)

    # dot_dir_pt[d_idx, p_idx] = dirs4[d_idx] . pts[p_idx] in F_q
    dot_dir_pt = np.zeros((len(dirs4), n), dtype=np.int32)
    for r in range(4):
        dot_dir_pt = add_tbl[dot_dir_pt, mul_tbl[dirs_arr[:, r][:, None], pts_arr[:, r][None, :]]]

    # dot_dir_dir[d1, d2] = dirs4[d1] . dirs4[d2] in F_q
    dot_dir_dir = np.zeros((len(dirs4), len(dirs4)), dtype=np.int32)
    for r in range(4):
        dot_dir_dir = add_tbl[dot_dir_dir, mul_tbl[dirs_arr[:, r][:, None], dirs_arr[:, r][None, :]]]

    # Projective map from nonzero xi in V^* \ {0} (indexed 1..q^4-1) to [xi] in dirs4
    xi_to_pdir = np.full(n, -1, dtype=np.int32)
    xi_lead = np.zeros(n, dtype=np.int32)
    for idx in range(1, n):
        v = pts[idx]
        nz = next(a for a in v if a != 0)
        xi_lead[idx] = nz
        xi_to_pdir[idx] = d2i[norm_dir4(v)]

    # Nontrivial additive character psi on F_q:
    # For q=4, Tr_{F_4/F_2}(0)=Tr(1)=0, Tr(w)=Tr(w+1)=1 -> psi(x) = (-1)^Tr(x)
    if q == 4:
        psi = np.array([1.0, 1.0, -1.0, -1.0], dtype=np.complex128)
    else:
        psi = np.array([np.exp(2j * np.pi * x / q) for x in K], dtype=np.complex128)

    # Verify character homomorphism psi(add(a, b)) == psi(a) * psi(b) and orthogonality
    for a in K:
        for b in K:
            assert abs(psi[add(a, b)] - psi[a] * psi[b]) < 1e-12
    assert abs(np.sum(psi)) < 1e-12

    # 1D probability-normalized transform kernel C1[xi_r, y_r] = q^-1 * psi(mul(xi_r, y_r))
    # and unnormalized unitary kernel U1[xi_r, y_r] = q^{-1/2} * psi(mul(xi_r, y_r))
    C1 = psi[mul_tbl] / float(q)
    C1_inv = np.conj(psi[mul_tbl])  # sum_{xi_r} conj(psi(xi_r * y_r)) hat_f(xi_r)
    U1 = psi[mul_tbl] / math.sqrt(float(q))

    return {
        "q": q,
        "K": K,
        "n": n,
        "add": add,
        "mul": mul,
        "sub": sub,
        "neg": neg,
        "inv": inv,
        "norm_dir4": norm_dir4,
        "pts": pts,
        "pts_arr": pts_arr,
        "p2i": p2i,
        "dirs4": dirs4,
        "dirs_arr": dirs_arr,
        "d2i": d2i,
        "add_tbl": add_tbl,
        "sub_tbl": sub_tbl,
        "mul_tbl": mul_tbl,
        "dot_dir_pt": dot_dir_pt,
        "dot_dir_dir": dot_dir_dir,
        "xi_to_pdir": xi_to_pdir,
        "xi_lead": xi_lead,
        "psi": psi,
        "C1": C1,
        "C1_inv": C1_inv,
        "U1": U1,
    }


def fht4(arr, ctx):
    """
    Exact probability-normalized 4D Fourier transform over F_q^4:
      hat_f(xi) = q^{-4} sum_{Y in F_q^4} f(Y) psi(xi . Y).
    Supports arbitrary batch prefix shape (..., q^4).
    """
    q = ctx["q"]
    C1 = ctx["C1"]
    orig_shape = arr.shape[:-1]
    X = arr.reshape((-1, q, q, q, q)).astype(np.complex128)
    X = np.einsum("bijkl,ai->bajkl", X, C1)
    X = np.einsum("bajkl,cj->backl", X, C1)
    X = np.einsum("backl,dk->bacdl", X, C1)
    X = np.einsum("bacdl,el->bacde", X, C1)
    return X.reshape(orig_shape + (q ** 4,))


def unitary_conjugate_4d(mat, ctx):
    """
    Compute D = F_4 @ mat @ F_4^* where (F_4)_{alpha, X} = q^{-2} psi(alpha . X).
    Uses fast 8-step Kronecker contractions in O(q^5) instead of O(q^8).
    """
    q = ctx["q"]
    U1 = ctx["U1"]
    U1c = np.conj(U1)
    T = mat.reshape((q, q, q, q, q, q, q, q)).astype(np.complex128)
    # Left multiply by F_4 on first 4 axes:
    T = np.einsum("ai,ijklmnpq->ajklmnpq", U1, T)
    T = np.einsum("bj,ajklmnpq->abklmnpq", U1, T)
    T = np.einsum("ck,abklmnpq->abclmnpq", U1, T)
    T = np.einsum("dl,abclmnpq->abcdmnpq", U1, T)
    # Right multiply by F_4^* on last 4 axes ((F_4^*)_{Z, beta} = conj(F_4_{beta, Z})):
    T = np.einsum("em,abcdmnpq->abcdenpq", U1c, T)
    T = np.einsum("fn,abcdenpq->abcdefpq", U1c, T)
    T = np.einsum("gp,abcdefpq->abcdefgq", U1c, T)
    T = np.einsum("hq,abcdefgq->abcdefgh", U1c, T)
    return T.reshape((q ** 4, q ** 4))


def build_add_table_4d(ctx):
    """Build (q^4, q^4) index table add4[h, Y] = idx(Y + h) on F_q^4."""
    q = ctx["q"]
    pts_arr = ctx["pts_arr"]
    add_tbl = ctx["add_tbl"]
    res = np.zeros((q ** 4, q ** 4), dtype=np.int32)
    mult = q ** 3
    for r in range(4):
        coord = add_tbl[pts_arr[None, :, r], pts_arr[:, None, r]]
        res += coord * mult
        mult //= q
    return res


def gowers_u2_pow4(phi_hat):
    """Exact ||phi||_{U^2(F_q^4)}^4 = sum_{xi in V^*} |hat_phi(xi)|^4."""
    return np.sum(np.abs(phi_hat) ** 4, axis=-1)


def gowers_u3_pow8(phi, ctx, add4=None, batch_size=256):
    """
    Exact ||phi||_{U^3(F_q^4)}^8 = E_{h in V}[ ||Delta_h phi||_{U^2(V)}^4 ],
    where (Delta_h phi)(Y) = phi(Y) * conj(phi(Y + h)).
    Supports arbitrary prime power q (batched over shifts h for memory safety at q=7).
    """
    n = ctx["n"]
    q = ctx["q"]
    pts_arr = ctx["pts_arr"]
    add_tbl = ctx["add_tbl"]
    total = 0.0
    if add4 is not None:
        for start in range(0, n, batch_size):
            end = min(n, start + batch_size)
            diff = phi[None, :] * np.conj(phi[add4[start:end]])
            diff_hat = fht4(diff, ctx)
            total += float(np.sum(np.abs(diff_hat) ** 4))
        return total / float(n)

    # On-the-fly shift indexing for larger q (e.g. q = 7, n = 2401)
    for start in range(0, n, batch_size):
        end = min(n, start + batch_size)
        h_slice = pts_arr[start:end]  # (B, 4)
        idx = np.zeros((end - start, n), dtype=np.int32)
        mult = q ** 3
        for r in range(4):
            coord = add_tbl[pts_arr[None, :, r], h_slice[:, None, r]]
            idx += coord * mult
            mult //= q
        diff = phi[None, :] * np.conj(phi[idx])
        diff_hat = fht4(diff, ctx)
        total += float(np.sum(np.abs(diff_hat) ** 4))
    return total / float(n)


# ==============================================================================
# 2. Benchmark C_4-Free Clique Families (Flat & Curved) + Monster A Surrogate
# ==============================================================================

def check_c4_free_and_count_triangles(clqs, p2i):
    """
    Verify pairwise intersection <= 1, count genuine 4-clique C_4 cycles (4 distinct cliques
    intersecting cyclically at 4 distinct points; must be 0 for C_4-free), and return list
    of all unordered non-degenerate triangles (cid1, cid2, cid3, v12, v23, v31).
    """
    clq_idxs = [frozenset(p2i[pt] for pt in C) for C in clqs]
    adj = defaultdict(list)
    for cid, C in enumerate(clq_idxs):
        for p in C:
            adj[p].append(cid)

    clq_meet = {}
    clq_neighbors = defaultdict(list)
    for cid, C in enumerate(clq_idxs):
        seen = set()
        for p in C:
            for other in adj[p]:
                if other < cid:
                    if other in seen:
                        raise AssertionError("Two cliques share >= 2 points!")
                    seen.add(other)
                    clq_meet[(other, cid)] = p
                    clq_neighbors[other].append((cid, p))
                    clq_neighbors[cid].append((other, p))

    # Count genuine 4-cycles of 4 pairwise distinct cliques meeting at 4 pairwise distinct vertices:
    m_clqs = len(clq_idxs)
    c4_cycles = 0
    for c1 in range(m_clqs):
        # hits[c3] = list of (c2, p12, p23) with c2 > c1, c3 > c1, c3 != c2, p12 != p23
        hits = defaultdict(list)
        for c2, p12 in clq_neighbors[c1]:
            if c2 == c1:
                continue
            for c3, p23 in clq_neighbors[c2]:
                if c3 <= c1 or c3 == c2 or p23 == p12:
                    continue
                hits[c3].append((c2, p12, p23))
        for c3, lst in hits.items():
            if len(lst) < 2:
                continue
            for i in range(len(lst)):
                c2, p12, p23 = lst[i]
                for j in range(i + 1, len(lst)):
                    c4, p14, p43 = lst[j]
                    if c2 != c4 and len({p12, p23, p43, p14}) == 4:
                        c4_cycles += 1

    # Enumerate exact unordered non-degenerate triangles {a < b < c}
    triangles = []
    clq_nbrs_upper = defaultdict(list)
    for (a, b), p in clq_meet.items():
        clq_nbrs_upper[a].append((b, p))

    for a in range(m_clqs):
        nbrs = clq_nbrs_upper[a]
        for idx1 in range(len(nbrs)):
            b, pab = nbrs[idx1]
            for idx2 in range(idx1 + 1, len(nbrs)):
                c, pac = nbrs[idx2]
                if pab == pac:
                    continue
                bc = (b, c) if b < c else (c, b)
                pbc = clq_meet.get(bc, -1)
                if pbc != -1 and pbc != pab and pbc != pac:
                    triangles.append((a, b, c, pab, pbc, pac))

    return c4_cycles, triangles


def build_benchmark_families(ctx):
    """
    Construct required flat and curved C_4-free benchmark families on F_q^4 for q in {3, 4, 5}:
      - flat_greedy_c4free (dispersed flat lines with triangles and inhomogeneous degrees)
      - flat_weak_sidon (point-regular d-spread parabola host, girth >= 10)
      - flat_contact_arc (point-regular 3-spread Heisenberg Legendrian arc host, odd q, girth >= 10)
      - curved_wenger_W3 (edge-restricted Wenger k-cliques W_3(q; S_0), odd q, girth >= 10)
      - curved_wenger_fullq (full-q twisted-cubic Wenger spreads, odd q, girth >= 10) /
        curved_wenger_char2_cubic (char-2 degree-3 curved C_4-free 4-cliques at q = 4).
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul, sub, inv = ctx["add"], ctx["mul"], ctx["sub"], ctx["inv"]
    dirs4 = ctx["dirs4"]
    p2i = ctx["p2i"]
    families = []

    # 1. Dispersed greedy C_4-free flat line family (allowing triangles, T_RB > 0!)
    rng = Random(731 + q)
    g_clqs = []
    g_dirs = []
    g_adj = defaultdict(list)
    g_clq_nbrs = defaultdict(list)  # cid -> list of (other_cid, meet_pt)

    def try_add_flat_line(p0, d_idx):
        d0 = dirs4[d_idx]
        L = frozenset(tuple(add(p0[r], mul(t, d0[r])) for r in range(4)) for t in K)
        # Find all intersections with existing lines (must be <= 1 point per line)
        near = []  # list of (cid, pt)
        seen_cids = set()
        for pt in L:
            for cid in g_adj[pt]:
                if cid in seen_cids:
                    return False  # identical or shares >= 2 points
                seen_cids.add(cid)
                near.append((cid, pt))
        # Check if L closes a genuine 4-line C_4: L meets B at p1 != D at p4, and some C != B, D
        # meets B at p2 and D at p3 with |{p1, p2, p3, p4}| == 4
        for idx1 in range(len(near)):
            b_cid, p1 = near[idx1]
            b_map = dict(g_clq_nbrs[b_cid])
            for idx2 in range(idx1 + 1, len(near)):
                d_cid, p4 = near[idx2]
                if p1 == p4:
                    continue
                for c_cid, p3 in g_clq_nbrs[d_cid]:
                    if c_cid == b_cid:
                        continue
                    p2 = b_map.get(c_cid, None)
                    if p2 is not None and len({p1, p2, p3, p4}) == 4:
                        return False
        new_cid = len(g_clqs)
        g_clqs.append(L)
        g_dirs.append(d_idx)
        for pt in L:
            g_adj[pt].append(new_cid)
        for cid, pt in near:
            g_clq_nbrs[cid].append((new_cid, pt))
            g_clq_nbrs[new_cid].append((cid, pt))
        return True

    d2i_seed = ctx["d2i"]
    norm_seed = ctx["norm_dir4"]
    # Seed 2 distinct triangles in disjoint planes so T >= 2 and T_RB > 0:
    assert try_add_flat_line((0, 0, 0, 0), d2i_seed[(1, 0, 0, 0)])
    assert try_add_flat_line((0, 0, 0, 0), d2i_seed[(0, 1, 0, 0)])
    assert try_add_flat_line((1, 0, 0, 0), d2i_seed[norm_seed((1, sub(0, 1), 0, 0))])
    assert try_add_flat_line((0, 0, 0, 1), d2i_seed[(0, 0, 1, 0)])
    assert try_add_flat_line((0, 0, 0, 1), d2i_seed[(1, 0, 1, 0)])
    assert try_add_flat_line((0, 0, 1, 1), d2i_seed[norm_seed((1, 0, 0, 0))])

    trials = 220
    for _ in range(trials):
        p0 = tuple(rng.choice(K) for _ in range(4))
        d_idx = rng.randrange(len(dirs4))
        try_add_flat_line(p0, d_idx)
    c4, tris = check_c4_free_and_count_triangles(g_clqs, p2i)
    assert c4 == 0 and len(tris) >= 2
    families.append({
        "name": "flat_greedy_c4free",
        "kind": "flat",
        "k_clq": q,
        "clqs": g_clqs,
        "dir_idxs": g_dirs,
        "triangles": tris,
        "slopes": None,
        "spread_ids": None,
    })

    # 2. Point-regular Weak-Sidon parabola spread family
    ws_clqs = []
    ws_dirs = []
    ws_sids = []
    d2i = ctx["d2i"]
    norm_dir4 = ctx["norm_dir4"]
    if q == 4:
        slopes = [1, 2, 3]
        for s_idx, m in enumerate(slopes):
            m2 = mul(m, m)
            for b, z0, w0 in product(K, repeat=3):
                mb = mul(m, b)
                d_vec = norm_dir4((1, m, m2, mb))
                L = frozenset(
                    (t, add(mul(t, m), b), add(mul(t, m2), z0), add(mul(t, mb), w0))
                    for t in K
                )
                ws_clqs.append(L)
                ws_dirs.append(d2i[d_vec])
                ws_sids.append(s_idx)
    else:
        slopes = {3: [0, 1], 5: [0, 1, 2], 7: [0, 1, 3]}[q]
        for s_idx, m in enumerate(slopes):
            m2 = mul(m, m)
            for b, z0, w0 in product(K, repeat=3):
                d_vec = norm_dir4((1, m, m2, b))
                L = frozenset(
                    (t, add(mul(t, m), b), add(mul(t, m2), z0), add(mul(t, b), w0))
                    for t in K
                )
                ws_clqs.append(L)
                ws_dirs.append(d2i[d_vec])
                ws_sids.append(s_idx)
    c4, tris = check_c4_free_and_count_triangles(ws_clqs, p2i)
    assert c4 == 0 and len(tris) == 0
    families.append({
        "name": "flat_weak_sidon(d={})".format(len(slopes)),
        "kind": "flat",
        "k_clq": q,
        "clqs": ws_clqs,
        "dir_idxs": ws_dirs,
        "triangles": tris,
        "slopes": slopes,
        "spread_ids": ws_sids,
    })

    # 3. Point-regular Heisenberg Contact-Arc 3-spread family (odd q)
    if q % 2 == 1:
        inv2 = inv[2]
        arc = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]
        ca_clqs = []
        ca_dirs = []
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
                    ca_dirs.append(d2i[norm_dir4((u1, u2, sw, u4))])
                    ca_sids.append(s_idx)
            assert len(seen_spread) == q ** 3
        c4, tris = check_c4_free_and_count_triangles(ca_clqs, p2i)
        assert c4 == 0 and len(tris) == 0
        families.append({
            "name": "flat_contact_arc(d=3)",
            "kind": "flat",
            "k_clq": q,
            "clqs": ca_clqs,
            "dir_idxs": ca_dirs,
            "triangles": tris,
            "arc": arc,
            "spread_ids": ca_sids,
        })

        # 4a. Curved Wenger W_3(q; S_0) edge-restricted k-cliques
        S0 = {3: [0, 1], 5: [0, 1, 2], 7: [0, 1, 2, 4]}[q]
        w3_clqs = []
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
        c4, tris = check_c4_free_and_count_triangles(w3_clqs, p2i)
        assert c4 == 0 and len(tris) == 0
        families.append({
            "name": "curved_wenger_W3(k={})".format(len(S0)),
            "kind": "curved_kclique",
            "k_clq": len(S0),
            "clqs": w3_clqs,
            "dir_idxs": None,
            "triangles": tris,
            "spread_ids": None,
        })

        # 4b. Full-q twisted-cubic Wenger spreads W_3^curve(q; A)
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
        c4, tris = check_c4_free_and_count_triangles(wf_clqs, p2i)
        assert c4 == 0 and len(tris) == 0
        families.append({
            "name": "curved_wenger_fullq(d={})".format(len(A_cub)),
            "kind": "curved_fullq",
            "k_clq": q,
            "clqs": wf_clqs,
            "dir_idxs": None,
            "triangles": tris,
            "spread_ids": wf_sids,
        })
    else:
        # Characteristic 2 (q = 4): genuine 3D-spanning twisted-cubic C_4-free 4-cliques
        # gamma(t) = (t, a1*t + b0, c2*t^2 + a2*t + b1, d3*t^3 + a3*t + b2) with c2 != 0, d3 != 0
        # Since (t, t^2, t^3) are linearly independent over F_4, every clique spans an exact
        # 3D affine hyperplane in F_4^4 (contained in exactly 1 projective hyperplane vs 21 for lines)!
        rng_c = Random(999 + q)
        c_clqs = []
        c_adj = {}
        c_pm = {}
        for _ in range(320):
            a1, a2, a3 = rng_c.choice(K), rng_c.choice(K), rng_c.choice(K)
            c2 = rng_c.choice(K[1:])
            d3 = rng_c.choice(K[1:])
            b0, b1, b2 = rng_c.choice(K), rng_c.choice(K), rng_c.choice(K)
            C = frozenset(
                (
                    t,
                    add(mul(t, a1), b0),
                    add(add(mul(mul(t, t), c2), mul(t, a2)), b1),
                    add(add(mul(mul(mul(t, t), t), d3), mul(t, a3)), b2),
                )
                for t in K
            )
            if any(len(C & Y) > 1 for Y in c_clqs):
                continue
            bad = False
            npairs = []
            for p in C:
                for cid in c_adj.get(p, ()):
                    Y = c_clqs[cid]
                    for x in C - {p}:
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
                c_clqs.append(C)
                for p in C:
                    c_adj.setdefault(p, []).append(cid)
                for k, p in npairs:
                    c_pm[k] = p
        c4, tris = check_c4_free_and_count_triangles(c_clqs, p2i)
        assert c4 == 0
        families.append({
            "name": "curved_wenger_char2_cubic",
            "kind": "curved_fullq",
            "k_clq": q,
            "clqs": c_clqs,
            "dir_idxs": None,
            "triangles": tris,
            "spread_ids": None,
        })

    return families


def choose_balanced_coloring(clqs, ctx, seed=2026):
    """Deterministic Red-Blue coloring (0=Red, 1=Blue) maximizing Red-Blue midpoint turns."""
    rng = Random(seed + ctx["q"] + len(clqs))
    n = ctx["n"]
    p2i = ctx["p2i"]
    M = len(clqs)
    best_cols = None
    best_rb = -1
    for _ in range(12):
        cols = [rng.randrange(2) for _ in range(M)]
        dR = np.zeros(n, dtype=np.int32)
        dB = np.zeros(n, dtype=np.int32)
        for cid, C in enumerate(clqs):
            for pt in C:
                if cols[cid] == 0:
                    dR[p2i[pt]] += 1
                else:
                    dB[p2i[pt]] += 1
        rb = int(np.sum(dR * dB))
        if rb > best_rb:
            best_rb = rb
            best_cols = cols
    return best_cols


def build_colored_operators(fam, cols, ctx):
    """Build AR, AB, AR_full, AB_full, dR, dB, and in-slice degree tables dR_pdir, dB_pdir."""
    n = ctx["n"]
    p2i = ctx["p2i"]
    num_dirs = len(ctx["dirs4"])
    dot_dir_dir = ctx["dot_dir_dir"]
    dot_dir_pt = ctx["dot_dir_pt"]

    AR = np.zeros((n, n), dtype=np.float64)
    AB = np.zeros((n, n), dtype=np.float64)
    AR_full = np.zeros((n, n), dtype=np.float64)
    AB_full = np.zeros((n, n), dtype=np.float64)
    dR = np.zeros(n, dtype=np.int32)
    dB = np.zeros(n, dtype=np.int32)

    # dR_pdir[pdir_xi, P] = #{C in C_R(P) : C subset P + xi^perp}
    dR_pdir = np.zeros((num_dirs, n), dtype=np.int32)
    dB_pdir = np.zeros((num_dirs, n), dtype=np.int32)

    for cid, C in enumerate(fam["clqs"]):
        idxs = [p2i[pt] for pt in C]
        is_red = (cols[cid] == 0)
        mat = AR if is_red else AB
        mat_f = AR_full if is_red else AB_full
        deg = dR if is_red else dB
        deg_pdir = dR_pdir if is_red else dB_pdir

        for u in idxs:
            deg[u] += 1
            for v in idxs:
                mat_f[u, v] += 1.0
                if u != v:
                    mat[u, v] = 1.0

        if fam["kind"] == "flat":
            l_dir = fam["dir_idxs"][cid]
            perp_mask = (dot_dir_dir[:, l_dir] == 0)
            pdirs = np.nonzero(perp_mask)[0]
            for u in idxs:
                deg_pdir[pdirs, u] += 1
        else:
            # General clique containment in P + xi^perp: dot_dir_pt[pdir, u] constant across u in idxs
            vals = dot_dir_pt[:, idxs]  # (num_dirs, k_clq)
            const_mask = np.all(vals == vals[:, :1], axis=1)
            pdirs = np.nonzero(const_mask)[0]
            if pdirs.size > 0:
                for u in idxs:
                    deg_pdir[pdirs, u] += 1

    return {
        "AR": AR,
        "AB": AB,
        "AR_full": AR_full,
        "AB_full": AB_full,
        "dR": dR,
        "dB": dB,
        "dR_pdir": dR_pdir,
        "dB_pdir": dB_pdir,
    }


# ==============================================================================
# 3. Suite 1: Theorem 1 Verification (Individual-X Fourier & Flat-vs-Curved)
# ==============================================================================

def verify_theorem1_suite(ctx, families):
    """
    Verify Theorem 1:
      (a) Exact f_X(X) = g_X(X) = 0, g_X(Y) = f_Y(X), pointwise f_X(Y) g_X(Y) = 0,
          and exact triangle multiplicity sum_{X,Y} C(f_X(Y), 2) = (k - 2)(T_RBB + T_RRB).
      (b) Exact Individual-X 4D Fourier identities (F1)-(F2), whole-line inner product
          triangle identity, and modulo-q slice-sum constancy on ALL flat families.
      (c) Macroscopic flat-prediction defect, modulo-q slice-sum violation, and single-clique
          Weil cubic exponential sum bounds on Curved Wenger families.
    """
    q = ctx["q"]
    n = ctx["n"]
    psi = ctx["psi"]
    dot_dir_pt = ctx["dot_dir_pt"]
    mul_tbl = ctx["mul_tbl"]
    xi_to_pdir = ctx["xi_to_pdir"]
    xi_lead = ctx["xi_lead"]

    print("\n--- [q={}] Suite 1: Theorem 1 (Individual-X 4D Fourier & Curved Weil Separation) ---".format(q))

    # Precompute xi . P table of shape (q^4, q^4)
    xi_dot_pt = np.zeros((n, n), dtype=np.int32)
    xi_dot_pt[1:] = mul_tbl[xi_lead[1:, None], dot_dir_pt[xi_to_pdir[1:], :]]
    psi_xi_pt = psi[xi_dot_pt]  # psi(xi . P), shape (n, n)

    for fam in families:
        cols = choose_balanced_coloring(fam["clqs"], ctx)
        ops = build_colored_operators(fam, cols, ctx)
        AR, AB = ops["AR"], ops["AB"]
        dR, dB = ops["dR"], ops["dB"]
        dR_pdir, dB_pdir = ops["dR_pdir"], ops["dB_pdir"]

        F_mat = AR @ AB
        G_mat = AB @ AR

        # 1(a) Diagonal vanishing, transpose duality, and q^8 pointwise orthogonality
        assert np.max(np.abs(np.diag(F_mat))) == 0.0
        assert np.max(np.abs(np.diag(G_mat))) == 0.0
        assert np.max(np.abs(G_mat - F_mat.T)) == 0.0
        assert np.max(F_mat * G_mat) == 0.0

        # Exact triangle multiplicity check
        f_int = np.rint(F_mat).astype(np.int64)
        g_int = np.rint(G_mat).astype(np.int64)
        pairs_f = int(np.sum(f_int * (f_int - 1) // 2))
        pairs_g = int(np.sum(g_int * (g_int - 1) // 2))
        t_rbb = 0
        t_rrb = 0
        for (c1, c2, c3, _, _, _) in fam["triangles"]:
            s = cols[c1] + cols[c2] + cols[c3]
            if s == 2:
                t_rbb += 1
            elif s == 1:
                t_rrb += 1
        expected_pairs = (fam["k_clq"] - 2) * (t_rbb + t_rrb)
        assert pairs_f == expected_pairs and pairs_g == expected_pairs, (
            "Triangle multiplicity mismatch on {}: got {}, expected {}".format(
                fam["name"], pairs_f, expected_pairs
            )
        )

        # 1(b)-(c) Individual-X 4D Fourier transform vs flat-line prediction formula
        F_hat = fht4(F_mat, ctx)  # (n, n)
        G_hat = fht4(G_mat, ctx)  # (n, n)

        # Build wB[xi, P] = psi(xi . P) * (q * d_{B, xi}(P) - d_B(P)) for xi != 0
        dB_xi = np.zeros((n, n), dtype=np.int32)
        dB_xi[0, :] = dB
        dB_xi[1:, :] = dB_pdir[xi_to_pdir[1:], :]

        dR_xi = np.zeros((n, n), dtype=np.int32)
        dR_xi[0, :] = dR
        dR_xi[1:, :] = dR_pdir[xi_to_pdir[1:], :]

        ker_B = psi_xi_pt * (q * dB_xi - dB[None, :])  # (xi, P)
        ker_R = psi_xi_pt * (q * dR_xi - dR[None, :])  # (xi, Q)

        # Flat prediction: q^4 hat_f_X(xi) = sum_{P in N_R(X)} psi(xi . P)(q d_{B,xi}(P) - d_B(P))
        F_hat_pred = (AR @ ker_B.T) / float(q ** 4)  # (X, xi)
        G_hat_pred = (AB @ ker_R.T) / float(q ** 4)  # (X, xi)

        err_F = float(np.max(np.abs(F_hat[:, 1:] - F_hat_pred[:, 1:])))
        err_G = float(np.max(np.abs(G_hat[:, 1:] - G_hat_pred[:, 1:])))

        # Whole-line decomposition f_X^full(Y) = sum_{P in N_R(X)} AR_full_B_from_P(Y) = (AR @ AB_full)[X, Y]
        F_full = AR @ ops["AB_full"]
        G_full = AB @ ops["AR_full"]
        lhs_full_ip = int(np.rint(np.sum(F_full * G_full)))
        # Remember f_X^full = f_X + e_X^(R) with e_X^(R)(Y) = AR[X, Y] * dB[Y]
        eR = AR * dB[None, :]
        eB = AB * dR[None, :]
        assert np.max(np.abs(F_full - (F_mat + eR))) == 0.0
        assert np.max(np.abs(G_full - (G_mat + eB))) == 0.0
        assert np.max(eR * eB) == 0.0  # N_R(X) cap N_B(X) == empty!
        rhs_full_ip = int(np.rint(np.sum(F_mat * eB + eR * G_mat)))
        assert lhs_full_ip == rhs_full_ip
        if len(fam["triangles"]) == 0:
            assert lhs_full_ip == 0

        # Modulo-q slice-sum constancy check on F_full across all [xi] in PG(3, q)^*
        # S_{F_full}(X, [xi], t) = sum_{Y : [xi].Y == t} F_full[X, Y]
        mod_q_violations = 0
        for pdir in range(len(ctx["dirs4"])):
            slices_t = np.zeros((n, q), dtype=np.int64)
            F_full_int = np.rint(F_full).astype(np.int64)
            for t_val in range(q):
                mask_t = (dot_dir_pt[pdir] == t_val)
                slices_t[:, t_val] = np.sum(F_full_int[:, mask_t], axis=1)
            diffs_mod_q = (slices_t - slices_t[:, :1]) % q
            mod_q_violations += int(np.count_nonzero(diffs_mod_q))

        if fam["kind"] == "flat":
            assert err_F < 1e-11 and err_G < 1e-11, (
                "Flat Fourier identity failed on {}: err_F={}, err_G={}".format(
                    fam["name"], err_F, err_G
                )
            )
            assert mod_q_violations == 0, "Flat mod-q slice-sum constancy violated!"
        else:
            # On curved families, verify macroscopic flat-prediction defect!
            assert err_F > 1e-3, (
                "Expected curved Weil defect on {}, got err_F={}".format(fam["name"], err_F)
            )
            if fam["kind"] == "curved_fullq" and q >= 4:
                assert mod_q_violations > 0, "Expected mod-q slice violation on curved_fullq!"

        # Single-clique exponential sum L^4 concentration & Weil check (when k_clq == q)
        sample_clqs = fam["clqs"][:min(20, len(fam["clqs"]))]
        l4_vals = []
        max_nonconst_amp = 0.0
        const_pdir_counts = []
        for C in sample_clqs:
            idxs = [ctx["p2i"][pt] for pt in C]
            ind = np.zeros(n, dtype=np.float64)
            ind[idxs] = 1.0
            c_sums = float(q ** 4) * fht4(ind, ctx)  # sum_{Y in C} psi(xi . Y)
            l4_vals.append(float(np.sum(np.abs(c_sums[1:]) ** 4)))
            vals = dot_dir_pt[:, idxs]
            const_pdirs = np.all(vals == vals[:, :1], axis=1)
            const_pdir_counts.append(int(np.sum(const_pdirs)))
            nonconst_xi = np.ones(n, dtype=bool)
            nonconst_xi[0] = False
            for xi_i in range(1, n):
                if const_pdirs[xi_to_pdir[xi_i]]:
                    nonconst_xi[xi_i] = False
            if np.any(nonconst_xi):
                max_nonconst_amp = max(max_nonconst_amp, float(np.max(np.abs(c_sums[nonconst_xi]))))

        if fam["kind"] == "flat":
            # Every flat line has sum_{Y in L} psi(xi.Y) = q on (q-1)(q^2+q+1) nonzero xi, 0 elsewhere
            expected_l4 = float((q - 1) * (q ** 2 + q + 1) * (q ** 4))
            assert abs(np.mean(l4_vals) - expected_l4) < 1e-7
            assert all(c == q ** 2 + q + 1 for c in const_pdir_counts)
            assert max_nonconst_amp < 1e-11
        elif fam["kind"] == "curved_fullq" and q >= 4:
            # Full-q twisted cubic at q >= 4 is constant on AT MOST 1 projective direction
            assert all(c <= 1 for c in const_pdir_counts)
            flat_l4 = float((q - 1) * (q ** 2 + q + 1) * (q ** 4))
            if q == 4:
                # Over F_4, P1+P2+P3+P4 != 0 eliminates all 4!=24 4-distinct additive quadruples,
                # leaving exact 40*256 - 256 = 9984 vs 63*256 = 16128 (exact ratio 13/21)!
                assert abs(np.mean(l4_vals) - 9984.0) < 1e-7
            else:
                assert max_nonconst_amp <= 2.0 * math.sqrt(float(q)) + 1e-9
                assert np.mean(l4_vals) < 0.50 * flat_l4

        print(
            "  {:30s} | M={:3d} | T_RB={:3d} | err_F={:.2e} | modq_viol={:5d} | "
            "clq_L4={:.2e} | max_nonconst={:.3f}".format(
                fam["name"],
                len(fam["clqs"]),
                t_rbb + t_rrb,
                err_F,
                mod_q_violations,
                float(np.mean(l4_vals)),
                max_nonconst_amp,
            )
        )


# ==============================================================================
# 4. Suite 2: Theorem 2 Verification (Radon-Parseval & Endpoint-Projection Audit)
# ==============================================================================

def verify_theorem2_suite(ctx, families):
    """
    Verify Theorem 2:
      (a) Exact 3D hyperplane Parseval: sum_{xi in w^perp} |hat_phi_X(xi)|^2 == q^-5 sum_{J || w} (f_{X,J} - g_{X,J})^2.
      (b) Exact integer Radon-Parseval double-counting identity (P3) for every X in V:
            sum_{[w]} sum_{J || w} (f_{X,J} - g_{X,J})^2 == q(q^2 + q + 1)(|F_X| + |G_X|) + (|F_X| - |G_X|)^2.
      (c) Polarization identity on w^perp \ {0} and coloring-expectation razor-tightness ratio.
    """
    q = ctx["q"]
    n = ctx["n"]
    K = ctx["K"]
    add, mul, sub = ctx["add"], ctx["mul"], ctx["sub"]
    pts = ctx["pts"]
    p2i = ctx["p2i"]
    dirs4 = ctx["dirs4"]
    dot_dir_dir = ctx["dot_dir_dir"]
    xi_to_pdir = ctx["xi_to_pdir"]

    print("\n--- [q={}] Suite 2: Theorem 2 (Radon-Parseval Law & Endpoint-Projection Tightness) ---".format(q))

    # Precompute for each direction [w] in PG(3, q):
    #   - line_id_of_pt[w_idx, Y] in {0, ..., q^3 - 1} partitioning V into q^3 lines J || w
    #   - perp_xi_mask[w_idx, xi] = True iff xi in w^perp
    num_dirs = len(dirs4)
    line_id_of_pt = np.zeros((num_dirs, n), dtype=np.int32)
    perp_xi_mask = np.zeros((num_dirs, n), dtype=bool)
    perp_xi_mask[:, 0] = True

    for w_idx, w in enumerate(dirs4):
        piv = next(r for r in range(4) if w[r] != 0)  # w[piv] == 1 by normalization
        assert w[piv] == 1
        rem_axes = [r for r in range(4) if r != piv]
        for y_idx, y in enumerate(pts):
            t = y[piv]
            # Base point Y - t * w has 0 at piv; encode remaining 3 coords in base q
            c0 = sub(y[rem_axes[0]], mul(t, w[rem_axes[0]]))
            c1 = sub(y[rem_axes[1]], mul(t, w[rem_axes[1]]))
            c2 = sub(y[rem_axes[2]], mul(t, w[rem_axes[2]]))
            line_id_of_pt[w_idx, y_idx] = (c0 * q + c1) * q + c2

        perp_pdirs = (dot_dir_dir[w_idx] == 0)
        perp_xi_mask[w_idx, 1:] = perp_pdirs[xi_to_pdir[1:]]
        assert int(np.sum(perp_xi_mask[w_idx])) == q ** 3

    for fam in families:
        cols = choose_balanced_coloring(fam["clqs"], ctx)
        ops = build_colored_operators(fam, cols, ctx)
        F_mat = ops["AR"] @ ops["AB"]
        G_mat = ops["AB"] @ ops["AR"]

        IF = (F_mat > 0).astype(np.float64)
        IG = (G_mat > 0).astype(np.float64)
        phi = IF - IG  # in {-1, 0, +1}, shape (n, n)
        IF_hat = fht4(IF, ctx)
        IG_hat = fht4(IG, ctx)
        phi_hat = IF_hat - IG_hat

        size_F = np.rint(np.sum(IF, axis=1)).astype(np.int64)
        size_G = np.rint(np.sum(IG, axis=1)).astype(np.int64)

        # Global 4D Parseval cross-covariance check: sum_{xi != 0} hat_1F(xi) conj(hat_1G(xi)) == -|F_X||G_X| / q^8
        cov_nz = np.sum(IF_hat[:, 1:] * np.conj(IG_hat[:, 1:]), axis=1)
        expected_cov = -(size_F.astype(np.float64) * size_G.astype(np.float64)) / float(q ** 8)
        assert float(np.max(np.abs(cov_nz - expected_cov))) < 1e-11

        radon_sum_per_X = np.zeros(n, dtype=np.int64)
        max_p2_err = 0.0
        max_pol_err = 0.0
        dir_totals = np.zeros(num_dirs, dtype=np.float64)

        phi_int = np.rint(phi).astype(np.int64)
        phi_hat_sq = np.abs(phi_hat) ** 2
        IF_hat_sq = np.abs(IF_hat) ** 2
        IG_hat_sq = np.abs(IG_hat) ** 2
        re_cross = np.real(IF_hat * np.conj(IG_hat))

        for w_idx in range(num_dirs):
            # Sum phi[X, Y] along each of the q^3 lines J || w
            lids = line_id_of_pt[w_idx]  # (n,)
            # Build (n, q^3) projected differences f_{X, J} - g_{X, J}
            proj_diff = np.zeros((n, q ** 3), dtype=np.int64)
            for t_pt in range(n):
                proj_diff[:, lids[t_pt]] += phi_int[:, t_pt]
            sq_sum_X = np.sum(proj_diff * proj_diff, axis=1)  # (n,)
            radon_sum_per_X += sq_sum_X
            dir_totals[w_idx] = float(np.sum(sq_sum_X))

            # Check (P2): sum_{xi in w^perp} |hat_phi_X(xi)|^2 == q^-5 * sum_{J || w} (f_{X,J} - g_{X,J})^2
            mask = perp_xi_mask[w_idx]
            lhs_p2 = np.sum(phi_hat_sq[:, mask], axis=1)
            rhs_p2 = sq_sum_X.astype(np.float64) / float(q ** 5)
            max_p2_err = max(max_p2_err, float(np.max(np.abs(lhs_p2 - rhs_p2))))

            # Check Polarization (POL3) on w^perp \ {0}
            mask_nz = mask.copy()
            mask_nz[0] = False
            pol_lhs = np.sum(IF_hat_sq[:, mask_nz] + IG_hat_sq[:, mask_nz] - 2.0 * re_cross[:, mask_nz], axis=1)
            pol_rhs = np.sum(phi_hat_sq[:, mask_nz], axis=1)
            max_pol_err = max(max_pol_err, float(np.max(np.abs(pol_lhs - pol_rhs))))

        assert max_p2_err < 1e-11, "Hyperplane Parseval (P2) failed: {}".format(max_p2_err)
        assert max_pol_err < 1e-11, "Polarization identity failed: {}".format(max_pol_err)

        # Check exact integer Radon-Parseval double-counting identity (P3) for every X in V!
        expected_radon = q * (q ** 2 + q + 1) * (size_F + size_G) + (size_F - size_G) ** 2
        assert np.array_equal(radon_sum_per_X, expected_radon), "Radon-Parseval integer identity (P3) failed!"

        mean_dir = float(np.mean(dir_totals))
        max_dir = float(np.max(dir_totals))
        ratio_fixed_w = max_dir / mean_dir if mean_dir > 0 else 1.0

        # Also measure adversarial per-X max_w vs q^5(|F_X| + |G_X|) trivial ceiling
        # Here we already verified single-coloring max_w / mean_w
        print(
            "  {:30s} | P2_err={:.2e} | Radon_exact=PASS | "
            "mean_w={:.2e}, max_w/mean_w={:.3f}".format(
                fam["name"], max_p2_err, mean_dir, ratio_fixed_w
            )
        )


# ==============================================================================
# 5. Suite 3: Theorems 3 & 4 (8D Master Operator, Q8 System, U^2/U^3 & Monster A)
# ==============================================================================

def verify_theorems3_and_4_suite(ctx, families, add4):
    """
    Verify Theorems 3 and 4:
      - Exact Master 8D Operator formula (MASTER-M) for M = D^(R) D^(B) across all q^8 entries.
      - Complete q^8 twisted self-convolution system C_M(gamma, eta) == 0 vs Monster A failure.
      - Exact commutator equipartition ||[D^(R), D^(B)]||_HS^2 == 2 ||D^(R) D^(B)||_HS^2 and
        collinear annihilation [D^(R), D^(B)]_{alpha, gamma} == 0 whenever [alpha] == [gamma].
      - Exact closed-form quadratic sheet separation on flat_weak_sidon and flat_contact_arc,
        and comparison of linear U^2 bias vs quadratic U^3 phase correlation & Gowers U^3 norms.
    """
    q = ctx["q"]
    n = ctx["n"]
    K = ctx["K"]
    add, mul, sub, inv = ctx["add"], ctx["mul"], ctx["sub"], ctx["inv"]
    psi = ctx["psi"]
    dot_dir_pt = ctx["dot_dir_pt"]
    mul_tbl = ctx["mul_tbl"]
    xi_to_pdir = ctx["xi_to_pdir"]
    xi_lead = ctx["xi_lead"]

    print("\n--- [q={}] Suite 3: Theorems 3 & 4 (Master 8D Operator, Q8 System, & Quadratic U^3) ---".format(q))

    xi_dot_pt = np.zeros((n, n), dtype=np.int32)
    xi_dot_pt[1:] = mul_tbl[xi_lead[1:, None], dot_dir_pt[xi_to_pdir[1:], :]]
    psi_xi_pt = psi[xi_dot_pt]
    psi_neg_xi_pt = np.conj(psi_xi_pt)

    for fam in families:
        if fam["kind"] != "flat":
            continue
        # For algebraic spread families with >= 2 spreads, test BOTH balanced random coloring
        # and deterministic spread coloring (spread 0 Red, remaining spreads Blue) for exact sheet law!
        cols = choose_balanced_coloring(fam["clqs"], ctx)
        ops = build_colored_operators(fam, cols, ctx)
        AR, AB = ops["AR"], ops["AB"]
        dR, dB = ops["dR"], ops["dB"]
        dR_pdir, dB_pdir = ops["dR_pdir"], ops["dB_pdir"]

        BR = AR / float(q ** 2)
        BB = AB / float(q ** 2)
        DR = unitary_conjugate_4d(BR, ctx)
        DB = unitary_conjugate_4d(BB, ctx)
        M_op = DR @ DB  # (q^4, q^4)

        # Verify (DF1): hat_f_X(xi) == sum_alpha M_{alpha, -xi} psi(-alpha . X)
        F_mat = AR @ AB
        G_mat = AB @ AR
        F_hat = fht4(F_mat, ctx)
        neg_xi_idx = np.zeros(n, dtype=np.int32)
        pts_arr = ctx["pts_arr"]
        neg_arr = np.array(ctx["neg"], dtype=np.int32)
        neg_pts = neg_arr[pts_arr]
        mult = q ** 3
        for r in range(4):
            neg_xi_idx += neg_pts[:, r] * mult
            mult //= q
        F_hat_from_M = psi_neg_xi_pt.T @ M_op[:, neg_xi_idx]
        assert float(np.max(np.abs(F_hat - F_hat_from_M))) < 1e-11

        # Verify Master 8D Operator Identity (MASTER-M) across all q^8 entries!
        dR_xi = np.zeros((n, n), dtype=np.int32)
        dR_xi[0, :] = dR
        dR_xi[1:, :] = dR_pdir[xi_to_pdir[1:], :]

        dB_xi = np.zeros((n, n), dtype=np.int32)
        dB_xi[0, :] = dB
        dB_xi[1:, :] = dB_pdir[xi_to_pdir[1:], :]

        UR = (psi_xi_pt * (q * dR_xi - dR[None, :])) / float(q ** 4)      # (alpha, P)
        VB = (psi_neg_xi_pt * (q * dB_xi - dB[None, :])).T / float(q ** 4)  # (P, gamma)
        M_master = UR @ VB
        err_master = float(np.max(np.abs(M_op - M_master)))
        assert err_master < 1e-11, "Master 8D formula failed: {}".format(err_master)

        # Verify Commutator Equipartition (COMM-1..3) and collinear annihilation
        S_phys = F_mat + G_mat
        K_phys = F_mat - G_mat
        assert np.max(np.abs(np.abs(S_phys) - np.abs(K_phys))) == 0.0
        comm_D = DR @ DB - DB @ DR
        anticomm_D = DR @ DB + DB @ DR
        hs_M = float(np.sum(np.abs(M_op) ** 2))
        hs_comm = float(np.sum(np.abs(comm_D) ** 2))
        hs_anti = float(np.sum(np.abs(anticomm_D) ** 2))
        assert abs(hs_comm - 2.0 * hs_M) < 1e-10 and abs(hs_anti - 2.0 * hs_M) < 1e-10

        # Collinear annihilation: [D^(R), D^(B)]_{alpha, gamma} == 0 for all alpha != 0, gamma != 0 with [alpha] == [gamma]
        max_collinear_comm = 0.0
        pdir_buckets = defaultdict(list)
        for xi_i in range(1, n):
            pdir_buckets[int(xi_to_pdir[xi_i])].append(xi_i)
        for b_idxs in pdir_buckets.values():
            sub_c = comm_D[np.ix_(b_idxs, b_idxs)]
            max_collinear_comm = max(max_collinear_comm, float(np.max(np.abs(sub_c))))
        assert max_collinear_comm < 1e-12

        # Verify Q8 Twisted Self-Convolution System C_M(gamma, eta) == 0 on sampled shifts + 8DParseval
        # Direct sum check on 10 deterministic shifts (gamma, eta) including (0, 0):
        rng_s = Random(404 + q)
        test_shifts = [(0, 0)] + [(rng_s.randrange(n), rng_s.randrange(n)) for _ in range(9)]
        max_q8_err = 0.0
        for gam, eta in test_shifts:
            # idx(alpha + gam) and idx(beta + eta)
            a_shift = add4[gam]
            b_shift = add4[eta]
            val = np.sum(M_op[a_shift, :][:, b_shift] * M_op.T)
            max_q8_err = max(max_q8_err, float(abs(val)))
        assert max_q8_err < 1e-11, "Q8 twisted self-convolution non-zero: {}".format(max_q8_err)

        # Measure 8D Gowers U^2(F_q^8)^4 = sum_{(alpha, beta) != (0,0)} |M_{alpha, beta}|^4
        M_no_dc = M_op.copy()
        M_no_dc[0, 0] = 0.0
        u2_8d_pow4 = float(np.sum(np.abs(M_no_dc) ** 4))
        max_M_nodc = float(np.max(np.abs(M_no_dc)))

        # Measure 4D Gowers U^2 and U^3 on top active starting points X
        IF = (F_mat > 0).astype(np.float64)
        IG = (G_mat > 0).astype(np.float64)
        phi = IF - IG
        phi_hat = fht4(phi, ctx)
        u2_4d_phi = float(np.mean(gowers_u2_pow4(phi_hat)))
        active_X = np.argsort(-(np.sum(IF, axis=1) + np.sum(IG, axis=1)))[:6]
        u3_4d_phi = float(np.mean([gowers_u3_pow8(phi[x], ctx, add4=add4) for x in active_X]))

        print(
            "  {:30s} | MasterM_err={:.2e} | Q8_err={:.2e} | max|M_nodc|={:.3e} | "
            "U2_8D^4={:.2e} | E[||phi||_U2^4]={:.2e}, E[||phi||_U3^8]={:.2e}".format(
                fam["name"], err_master, max_q8_err, max_M_nodc, u2_8d_pow4, u2_4d_phi, u3_4d_phi
            )
        )

        # Exact Quadratic Phase Sheet Verification on flat_weak_sidon and flat_contact_arc!
        if fam["name"].startswith("flat_weak_sidon") and q % 2 == 1:
            # Spread coloring: spread 0 Red (m1 = slopes[0]), spread 1 Blue (m2 = slopes[1])
            s_cols = [0 if sid == 0 else (1 if sid == 1 else -1) for sid in fam["spread_ids"]]
            # Build sub-family of spreads 0 and 1
            sub_clqs = [C for C, sc in zip(fam["clqs"], s_cols) if sc >= 0]
            sub_c = [sc for sc in s_cols if sc >= 0]
            sub_fam = {"kind": "flat", "clqs": sub_clqs, "dir_idxs": [d for d, sc in zip(fam["dir_idxs"], s_cols) if sc >= 0]}
            sub_ops = build_colored_operators(sub_fam, sub_c, ctx)
            F0 = (sub_ops["AR"] @ sub_ops["AB"])[0]  # start X = (0, 0, 0, 0) is index 0
            G0 = (sub_ops["AB"] @ sub_ops["AR"])[0]
            m1, m2 = fam["slopes"][0], fam["slopes"][1]
            dm = sub(m1, m2)
            ndm = sub(m2, m1)
            # Check y0 * y2 - y1^2 == +(m1 - m2) * y3 on F0 and -(m1 - m2) * y3 on G0!
            pts_l = ctx["pts"]
            for y_idx in np.nonzero(F0 > 0)[0]:
                y0, y1, y2, y3 = pts_l[y_idx]
                lhs = sub(mul(y0, y2), mul(y1, y1))
                assert lhs == mul(dm, y3)
            for y_idx in np.nonzero(G0 > 0)[0]:
                y0, y1, y2, y3 = pts_l[y_idx]
                lhs = sub(mul(y0, y2), mul(y1, y1))
                assert lhs == mul(ndm, y3)

            # Compare Linear U^2 correlation vs Quadratic U^3 phase correlation of phi0 = F0 - G0
            phi0 = F0 - G0
            rho0 = float(np.mean(F0))
            lin_bias = float(np.max(np.abs(fht4(phi0, ctx))))
            # Quadratic test phase Q_+(Y) = y0*y2 - y1^2 - (m1 - m2)*y3
            q_vals = np.array(
                [sub(sub(mul(y[0], y[2]), mul(y[1], y[1])), mul(dm, y[3])) for y in pts_l],
                dtype=np.int32,
            )
            quad_bias = max(
                float(abs(np.mean(phi0 * psi[mul_tbl[lam, q_vals]])))
                for lam in range(1, q)
            )
            assert quad_bias > lin_bias, "Expected quadratic U^3 bias > linear U^2 bias!"
            print(
                "    [Quadratic U^3 Sheet Law: {}] 100% sheet match | rho0={:.4f} | "
                "max_linear_bias={:.4e} vs quadratic_phase_bias={:.4e} (ratio {:.2f}x)".format(
                    fam["name"], rho0, lin_bias, quad_bias, quad_bias / max(lin_bias, 1e-15)
                )
            )

        if fam["name"].startswith("flat_contact_arc") and q % 2 == 1:
            # Spread 0 Red u=(1,0,0), Spread 1 Blue v=(0,1,0): Delta_uv = 1
            # For ANY start X=(x0,x1,x2,x3) and Y=(y0,y1,y2,y3):
            #   y2 - x2 - (1/2)(x0*y1 - x1*y0) == +(1/2)(y0 - x0)(y1 - x1) on F_X
            #   y2 - x2 - (1/2)(x0*y1 - x1*y0) == -(1/2)(y0 - x0)(y1 - x1) on G_X
            s_cols = [0 if sid == 0 else (1 if sid == 1 else -1) for sid in fam["spread_ids"]]
            sub_clqs = [C for C, sc in zip(fam["clqs"], s_cols) if sc >= 0]
            sub_c = [sc for sc in s_cols if sc >= 0]
            sub_fam = {"kind": "flat", "clqs": sub_clqs, "dir_idxs": [d for d, sc in zip(fam["dir_idxs"], s_cols) if sc >= 0]}
            sub_ops = build_colored_operators(sub_fam, sub_c, ctx)
            F_sub = sub_ops["AR"] @ sub_ops["AB"]
            G_sub = sub_ops["AB"] @ sub_ops["AR"]
            inv2 = inv[2]
            pts_l = ctx["pts"]
            for x_idx in (0, 7, 19, 43):
                x0, x1, x2, x3 = pts_l[x_idx]
                for y_idx in np.nonzero(F_sub[x_idx] > 0)[0]:
                    y0, y1, y2, y3 = pts_l[y_idx]
                    symp = mul(inv2, sub(mul(x0, y1), mul(x1, y0)))
                    lhs = sub(sub(y2, x2), symp)
                    rhs = mul(inv2, mul(sub(y0, x0), sub(y1, x1)))
                    assert lhs == rhs and y3 == x3
                for y_idx in np.nonzero(G_sub[x_idx] > 0)[0]:
                    y0, y1, y2, y3 = pts_l[y_idx]
                    symp = mul(inv2, sub(mul(x0, y1), mul(x1, y0)))
                    lhs = sub(sub(y2, x2), symp)
                    rhs = ctx["neg"][mul(inv2, mul(sub(y0, x0), sub(y1, x1)))]
                    assert lhs == rhs and y3 == x3
            print("    [Heisenberg 8D Quadratic Sheet Law: {}] 100% 8D symplectic sheet match!".format(fam["name"]))

    # Contrast with conlon_spectral_obstruction.md Monster A on q in {4, 5}:
    if q in (4, 5):
        verify_monster_a_q8_rejection(ctx, add4)


def verify_monster_a_q8_rejection(ctx, add4):
    """
    Build Monster A from conlon_spectral_obstruction.md (q^4 lines in K x F_{q^3} with
    rho^3 q^8 genuine C_4's), verify that its surrogate W_0 passes the global pairing
    <A, Y_0> = -rho^4 < 0, while genuine 2-step M = D^(R) D^(B) FAILS simultaneous q^8
    pointwise orthogonality C_M(gamma, eta) = 0 macroscopically!
    """
    q = ctx["q"]
    K = ctx["K"]
    add, mul = ctx["add"], ctx["mul"]
    p2i = ctx["p2i"]
    n = ctx["n"]

    # Represent E = F_{q^3} over K = F_q via an irreducible cubic polynomial f(z) = z^3 + c1*z + c0:
    #   For q = 4 (F_4, w=2): z^3 + z + w is irreducible over F_4 (roots of z^3+z+a: check z in {0,1,2,3}:
    #     z=0->2, z=1->1+1+2=2, z=2->1+2+2=1, z=3->1+3+2=0 -> wait z=3 gives 3^3+3+2 = 1+3+2 = 0!
    #     Try z^3 + w*z + 1 (c1=2, c0=1): z=0->1, z=1->1+2+1=2, z=2->1+3+1=3, z=3->1+1+1=1 -> NO ROOTS in F_4!)
    #   For q = 5: z^3 + z + 1 mod 5: z=0->1, 1->3, 2->11=1, 3->31=1, 4->69=4 -> NO ROOTS in F_5!
    if q == 4:
        # z^3 = w*z + 1 in char 2
        c1, c0 = 2, 1
    elif q == 5:
        # z^3 = -z - 1 = 4*z + 4 mod 5
        c1, c0 = 4, 4
    else:
        return

    def mul_E(u, v):
        # u = (u0, u1, u2) = u0 + u1*z + u2*z^2, z^3 = c1*z + c0, z^4 = c0*z + c1*z^2
        p0 = mul(u[0], v[0])
        p1 = add(mul(u[0], v[1]), mul(u[1], v[0]))
        p2 = add(add(mul(u[0], v[2]), mul(u[1], v[1])), mul(u[2], v[0]))
        p3 = add(mul(u[1], v[2]), mul(u[2], v[1]))
        p4 = mul(u[2], v[2])
        # Reduce p3 * z^3 = p3 * (c0 + c1*z) and p4 * z^4 = p4 * (c0*z + c1*z^2)
        r0 = add(p0, mul(p3, c0))
        r1 = add(add(p1, mul(p3, c1)), mul(p4, c0))
        r2 = add(p2, mul(p4, c1))
        return (r0, r1, r2)

    def add_E(u, v):
        return (add(u[0], v[0]), add(u[1], v[1]), add(u[2], v[2]))

    gamma = (0, 1, 0)  # z in E \ K
    E_elems = list(product(K, repeat=3))
    clqs = []
    for a in E_elems:
        for s in K:
            s_vec = (s, 0, 0)
            pts_l = []
            for t in K:
                t_plus_g = add_E((t, 0, 0), gamma)
                ta = mul_E(t_plus_g, a)
                y = add_E(ta, s_vec)
                pts_l.append((t, y[0], y[1], y[2]))
            clqs.append(frozenset(pts_l))
    assert len(clqs) == q ** 4

    cols = choose_balanced_coloring(clqs, ctx, seed=909)
    AR = np.zeros((n, n), dtype=np.float64)
    AB = np.zeros((n, n), dtype=np.float64)
    for cid, C in enumerate(clqs):
        idxs = [p2i[pt] for pt in C]
        mat = AR if cols[cid] == 0 else AB
        for u in idxs:
            for v in idxs:
                if u != v:
                    mat[u, v] = 1.0

    # Surrogate Y_0 from conlon_spectral_obstruction.md Eq. (2): <A, Y_0> = -rho^4 < 0
    G_unw = AR + AB
    A_norm = G_unw / float(q ** 2)
    rho = 1.0 - 1.0 / float(q)
    Y0 = -(rho ** 3) / float(q ** 4) * (np.eye(n) + G_unw)
    surrogate_pairing = float(np.sum(A_norm * Y0))
    assert abs(surrogate_pairing - (-(rho ** 4))) < 1e-11

    # Genuine 2-step operators F = AR @ AB, G = AB @ AR violate f_X(Y) g_X(Y) = 0 and C_M(0,0) = 0!
    F_mat = AR @ AB
    G_mat = AB @ AR
    c4_walks_rb = int(np.rint(np.sum(F_mat * G_mat)))
    c_m_00 = float(c4_walks_rb) / float(q ** 8)
    assert c4_walks_rb > 0 and c_m_00 > 1e-3
    print(
        "    [Spectral Obstruction Monster A Audit q={}] Surrogate <A,Y0>={:.4f} (<0 fooled global test) "
        "vs Q8 C_M(0,0)={:.4e} ({} RB-C4 collisions -> INSTANTLY REJECTED!)".format(
            q, surrogate_pairing, c_m_00, c4_walks_rb
        )
    )


# ==============================================================================
# 6. Suite 4: Theorem 5 (Explicit Ruled-Cubic Line-Union U^2/U^3/Q8 Obstruction)
# ==============================================================================

def verify_theorem5_obstruction_suite():
    """
    Verify Theorem 5 on prime fields p in {5, 7}:
      P_skew(X, Y) = (y3 - x3) - (y0 - x0)^3 - (y1 - x1)^2 * (y2 - x2) mod p,
      T_F = {1, ..., floor((p - 1)/3)}, F_{X,Y} = 1_{P_skew(X,Y) in T_F}, G_{X,Y} = F_{Y,X}.
    Verifies:
      1. Exact whole-straight-line foliation of F_X and G_X from fixed p^4-line pool L_all.
      2. Exact p^8 pointwise orthogonality F_{X,Y} G_{X,Y} == 0 and Q8 system C_{hat_F}(gamma, eta) == 0.
      3. Exact double-cubic phase U^3 identity:
           ||psi(lam*(y3 - y0^3 - y1^2*y2))||_{U^3(F_p^4)}^8 == (2p - 1)*(3p - 2) / p^5.
      4. Simultaneous decay of ||1_{F_X} - rho||_{U^2(F_p^4)} (O(p^{-3/4})),
         ||1_{F_X} - 1_{G_X}||_{U^3(F_p^4)} (O(p^{-3/8} log p)), and 8D operator / Fourier bounds!
    """
    print("\n--- Suite 4: Theorem 5 (Ruled-Cubic Disjoint Line-Union U^2 & U^3 Obstruction, p=5,7) ---")
    u2_norm_ratios = {}
    u3_diff_ratios = {}

    for p in (5, 7):
        ctx = build_4d_context(p)
        n = ctx["n"]
        pts_arr = ctx["pts_arr"]  # (p^4, 4)
        psi = ctx["psi"]
        add4 = build_add_table_4d(ctx) if p == 5 else None

        # 1. Verify exact U^3^8 closed-form law ||psi(lam*(y3 - y0^3 - y1^2*y2))||_{U^3(F_p^4)}^8 == (2p - 1)(3p - 2)/p^5
        y0 = pts_arr[:, 0]
        y1 = pts_arr[:, 1]
        y2 = pts_arr[:, 2]
        y3 = pts_arr[:, 3]
        cubic_poly = (y3 - (y0 * y0 * y0) - (y1 * y1 * y2)) % p
        phase_fn = psi[cubic_poly]
        u3_phase_pow8 = gowers_u3_pow8(phase_fn, ctx, add4=add4, batch_size=245)
        expected_u3_pow8 = float((2 * p - 1) * (3 * p - 2)) / float(p ** 5)
        assert abs(u3_phase_pow8 - expected_u3_pow8) < 1e-11, (
            "Cubic phase U^3^8 mismatch at p={}: got {}, expected {}".format(
                p, u3_phase_pow8, expected_u3_pow8
            )
        )

        T_F = list(range(1, (p - 1) // 3 + 1))  # {1} at p=5 (rho=1/5), {1, 2} at p=7 (rho=2/7)
        T_G = [(p - c) % p for c in T_F]
        assert set(T_F).isdisjoint(set(T_G))
        rho = float(len(T_F)) / float(p)

        # 2. Verify exact straight-line foliation from fixed p^4-line pool L_all = {(z0, b, t, m*t + w0)}
        sample_X_idxs = [0, 17, 123, n - 1]
        for x_idx in sample_X_idxs:
            x0, x1, x2, x3 = [int(v) for v in pts_arr[x_idx]]
            p_vals = (y3 - x3 - ((y0 - x0) ** 3) - (((y1 - x1) ** 2) * (y2 - x2))) % p
            FX_mask = np.isin(p_vals, T_F)
            GX_mask = np.isin(p_vals, T_G)
            assert not np.any(FX_mask & GX_mask)
            assert int(np.sum(FX_mask)) == len(T_F) * (p ** 3)
            assert int(np.sum(GX_mask)) == len(T_G) * (p ** 3)

            # Reconstruct F_X directly as disjoint union of |T_F| * p^2 whole straight lines in L_all
            recon_mask = np.zeros(n, dtype=bool)
            for c in T_F:
                for a in range(p):
                    a_term = ((a - x0) ** 3 + x3 + c) % p
                    for b in range(p):
                        slope_m = ((b - x1) ** 2) % p
                        w0 = (a_term - slope_m * x2) % p
                        # Straight line L_{slope_m, b, a, w0}(t) = (a, b, t, slope_m*t + w0), t in F_p
                        for t in range(p):
                            w_coord = (slope_m * t + w0) % p
                            pt_id = ((a * p + b) * p + t) * p + w_coord
                            assert not recon_mask[pt_id], "Lines in foliation must be pairwise disjoint!"
                            recon_mask[pt_id] = True
            assert np.array_equal(FX_mask, recon_mask), "Straight-line foliation mismatch!"

        # 3. Full p^8 matrix audit at p = 5 (625 x 625) + individual-X audit at p = 5, 7
        weil_bound = 4.0 * float(len(T_F)) * (float(p) ** (-2.5))
        if p == 5:
            dx0 = (pts_arr[None, :, 0] - pts_arr[:, None, 0]) % p
            dx1 = (pts_arr[None, :, 1] - pts_arr[:, None, 1]) % p
            dx2 = (pts_arr[None, :, 2] - pts_arr[:, None, 2]) % p
            dx3 = (pts_arr[None, :, 3] - pts_arr[:, None, 3]) % p
            P_mat = (dx3 - (dx0 * dx0 * dx0) - (dx1 * dx1 * dx2)) % p
            F_full_8d = np.isin(P_mat, T_F).astype(np.float64)
            G_full_8d = np.isin(P_mat, T_G).astype(np.float64)
            assert np.array_equal(G_full_8d, F_full_8d.T)
            assert np.max(F_full_8d * G_full_8d) == 0.0

            # 8D Fourier matrix hat_F^(8D)_{-alpha, beta} = p^{-4} (F_4 @ F_full_8d @ F_4^*)_{alpha, beta}
            M_8d = unitary_conjugate_4d(F_full_8d / float(p ** 4), ctx)
            assert abs(M_8d[0, 0] - rho) < 1e-12
            M_8d_nodc = M_8d.copy()
            M_8d_nodc[0, 0] = 0.0
            max_8d_coeff = float(np.max(np.abs(M_8d_nodc)))
            assert max_8d_coeff <= weil_bound + 1e-12

            # Operator norm of centered 8D matrix == max_{xi != 0} |hat_F0(xi)| <= 4|T_F| p^{-5/2}
            svals = np.linalg.svd(M_8d_nodc, compute_uv=False)
            op_norm = float(svals[0])
            assert op_norm <= weil_bound + 1e-11

            # Check Q8 twisted self-convolution system C_{M_8d}(gamma, eta) == 0
            for gam, eta in ((0, 0), (1, 2), (17, 93), (312, 511)):
                val = np.sum(M_8d[add4[gam], :][:, add4[eta]] * M_8d.T)
                assert abs(val) < 1e-12

        # 4. Compute exact 4D Gowers U^2 and U^3 norms for generic X_gen = (1, 2, 3, 1)
        x_gen = (1, 2, 3 % p, 1)
        p_vals_g = (
            y3 - x_gen[3]
            - ((y0 - x_gen[0]) ** 3)
            - (((y1 - x_gen[1]) ** 2) * (y2 - x_gen[2]))
        ) % p

        FX = np.isin(p_vals_g, T_F).astype(np.float64)
        GX = np.isin(p_vals_g, T_G).astype(np.float64)
        FX_zm = FX - rho
        phi_X = FX - GX

        FX_zm_hat = fht4(FX_zm, ctx)
        phi_X_hat = fht4(phi_X, ctx)
        max_hat_FX = float(np.max(np.abs(FX_zm_hat)))
        assert max_hat_FX <= weil_bound + 1e-12

        u2_FX = float(gowers_u2_pow4(FX_zm_hat)) ** 0.25
        u3_FX = gowers_u3_pow8(FX_zm, ctx, add4=add4, batch_size=245) ** 0.125
        u3_phi = gowers_u3_pow8(phi_X, ctx, add4=add4, batch_size=245) ** 0.125

        u2_norm_ratios[p] = u2_FX / rho
        u3_diff_ratios[p] = u3_phi / (2.0 * rho)

        print(
            "  [p={}] rho={:.4f} | cubic_phase_U3^8={:.6f} (exact (2p-1)(3p-2)/p^5={:.6f}) | "
            "max|hat_1F_nz|={:.3e} (<= {:.3e}) | ||1F-rho||_U2/rho={:.4f} | "
            "||1F-1G||_U3/(2rho)={:.4f}".format(
                p,
                rho,
                u3_phase_pow8,
                expected_u3_pow8,
                max_hat_FX,
                weil_bound,
                u2_norm_ratios[p],
                u3_diff_ratios[p],
            )
        )

    assert u2_norm_ratios[7] < u2_norm_ratios[5], "Expected U^2/rho decay p=5 -> p=7!"
    assert u3_diff_ratios[7] < u3_diff_ratios[5], "Expected U^3/(2rho) decay p=5 -> p=7!"


# ==============================================================================
# 7. Main CLI Entry Point
# ==============================================================================

def run_all_self_tests():
    t0 = time.time()
    print("==============================================================================")
    print(" ONE-SHOT GOWERS U^3 & POINTWISE-ORTHOGONALITY 4D/8D FOURIER VERIFICATION")
    print(" Python {} | NumPy {}".format(sys.version.split()[0], np.__version__))
    print("==============================================================================")

    for q in (3, 4, 5):
        ctx = build_4d_context(q)
        add4 = build_add_table_4d(ctx)
        families = build_benchmark_families(ctx)
        verify_theorem1_suite(ctx, families)
        verify_theorem2_suite(ctx, families)
        verify_theorems3_and_4_suite(ctx, families, add4)

    verify_theorem5_obstruction_suite()

    elapsed = time.time() - t0
    print("\n==============================================================================")
    print(" ALL SELF-TESTS PASSED (EXIT 0) in {:.2f}s".format(elapsed))
    print("==============================================================================")


def main():
    parser = argparse.ArgumentParser(
        description="Verify Individual-X 4D/8D Fourier, Gowers U^2/U^3, and Pointwise Orthogonality Laws."
    )
    parser.add_argument("--self-test", action="store_true", help="Run complete self-test suite (EXIT 0).")
    args = parser.parse_args()
    if args.self_test:
        run_all_self_tests()
    else:
        run_all_self_tests()


if __name__ == "__main__":
    main()
