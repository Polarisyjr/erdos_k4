#!/usr/bin/env python3
"""
probe_alternating_contact_and_pole_rigidity.py

Companion verification script for:
  proofs/routeB_alternating_contact_and_pole_rigidity.md

Python 3.8.10 + pure NumPy 1.17.4 compatible (NO scipy, NO int.bit_count()).
Verifies across both odd characteristic (F_3, F_5, F_7) and characteristic 2 (F_2, F_4):
  1. Unified point-pair Stokes law B(X', X) = k(X' - X), 4-cycle parallel-diagonal identity,
     2-step midpoint hyperplane & wedge invariance, and 3-step contact-closing Mobius law
     on BOTH Rank-2 Heisenberg Contact K_q and Rank-4 Symplectic Null Polarity S_q.
  2. Unified W(3, q) 2-plane cone decomposition, zero-triangle / bipartite girth >= 10
     reduction after radical + 1-outlier pruning, and Type-I finite-star adjacency cap.
  3. Exact host incidence spectrum sigma_2(M_{K_q}) = sqrt(2 q^2 + q), 5D two-time Cayley
     independent-set Parseval-Hoffman identity, 3D W(3, q) / Heisenberg Cayley spectrum,
     and exact 1-radical / q-transverse hyperplane intersection partition.
  4. Greedy C4-free scaling on K_q, S_q, and Type-II slope fields, exact b_L^* bound
     against conlon_endpoint_projection.md Eq. (3), affine-linear Type-II v10 collapse,
     and curved-hypersurface E_v obstruction to direct projective_agreement on Dead-Corner A.
"""

import argparse
import math
import random
import sys
import numpy as np


def make_gf(q):
    """Build arithmetic tables (add, sub, mul, inv, trace_to_prime, p) for F_q."""
    if q in (2, 3, 5, 7, 11):
        p = q
        add = [[(i + j) % q for j in range(q)] for i in range(q)]
        sub = [[(i - j) % q for j in range(q)] for i in range(q)]
        mul = [[(i * j) % q for j in range(q)] for i in range(q)]
        inv = [0] + [pow(i, q - 2, q) for i in range(1, q)]
        tr = [i for i in range(q)]
        return {
            "q": q,
            "p": p,
            "add": add,
            "sub": sub,
            "mul": mul,
            "inv": inv,
            "tr": tr,
            "neg": [(q - i) % q for i in range(q)],
        }
    if q == 4:
        # F_4 = F_2[t] / (t^2 + t + 1); elements encoded as a0 + 2*a1
        p = 2
        add = [[i ^ j for j in range(4)] for i in range(4)]
        sub = add
        mul = [[0] * 4 for _ in range(4)]
        for i in range(4):
            a0, a1 = i & 1, (i >> 1) & 1
            for j in range(4):
                b0, b1 = j & 1, (j >> 1) & 1
                c0 = (a0 & b0) ^ (a1 & b1)
                c1 = (a0 & b1) ^ (a1 & b0) ^ (a1 & b1)
                mul[i][j] = c0 | (c1 << 1)
        inv = [0, 1, 3, 2]
        # Tr_{F_4/F_2}(a0 + a1*t) = a0*Tr(1) + a1*Tr(t) = 0 + a1*1 = a1
        tr = [0, 0, 1, 1]
        for x in range(4):
            # check x + x^2 == tr[x]
            x2 = mul[x][x]
            assert add[x][x2] == tr[x]
        return {
            "q": 4,
            "p": p,
            "add": add,
            "sub": sub,
            "mul": mul,
            "inv": inv,
            "tr": tr,
            "neg": [0, 1, 2, 3],
        }
    raise ValueError("Unsupported field order q=%d" % q)


def pt4_to_idx(pt, q):
    return (((pt[0] * q + pt[1]) * q + pt[2]) * q) + pt[3]


def idx_to_pt4(idx, q):
    w = idx % q
    idx //= q
    z = idx % q
    idx //= q
    y = idx % q
    x = idx // q
    return (x, y, z, w)


def eval_B_and_k(gf, mode, u, v):
    """
    Evaluate alternating form B(u, v) and linear offset k(u) in F_q^4:
      - mode == 'Kq' (Rank-2 Heisenberg Contact):
          u = (u1, u2, u3, u4), v = (x, y, z, w)
          B(u, v) = u2 * z - u3 * y,   k(u) = u4
      - mode == 'Sq' (Rank-4 Symplectic Null Polarity):
          u = (a1, b1, a2, b2), v = (x1, y1, x2, y2)
          B(u, v) = a1 * y1 - b1 * x1 + a2 * y2 - b2 * x2,   k(u) = 0
    """
    add, sub, mul = gf["add"], gf["sub"], gf["mul"]
    if mode == "Kq":
        b_val = sub[mul[u[1]][v[2]]][mul[u[2]][v[1]]]
        k_val = u[3]
        return b_val, k_val
    if mode == "Sq":
        t1 = sub[mul[u[0]][v[1]]][mul[u[1]][v[0]]]
        t2 = sub[mul[u[2]][v[3]]][mul[u[3]][v[2]]]
        return add[t1][t2], 0
    raise ValueError("Unknown mode %s" % mode)


def canonical_pg_vec(gf, vec):
    """Normalize nonzero tuple over F_q so its first nonzero entry is 1."""
    mul, inv = gf["mul"], gf["inv"]
    for c in vec:
        if c != 0:
            ic = inv[c]
            return tuple(mul[ic][x] for x in vec)
    raise ValueError("Zero vector has no projective normalization")


def enumerate_pg3_directions(gf):
    q = gf["q"]
    dirs = []
    for a0 in range(q):
        for a1 in range(q):
            for a2 in range(q):
                for a3 in range(q):
                    v = (a0, a1, a2, a3)
                    if v == (0, 0, 0, 0):
                        continue
                    for c in v:
                        if c != 0:
                            if c == 1:
                                dirs.append(v)
                            break
    assert len(dirs) == q ** 3 + q ** 2 + q + 1
    return dirs


def build_alternating_host(gf, mode):
    """
    Enumerate all affine lines L in F_q^4 belonging to H_{B, k}:
      B(a_L, X) = k(a_L) for all X in L.
    Returns list of dicts with keys: 'pts' (sorted tuple of point indices), 'dir' (PG(3,q) tuple).
    """
    q = gf["q"]
    add, mul = gf["add"], gf["mul"]
    dirs = enumerate_pg3_directions(gf)
    seen = set()
    lines = []
    for a in dirs:
        for idx in range(q ** 4):
            pt = idx_to_pt4(idx, q)
            b_val, k_val = eval_B_and_k(gf, mode, a, pt)
            if b_val != k_val:
                continue
            pts = []
            for s in range(q):
                p_s = (
                    add[pt[0]][mul[s][a[0]]],
                    add[pt[1]][mul[s][a[1]]],
                    add[pt[2]][mul[s][a[2]]],
                    add[pt[3]][mul[s][a[3]]],
                )
                pts.append(pt4_to_idx(p_s, q))
            pts_t = tuple(sorted(pts))
            if pts_t not in seen:
                seen.add(pts_t)
                lines.append({"pts": pts_t, "dir": a})
    if mode == "Kq":
        assert len(lines) == q ** 5 + q ** 4 + q ** 3
    elif mode == "Sq":
        assert len(lines) == (q ** 2) * (q + 1) * (q ** 2 + 1)
    return lines


def greedy_c4_free_indices(q, line_pts_list, seed=42):
    """
    Select a maximal C4-free subset of affine lines (triangles and stars allowed).
    Returns sorted list of selected line indices.
    """
    rng = random.Random(seed)
    order = list(range(len(line_pts_list)))
    rng.shuffle(order)
    adj_pts = [set() for _ in range(q ** 4)]
    chosen = []
    for lid in order:
        pts = line_pts_list[lid]
        pts_set = set(pts)
        w_to_u = {}
        for u in pts:
            for w, l1 in adj_pts[u]:
                if w not in pts_set:
                    w_to_u.setdefault(w, []).append((u, l1))
        bad = False
        for w1, ul_list in w_to_u.items():
            for w2, l2 in adj_pts[w1]:
                if w2 not in w_to_u:
                    continue
                for u, l1 in ul_list:
                    if l1 == l2:
                        continue
                    for v, l3 in w_to_u[w2]:
                        if v != u and l3 != l2 and l3 != l1:
                            bad = True
                            break
                    if bad:
                        break
                if bad:
                    break
            if bad:
                break
        if not bad:
            chosen.append(lid)
            for i in range(q):
                for j in range(q):
                    if i != j:
                        adj_pts[pts[i]].add((pts[j], lid))
    return chosen


def count_triangles_and_c4(q, line_pts_list):
    """
    Exact count of unordered affine triangles (3 distinct lines, 3 distinct points)
    and unordered affine C4's (4 distinct lines, 4 distinct points) in line_pts_list.
    """
    m = len(line_pts_list)
    inter = [[-1] * m for _ in range(m)]
    pt_to_lines = [[] for _ in range(q ** 4)]
    for i, pts in enumerate(line_pts_list):
        for p in pts:
            pt_to_lines[p].append(i)
    for p, llist in enumerate(pt_to_lines):
        k = len(llist)
        for a in range(k):
            la = llist[a]
            for b in range(a + 1, k):
                lb = llist[b]
                inter[la][lb] = p
                inter[lb][la] = p
    adj = [[] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if inter[i][j] != -1:
                adj[i].append(j)
                adj[j].append(i)
    triangles = 0
    for i in range(m):
        for j in adj[i]:
            if j <= i:
                continue
            p_ij = inter[i][j]
            for k in adj[j]:
                if k <= j:
                    continue
                p_jk = inter[j][k]
                p_ik = inter[i][k]
                if p_ik != -1 and p_ij != p_jk and p_jk != p_ik and p_ij != p_ik:
                    triangles += 1
    c4_ordered = 0
    for l1 in range(m):
        for l2 in adj[l1]:
            p12 = inter[l1][l2]
            for l3 in adj[l2]:
                if l3 == l1:
                    continue
                p23 = inter[l2][l3]
                if p23 == p12:
                    continue
                for l4 in adj[l3]:
                    if l4 == l1 or l4 == l2:
                        continue
                    p34 = inter[l3][l4]
                    p41 = inter[l4][l1]
                    if p41 == -1:
                        continue
                    if (
                        p34 != p23
                        and p34 != p12
                        and p41 != p34
                        and p41 != p23
                        and p41 != p12
                    ):
                        c4_ordered += 1
    assert c4_ordered % 8 == 0
    return triangles, c4_ordered // 8


def verify_suite1_stokes_and_closing():
    """
    Suite 1: Verify Theorem 1(1) across F_2, F_3, F_4:
      - Exact characterization: L in H_{B,k} iff B(X', X) == k(X' - X) for all X, X' in L.
      - Closed 4-cycle parallel-diagonal identity in K_q.
      - 2-step path midpoint hyperplane B(Y - X, P) = k(Y - X) and wedge invariance
        B(P - X, Y - P) = B(Y, X) - k(Y - X).
      - 3-step path contact-closing Mobius law.
    """
    print("[Suite 1] Testing unified Stokes law, 4-cycle diagonal identity, & 3-step closing...")
    for q in (2, 3, 4):
        gf = make_gf(q)
        add, sub, mul, inv = gf["add"], gf["sub"], gf["mul"], gf["inv"]
        # 1A. Exhaustive check of 4-cycle algebraic identity in F_q^2 (sampled/exhaustive)
        rng = random.Random(10 + q)
        for _ in range(300):
            ys = [rng.randrange(q) for _ in range(4)]
            zs = [rng.randrange(q) for _ in range(4)]
            lhs = 0
            for i in range(4):
                j = (i + 1) % 4
                term = sub[mul[ys[j]][zs[i]]][mul[zs[j]][ys[i]]]
                lhs = add[lhs][term]
            dy13 = sub[ys[0]][ys[2]]
            dz42 = sub[zs[3]][zs[1]]
            dz13 = sub[zs[0]][zs[2]]
            dy42 = sub[ys[3]][ys[1]]
            rhs = sub[mul[dy13][dz42]][mul[dz13][dy42]]
            assert lhs == rhs, "4-cycle symplectic-area diagonal identity failed"

        for mode in ("Kq", "Sq"):
            host = build_alternating_host(gf, mode)
            host_set = set(item["pts"] for item in host)

            # 1B. Check B(X', X) = k(X' - X) on 100% of host lines and fail on non-host lines
            for item in host:
                pts = [idx_to_pt4(idx, q) for idx in item["pts"]]
                for x0 in pts:
                    for x1 in pts:
                        diff = tuple(sub[x1[d]][x0[d]] for d in range(4))
                        b_x1_x0, _ = eval_B_and_k(gf, mode, x1, x0)
                        _, k_diff = eval_B_and_k(gf, mode, diff, x0)
                        assert b_x1_x0 == k_diff

            # Sample 300 random point pairs X != X' and verify L_{X,X'} in host iff B(X', X) == k(X' - X)
            for _ in range(300):
                i0 = rng.randrange(q ** 4)
                i1 = rng.randrange(q ** 4)
                if i0 == i1:
                    continue
                x0 = idx_to_pt4(i0, q)
                x1 = idx_to_pt4(i1, q)
                diff = tuple(sub[x1[d]][x0[d]] for d in range(4))
                line_pts = []
                for s in range(q):
                    ps = tuple(add[x0[d]][mul[s][diff[d]]] for d in range(4))
                    line_pts.append(pt4_to_idx(ps, q))
                in_host = tuple(sorted(line_pts)) in host_set
                b_x1_x0, _ = eval_B_and_k(gf, mode, x1, x0)
                _, k_diff = eval_B_and_k(gf, mode, diff, x0)
                assert in_host == (b_x1_x0 == k_diff)

            # 1C. Build point-to-host-line adjacency to test 2-step & 3-step laws
            pt_lines = [[] for _ in range(q ** 4)]
            for lid, item in enumerate(host):
                for p in item["pts"]:
                    pt_lines[p].append(lid)

            for _ in range(250):
                p_idx = rng.randrange(q ** 4)
                inc = pt_lines[p_idx]
                l1_id, l2_id = rng.sample(inc, 2)
                x_idx = rng.choice([u for u in host[l1_id]["pts"] if u != p_idx])
                y_idx = rng.choice([u for u in host[l2_id]["pts"] if u != p_idx])
                X = idx_to_pt4(x_idx, q)
                P = idx_to_pt4(p_idx, q)
                Y = idx_to_pt4(y_idx, q)
                yx = tuple(sub[Y[d]][X[d]] for d in range(4))
                px = tuple(sub[P[d]][X[d]] for d in range(4))
                yp = tuple(sub[Y[d]][P[d]] for d in range(4))

                # Midpoint hyperplane law: B(Y - X, P) == k(Y - X)
                b_yx_p, k_yx = eval_B_and_k(gf, mode, yx, P)
                assert b_yx_p == k_yx

                # Wedge invariance: B(P - X, Y - P) == B(Y, X) - k(Y - X)
                wedge, _ = eval_B_and_k(gf, mode, px, yp)
                b_y_x, _ = eval_B_and_k(gf, mode, Y, X)
                assert wedge == sub[b_y_x][k_yx]

            # 1D. 3-step path closing Mobius criterion
            if q >= 3:
                for _ in range(250):
                    l_mid = rng.randrange(len(host))
                    a_L = host[l_mid]["dir"]
                    base_mid = idx_to_pt4(host[l_mid]["pts"][0], q)
                    # parameterize L_mid(s) = base_mid + s * a_L
                    v_s, w_s = rng.sample(list(range(q)), 2)
                    X1 = tuple(add[base_mid[d]][mul[v_s][a_L[d]]] for d in range(4))
                    X2 = tuple(add[base_mid[d]][mul[w_s][a_L[d]]] for d in range(4))
                    x1_idx = pt4_to_idx(X1, q)
                    x2_idx = pt4_to_idx(X2, q)
                    l1_id = rng.choice([lid for lid in pt_lines[x1_idx] if lid != l_mid])
                    l3_id = rng.choice([lid for lid in pt_lines[x2_idx] if lid != l_mid])
                    a1 = host[l1_id]["dir"]
                    a3 = host[l3_id]["dir"]
                    s1 = rng.randrange(1, q)  # u - v
                    s3 = rng.randrange(1, q)  # t - w
                    s2 = sub[w_s][v_s]        # w - v != 0
                    X0 = tuple(add[X1[d]][mul[s1][a1[d]]] for d in range(4))
                    X3 = tuple(add[X2[d]][mul[s3][a3[d]]] for d in range(4))
                    if X0 == X3:
                        continue
                    diff30 = tuple(sub[X3[d]][X0[d]] for d in range(4))
                    b_30, _ = eval_B_and_k(gf, mode, X3, X0)
                    _, k_30 = eval_B_and_k(gf, mode, diff30, X0)
                    closes_in_host = (b_30 == k_30)

                    b_31, _ = eval_B_and_k(gf, mode, a3, a1)
                    b_3L, _ = eval_B_and_k(gf, mode, a3, a_L)
                    b_1L, _ = eval_B_and_k(gf, mode, a1, a_L)
                    mob_lhs = mul[b_31][inv[s2]]
                    mob_rhs = add[mul[b_3L][inv[s1]]][mul[b_1L][inv[s3]]]
                    assert closes_in_host == (mob_lhs == mob_rhs)
    print("  [PASS] Suite 1 verified across F_2, F_3, F_4 (Kq & Sq).")


def classify_cone_planes_and_prune(gf, mode, host, chosen_ids):
    """
    Partition non-radical lines of chosen_ids into W(3, q) 2-planes Pi_{lbar},
    prune radical lines through O and at most 1 Planar-Lemma outlier per 2-plane,
    and split into Type I (finite star center in F_q^4) and Type II (parallel pencil).
    """
    q = gf["q"]
    add, sub, mul = gf["add"], gf["sub"], gf["mul"]

    def is_radical_line(item):
        if mode == "Kq":
            # Radical center O = [e_x : 0] in PG(4, q) => affine lines in direction e_x = (1,0,0,0)
            return item["dir"] == (1, 0, 0, 0)
        if mode == "Sq":
            # Radical center O = [0 : 1] => affine lines passing through origin 0
            return 0 in item["pts"]
        raise ValueError(mode)

    def plane_key_of_line(item):
        if mode == "Kq":
            # Projection pi(x, y, z, w) = (y, z, w) gives a contact line in F_q^3
            pts3 = sorted(
                set(
                    (p[1], p[2], p[3])
                    for p in (idx_to_pt4(idx, q) for idx in item["pts"])
                )
            )
            assert len(pts3) == q
            return tuple(pts3)
        if mode == "Sq":
            # 2D vector subspace span(L) in F_q^4 -> its q+1 projective rays in PG(3, q)
            p0 = idx_to_pt4(item["pts"][0], q)
            p1 = idx_to_pt4(item["pts"][1], q)
            rays = set()
            for c0 in range(q):
                for c1 in range(q):
                    if c0 == 0 and c1 == 0:
                        continue
                    v = tuple(add[mul[c0][p0[d]]][mul[c1][p1[d]]] for d in range(4))
                    rays.add(canonical_pg_vec(gf, v))
            assert len(rays) == q + 1
            return tuple(sorted(rays))
        raise ValueError(mode)

    radical_ids = []
    plane_buckets = {}
    for lid in chosen_ids:
        item = host[lid]
        if is_radical_line(item):
            radical_ids.append(lid)
        else:
            pk = plane_key_of_line(item)
            plane_buckets.setdefault(pk, []).append(lid)

    type1_ids = []
    type2_ids = []
    type1_centers = {}
    outlier_count = 0

    for pk, lids in plane_buckets.items():
        if len(lids) == 1:
            # A single line is trivially a parallel pencil of size 1 (or star)
            type2_ids.extend(lids)
            continue
        # Find projective center in Pi_{pk} covering >= len(lids) - 1 lines:
        # Candidate finite centers: points appearing in >= 2 lines of lids
        pt_counts = {}
        for lid in lids:
            for p in host[lid]["pts"]:
                pt_counts[p] = pt_counts.get(p, 0) + 1
        best_pt, best_pt_cnt = None, 0
        for p, cnt in pt_counts.items():
            if mode == "Sq" and p == 0:
                continue
            if cnt > best_pt_cnt:
                best_pt, best_pt_cnt = p, cnt

        # Candidate infinite centers: direction appearing in >= 2 lines of lids
        dir_counts = {}
        for lid in lids:
            dvec = host[lid]["dir"]
            dir_counts[dvec] = dir_counts.get(dvec, 0) + 1
        best_dir, best_dir_cnt = None, 0
        for dvec, cnt in dir_counts.items():
            if cnt > best_dir_cnt:
                best_dir, best_dir_cnt = dvec, cnt

        assert max(best_pt_cnt, best_dir_cnt) >= len(lids) - 1, (
            "Planar Lemma violated inside isotropic 2-plane!"
        )
        if best_dir_cnt >= best_pt_cnt and best_dir_cnt >= len(lids) - 1:
            kept = [lid for lid in lids if host[lid]["dir"] == best_dir]
            outlier_count += len(lids) - len(kept)
            type2_ids.extend(kept)
        else:
            kept = [lid for lid in lids if best_pt in host[lid]["pts"]]
            outlier_count += len(lids) - len(kept)
            type1_ids.extend(kept)
            for lid in kept:
                type1_centers[lid] = best_pt

    return radical_ids, outlier_count, type1_ids, type2_ids, type1_centers, plane_buckets


def verify_suite2_cone_girth10_and_type1():
    """
    Suite 2: Verify Theorem 1(3)-(4) across F_2, F_3, F_4, F_5:
      - Total distinct 2-planes in full host: q^3 + q^2 for K_q, (q+1)(q^2+1) for S_q.
      - After radical + <=1 outlier/plane pruning on C4-free samples, L^* = L_I u L_II
        has ZERO affine triangles (T(L^*) == 0) and ZERO C4's (bipartite girth >= 10).
      - Type-I finite-star center pairs obey r_{a,b} in {0, 1} and |L_I| <= Type-I cap.
    """
    print("[Suite 2] Testing W(3,q) 2-plane cone, T(L*) = 0 girth-10 reduction, & Type-I bound...")
    for q in (2, 3, 4, 5):
        gf = make_gf(q)
        for mode in ("Kq", "Sq"):
            host = build_alternating_host(gf, mode)
            all_ids = list(range(len(host)))
            rad_all, _, _, _, _, all_planes = classify_cone_planes_and_prune(
                gf, mode, host, all_ids[:0]
            )
            # Check total plane count on full host
            non_rad_planes = set()
            rad_total = 0
            for item in host:
                if (mode == "Kq" and item["dir"] == (1, 0, 0, 0)) or (
                    mode == "Sq" and 0 in item["pts"]
                ):
                    rad_total += 1
                else:
                    if mode == "Kq":
                        pts3 = tuple(
                            sorted((idx_to_pt4(i, q)[1:]) for i in item["pts"])
                        )
                        non_rad_planes.add(pts3)
                    else:
                        p0 = idx_to_pt4(item["pts"][0], q)
                        p1 = idx_to_pt4(item["pts"][1], q)
                        add, mul = gf["add"], gf["mul"]
                        rays = set()
                        for c0 in range(q):
                            for c1 in range(q):
                                if c0 or c1:
                                    v = tuple(
                                        add[mul[c0][p0[d]]][mul[c1][p1[d]]]
                                        for d in range(4)
                                    )
                                    rays.add(canonical_pg_vec(gf, v))
                        non_rad_planes.add(tuple(sorted(rays)))
            if mode == "Kq":
                assert rad_total == q ** 3
                assert len(non_rad_planes) == q ** 3 + q ** 2
            else:
                assert rad_total == q ** 3 + q ** 2 + q + 1
                assert len(non_rad_planes) == (q + 1) * (q ** 2 + 1)

            # Now test greedy C4-free subset
            line_pts = [item["pts"] for item in host]
            chosen = greedy_c4_free_indices(q, line_pts, seed=77 + q)
            _, c4_before = count_triangles_and_c4(q, [line_pts[i] for i in chosen])
            assert c4_before == 0

            rad_ids, n_out, t1_ids, t2_ids, t1_centers, p_buckets = (
                classify_cone_planes_and_prune(gf, mode, host, chosen)
            )
            assert n_out <= len(p_buckets) <= (q + 1) * (q ** 2 + 1)
            l_star_ids = t1_ids + t2_ids
            tri_star, c4_star = count_triangles_and_c4(
                q, [line_pts[i] for i in l_star_ids]
            )
            assert tri_star == 0, "Expected T(L*) == 0 identically!"
            assert c4_star == 0, "Expected C4(L*) == 0 identically!"

            # Check Type-I center 2-path uniqueness r_{a, b} in {0, 1} and upper bound
            pt_to_t1 = [[] for _ in range(q ** 4)]
            for lid in t1_ids:
                c_l = t1_centers[lid]
                for p in host[lid]["pts"]:
                    if p != c_l:
                        pt_to_t1[p].append(lid)
            seen_center_pairs = set()
            for p, llist in enumerate(pt_to_t1):
                for i in range(len(llist)):
                    for j in range(len(llist)):
                        if i == j:
                            continue
                        ca = t1_centers[llist[i]]
                        cb = t1_centers[llist[j]]
                        assert ca != cb
                        assert (ca, cb) not in seen_center_pairs, (
                            "Duplicate 2-path between Type-I centers!"
                        )
                        seen_center_pairs.add((ca, cb))
            e_adj_cap = q * ((q + 1) ** 2) * (q ** 2 + 1)
            assert len(seen_center_pairs) <= e_adj_cap
            t1_bound = (
                ((q ** 2) / float(q - 1)) * math.sqrt(e_adj_cap + 0.25 * (q ** 4))
                + 0.5 * (q ** 4) / float(q - 1)
            )
            assert len(t1_ids) <= t1_bound + 1e-9
    print("  [PASS] Suite 2 verified across F_2, F_3, F_4, F_5 (Kq & Sq).")


def verify_suite3_spectra_cayley_and_slices():
    """
    Suite 3: Verify Theorem 2(1)-(3):
      - Exact spectrum of M_{K_q} M_{K_q}^T for q in {2, 3, 4}.
      - Exact 5D two-time Cayley Fourier spectrum lambda(xi) = q^2 N(xi) - (q - 1)
        and zero-error Parseval-Hoffman identity on C4-free Q_h (q in {2, 3}).
      - Exact 3D W(3, q) srg spectrum, 3D Heisenberg Cayley spectrum {-q, 0, +q},
        and 1-radical / q-transverse hyperplane intersection partition.
    """
    print("[Suite 3] Testing host singular spectrum, 5D Cayley identity, & 3D slice spectra...")
    # 3A. Exact M_{K_q} M_{K_q}^T eigenvalues & multiplicities for q in {2, 3, 4}
    for q in (2, 3, 4):
        gf = make_gf(q)
        host = build_alternating_host(gf, "Kq")
        n_pts = q ** 4
        n_lines = len(host)
        inc_mat = np.zeros((n_pts, n_lines), dtype=np.float64)
        for lid, item in enumerate(host):
            for p in item["pts"]:
                inc_mat[p, lid] = 1.0
        gram = np.dot(inc_mat, inc_mat.T)
        evals = np.linalg.eigvalsh(gram)
        expected = {
            q ** 3 + q ** 2 + q: 1,
            2 * (q ** 2) + q: (q * (q - 1) * (q + 1)) // 2,
            q ** 2 + q: (q ** 3) * (q - 1) + (q ** 2 - 1),
            q: (q * ((q - 1) ** 2)) // 2,
        }
        assert sum(expected.values()) == n_pts
        for val, mult in expected.items():
            cnt = int(np.sum(np.abs(evals - float(val)) < 1e-6))
            assert cnt == mult, "q=%d eig %d: got mult %d != %d" % (q, val, cnt, mult)

    # 3B. Exact 5D two-time Cayley spectrum & Parseval-Hoffman identity for q in {2, 3}
    for q in (2, 3):
        gf = make_gf(q)
        add, sub, mul, tr, p_char = (
            gf["add"],
            gf["sub"],
            gf["mul"],
            gf["tr"],
            gf["p"],
        )
        omega_p = np.exp(2j * np.pi / float(p_char))

        def psi(x):
            return omega_p ** tr[x]

        # Build step set S_Cay in K^5: (k1, k2, -u*k1, +u^2*k1, -u*k2)
        neg = gf["neg"]
        steps = []
        for k1 in range(q):
            for k2 in range(q):
                if k1 == 0 and k2 == 0:
                    continue
                for u in range(1, q):
                    u2 = mul[u][u]
                    s_vec = (
                        k1,
                        k2,
                        neg[mul[u][k1]],
                        mul[u2][k1],
                        neg[mul[u][k2]],
                    )
                    steps.append(s_vec)
        assert len(steps) == (q ** 2 - 1) * (q - 1)
        assert len(set(steps)) == len(steps), "5D Cayley steps must be pairwise distinct"
        steps_set = set(steps)
        for s_vec in steps:
            neg_s = tuple(neg[c] for c in s_vec)
            assert neg_s in steps_set, "5D Cayley step set must be symmetric"

        # Precompute N(xi) and verify Fourier sum == q^2 N(xi) - (q - 1) on all q^5 frequencies
        all_xis = []
        n_xi_arr = np.zeros(q ** 5, dtype=np.float64)
        for idx in range(q ** 5):
            tmp = idx
            xi = [0] * 5
            for d in range(4, -1, -1):
                xi[d] = tmp % q
                tmp //= q
            xi = tuple(xi)
            all_xis.append(xi)
            n_roots = 0
            for u in range(1, q):
                u2 = mul[u][u]
                # xi1 - u*xi3 + u^2*xi4 == 0 and xi2 - u*xi5 == 0
                eq1 = add[sub[xi[0]][mul[u][xi[2]]]][mul[u2][xi[3]]]
                eq2 = sub[xi[1]][mul[u][xi[4]]]
                if eq1 == 0 and eq2 == 0:
                    n_roots += 1
            n_xi_arr[idx] = float(n_roots)
            if idx != 0:
                assert 0 <= n_roots <= 2
            eig_sum = 0.0 + 0.0j
            for s_vec in steps:
                dot = 0
                for d in range(5):
                    dot = add[dot][mul[xi[d]][s_vec[d]]]
                eig_sum += psi(dot)
            expected_eig = (q ** 2) * n_roots - (q - 1)
            assert abs(eig_sum - expected_eig) < 1e-8

        # Build a C4-free subset E subseteq W_K (lines L(m,b,c,alpha,beta) = {(alpha*t+beta, t, m*t+b, b*t+c)})
        chart_lines = []
        chart_params = []
        for m in range(q):
            for al in range(q):
                for b in range(q):
                    for c in range(q):
                        for beta in range(q):
                            pts = []
                            for t in range(q):
                                x_c = add[mul[al][t]][beta]
                                y_c = t
                                z_c = add[mul[m][t]][b]
                                w_c = add[mul[b][t]][c]
                                pts.append(pt4_to_idx((x_c, y_c, z_c, w_c), q))
                            chart_lines.append(tuple(sorted(pts)))
                            chart_params.append((m, al, b, c, beta))
        chosen_chart = set(greedy_c4_free_indices(q, chart_lines, seed=99 + q))
        e_set = set(chart_params[i] for i in chosen_chart)

        # Pick a nonzero h = (dm, dal) with nonempty Q_h and test independence + Parseval-Hoffman identity
        tested_h = 0
        for dm in range(q):
            for dal in range(q):
                if dm == 0 and dal == 0:
                    continue
                q_h = set()
                for p5 in e_set:
                    p5_shift = (sub[p5[0]][dm], sub[p5[1]][dal], p5[2], p5[3], p5[4])
                    if p5_shift in e_set:
                        q_h.add(p5)
                if not q_h:
                    continue
                # Verify Q_h is an independent set in Cay(K^5, S_Cay)
                for p5 in q_h:
                    for s_vec in steps:
                        nbr = tuple(add[p5[d]][s_vec[d]] for d in range(5))
                        assert nbr not in q_h, "Q_h violated Cayley independence!"
                if tested_h < 2:
                    # Compute full 5D Fourier transform of 1_{Q_h}
                    mu_h = float(len(q_h)) / float(q ** 5)
                    assert mu_h <= 1.0 / float(q ** 2) + 1e-12
                    lhs_weighted = 0.0
                    for idx in range(1, q ** 5):
                        if n_xi_arr[idx] == 0.0:
                            continue
                        xi = all_xis[idx]
                        fhat = 0.0 + 0.0j
                        for p5 in q_h:
                            dot = 0
                            for d in range(5):
                                dot = add[dot][mul[xi[d]][p5[d]]]
                            fhat += psi(dot)
                        fhat /= float(q ** 5)
                        lhs_weighted += n_xi_arr[idx] * (abs(fhat) ** 2)
                    rhs_val = float(q - 1) * mu_h * (1.0 / float(q ** 2) - mu_h)
                    assert abs(lhs_weighted - rhs_val) < 1e-10
                    tested_h += 1
        assert tested_h >= 1

    # 3C. 3D Heisenberg Cayley spectrum {-q, 0, +q} & 1-radical / q-transverse hyperplane partition
    for q in (2, 3, 4):
        gf = make_gf(q)
        add, sub, mul, inv, tr, p_char = (
            gf["add"],
            gf["sub"],
            gf["mul"],
            gf["inv"],
            gf["tr"],
            gf["p"],
        )
        omega_p = np.exp(2j * np.pi / float(p_char))

        # 3D Heisenberg Cayley step set S_3 = {(u, v, v^2 / u) : u != 0, v in K}
        s3 = []
        for u in range(1, q):
            iu = inv[u]
            for v in range(q):
                s3.append((u, v, mul[mul[v][v]][iu]))
        assert len(s3) == q * (q - 1)
        for x0 in range(q):
            for x1 in range(q):
                for x2 in range(q):
                    if (x0, x1, x2) == (0, 0, 0):
                        continue
                    val = 0.0 + 0.0j
                    for u, v, w in s3:
                        dot = add[add[mul[x0][u]][mul[x1][v]]][mul[x2][w]]
                        val += omega_p ** tr[dot]
                    n_roots = sum(
                        1
                        for t in range(q)
                        if add[add[x0][mul[x1][t]]][mul[x2][mul[t][t]]] == 0
                    )
                    assert abs(val - float(q * n_roots - q)) < 1e-8

        # Hyperplane partition check on L^* = L_I u L_II subseteq K_q (for q in {2, 3})
        if q in (2, 3):
            host = build_alternating_host(gf, "Kq")
            line_pts = [item["pts"] for item in host]
            chosen = greedy_c4_free_indices(q, line_pts, seed=55 + q)
            _, _, t1_ids, t2_ids, t1_centers, p_buckets = classify_cone_planes_and_prune(
                gf, "Kq", host, chosen
            )
            l_star_ids = t1_ids + t2_ids
            l_star = [line_pts[i] for i in l_star_ids]
            # Count global intersections I(L*) = I_same + I_cross
            pt_deg = [0] * (q ** 4)
            for pts in l_star:
                for pt in pts:
                    pt_deg[pt] += 1
            i_global = sum(d * (d - 1) // 2 for d in pt_deg)

            t1_set = set(t1_ids)
            i_same = 0
            for pk, lids in p_buckets.items():
                s_t1 = sum(1 for lid in lids if lid in t1_set)
                i_same += s_t1 * (s_t1 - 1) // 2
            i_cross = i_global - i_same

            # Enumerate all q*(q^3+q^2+q+1) affine 3-hyperplanes n . X = c
            pg_normals = enumerate_pg3_directions(gf)
            e_rad = 0
            e_trans = 0
            for nvec in pg_normals:
                # O = [1:0:0:0] lies in closure(H) iff nvec[0] == 0
                has_O = (nvec[0] == 0)
                for c_rhs in range(q):
                    h_pts = set()
                    for idx in range(q ** 4):
                        pt = idx_to_pt4(idx, q)
                        dot = 0
                        for d in range(4):
                            dot = add[dot][mul[nvec[d]][pt[d]]]
                        if dot == c_rhs:
                            h_pts.add(idx)
                    l_h = [pts for pts in l_star if set(pts).issubset(h_pts)]
                    deg_h = {}
                    for pts in l_h:
                        for pt in pts:
                            deg_h[pt] = deg_h.get(pt, 0) + 1
                    e_h = sum(d * (d - 1) // 2 for d in deg_h.values())
                    if has_O:
                        e_rad += e_h
                    else:
                        e_trans += e_h
            assert e_rad == (q + 1) * i_same + i_cross
            assert e_trans == q * i_cross
    print("  [PASS] Suite 3 verified across F_2, F_3, F_4.")


def compute_b_P_and_b_L_star(gf, line_pts_list):
    """
    Exact computation of:
      B_P = max_{2-plane Pi ni P} d_Pi(P) for every point P in F_q^4,
      b_L^* = max_{3-hyperplane H supset L} #{M in L_H \ {L} : M cap L != empty} for every L.
    """
    q = gf["q"]
    add, sub, mul = gf["add"], gf["sub"], gf["mul"]
    m = len(line_pts_list)

    # Precompute directions of each line
    line_dirs = []
    pt_inc = [[] for _ in range(q ** 4)]
    for lid, pts in enumerate(line_pts_list):
        p0 = idx_to_pt4(pts[0], q)
        p1 = idx_to_pt4(pts[1], q)
        diff = tuple(sub[p1[d]][p0[d]] for d in range(4))
        dvec = canonical_pg_vec(gf, diff)
        line_dirs.append(dvec)
        for p in pts:
            pt_inc[p].append(lid)

    # All projective 2-planes in PG(3, q) (i.e. 3D subspaces of F_q^4): normal u in PG(3, q)
    # Wait: B_P is max over AFFINE 2-planes Pi ni P, which corresponds to a PROJECTIVE LINE in PG(3, q)
    # (a 2D vector subspace of directions!).
    # Two directions d1 != d2 span a unique 2D vector subspace of F_q^4.
    b_p = [0] * (q ** 4)
    for p in range(q ** 4):
        inc = pt_inc[p]
        if len(inc) <= 2:
            b_p[p] = len(inc)
            continue
        dirs_p = [line_dirs[lid] for lid in inc]
        best = 2
        for i in range(len(dirs_p)):
            u = dirs_p[i]
            for j in range(i + 1, len(dirs_p)):
                v = dirs_p[j]
                span2 = set()
                for c0 in range(q):
                    for c1 in range(q):
                        if c0 or c1:
                            w = tuple(add[mul[c0][u[d]]][mul[c1][v[d]]] for d in range(4))
                            span2.add(canonical_pg_vec(gf, w))
                cnt = sum(1 for dvec in dirs_p if dvec in span2)
                if cnt > best:
                    best = cnt
        b_p[p] = best

    # Compute b_L^* across all affine 3-hyperplanes H supset L
    pg_normals = enumerate_pg3_directions(gf)
    b_l_star = [0] * m
    line_sets = [set(pts) for pts in line_pts_list]
    for nvec in pg_normals:
        # Bucket lines by constant value nvec . X (if nvec . dir == 0)
        slice_lines = [[] for _ in range(q)]
        for lid, pts in enumerate(line_pts_list):
            dvec = line_dirs[lid]
            nd = 0
            for d in range(4):
                nd = add[nd][mul[nvec[d]][dvec[d]]]
            if nd != 0:
                continue
            p0 = idx_to_pt4(pts[0], q)
            c_val = 0
            for d in range(4):
                c_val = add[c_val][mul[nvec[d]][p0[d]]]
            slice_lines[c_val].append(lid)
        for c_val in range(q):
            lids_h = slice_lines[c_val]
            if len(lids_h) <= 1:
                continue
            pt_deg_h = {}
            for lid in lids_h:
                for p in line_pts_list[lid]:
                    pt_deg_h[p] = pt_deg_h.get(p, 0) + 1
            for lid in lids_h:
                # In H, distinct lines meet L in at most 1 point, and no two share 2 points:
                # wait - two distinct lines M1, M2 in H meeting L at the SAME point P both count!
                # And no line M != L meets L at 2 points. So #{M in L_H \ {L} : M cap L != empty}
                # equals sum_{P in L} (d_H(P) - 1)!
                b_lh = sum(pt_deg_h[p] - 1 for p in line_pts_list[lid])
                if b_lh > b_l_star[lid]:
                    b_l_star[lid] = b_lh
    return b_p, b_l_star


def verify_suite4_type2_scaling_bL_and_pole_obstruction():
    """
    Suite 4: Verify Theorem 2(4) & Theorem 3(1)-(3):
      - Affine-linear Type-II slope field alpha(m,b,c) = g0 + g1*m + g2*b + g3*c forces
        coplanarity B_X == q at 100% of points X in F_q^4 (killed by conlon_plane_review.md).
      - Nonlinear Type-II slope field alpha(m,b,c) = c^2 has B_X <= 2 on all y_0 != 0.
      - Exact b_L^* bound on L^* subseteq K_q, S_q: b_L^* <= 2 q + sum_{P in L} (B_P - 1).
      - Greedy C4-free scaling ratios M / q^4 decrease monotonically across q = 2, 3, 4, 5.
      - Nonlinear Dead-Corner A normal field u(x,y,z,w) = (1, x^2, y^2, z) produces curved
        hypersurfaces E_v of size q^3 whose intersection with EVERY affine 3-hyperplane H
        is <= 2 q^2 < q^3 for transverse v.
    """
    print("[Suite 4] Testing Type-II v10 collapse, b_L^* bound, scaling, & curved E_v barrier...")

    # 4A. Affine-linear Type-II slope field vs nonlinear c^2 Type-II slope field on F_5^4
    q = 5
    gf = make_gf(q)
    add, mul = gf["add"], gf["mul"]

    def build_type2_kq(alpha_fn):
        lines = []
        for m in range(q):
            for b in range(q):
                for c in range(q):
                    al = alpha_fn(m, b, c)
                    for beta in range(q):
                        pts = []
                        for t in range(q):
                            x_c = add[mul[al][t]][beta]
                            y_c = t
                            z_c = add[mul[m][t]][b]
                            w_c = add[mul[b][t]][c]
                            pts.append(pt4_to_idx((x_c, y_c, z_c, w_c), q))
                        lines.append(tuple(sorted(pts)))
        return lines

    lin_lines = build_type2_kq(lambda m, b, c: (1 + 2 * m + 3 * b + 4 * c) % q)
    bp_lin, _ = compute_b_P_and_b_L_star(gf, lin_lines)
    assert all(val == q for val in bp_lin), (
        "Affine-linear Type-II must concentrate all q lines per point into a 2-plane!"
    )

    quad_lines = build_type2_kq(lambda m, b, c: (c * c) % q)
    bp_quad, _ = compute_b_P_and_b_L_star(gf, quad_lines)
    for idx in range(q ** 4):
        _, y0, _, _ = idx_to_pt4(idx, q)
        if y0 != 0:
            assert bp_quad[idx] == 2, "Expected B_X == 2 for alpha=c^2 when y_0 != 0!"

    # 4B. Exact b_L^* inequality on L_II (and general good-point L^*) subseteq K_q, S_q
    for q_small in (2, 3):
        gf_s = make_gf(q_small)
        for mode in ("Kq", "Sq"):
            host = build_alternating_host(gf_s, mode)
            line_pts = [item["pts"] for item in host]
            chosen = greedy_c4_free_indices(q_small, line_pts, seed=123 + q_small)
            _, _, t1_ids, t2_ids, _, _ = classify_cone_planes_and_prune(
                gf_s, mode, host, chosen
            )
            l_t2 = [line_pts[i] for i in t2_ids]
            if l_t2:
                bp2, bl2 = compute_b_P_and_b_L_star(gf_s, l_t2)
                for lid, pts in enumerate(l_t2):
                    rhs2 = max(q_small, sum(max(0, bp2[p] - 1) for p in pts))
                    assert bl2[lid] <= rhs2, (
                        "Type-II b_L^* bound violated: got %d > %d" % (bl2[lid], rhs2)
                    )
            l_star = [line_pts[i] for i in (t1_ids + t2_ids)]
            pt_deg_star = [0] * (q_small ** 4)
            for pts in l_star:
                for p in pts:
                    pt_deg_star[p] += 1
            bp, bl_star = compute_b_P_and_b_L_star(gf_s, l_star)
            for lid, pts in enumerate(l_star):
                max_d_on_l = max(pt_deg_star[p] for p in pts)
                rhs = max(
                    (q_small - 1) + (max_d_on_l - 1),
                    sum(max(0, bp[p] - 1) for p in pts),
                )
                assert bl_star[lid] <= rhs, (
                    "L^* b_L^* bound violated: got %d > %d" % (bl_star[lid], rhs)
                )

    # 4C. Monotonic density decay M / q^4 across q = 2, 3, 4, 5 on K_q
    ratios = []
    for q_test in (2, 3, 4, 5):
        gf_t = make_gf(q_test)
        host = build_alternating_host(gf_t, "Kq")
        line_pts = [item["pts"] for item in host]
        best = max(
            len(greedy_c4_free_indices(q_test, line_pts, seed=400 + s))
            for s in range(2)
        )
        ratios.append(float(best) / float(q_test ** 4))
    for i in range(len(ratios) - 1):
        assert ratios[i + 1] < ratios[i], (
            "Expected greedy C4-free density M/q^4 on K_q to decrease monotonically!"
        )

    # 4D. Curved E_v hypersurface obstruction for nonlinear normal field u(x,y,z,w) = (1, x^2, y^2, z)
    for q_p in (5, 7):
        gf_p = make_gf(q_p)
        pg_normals = enumerate_pg3_directions(gf_p)
        # Take v = (0, 1, 1, 1): E_v = {(x,y,z,w) : x^2 + y^2 + z == 0 mod q_p}
        e_v = set()
        for idx in range(q_p ** 4):
            x, y, z, w = idx_to_pt4(idx, q_p)
            if (x * x + y * y + z) % q_p == 0:
                e_v.add(idx)
        assert len(e_v) == q_p ** 3
        max_h_overlap = 0
        for nvec in pg_normals:
            for c_rhs in range(q_p):
                cnt = 0
                for idx in e_v:
                    pt = idx_to_pt4(idx, q_p)
                    if (
                        nvec[0] * pt[0]
                        + nvec[1] * pt[1]
                        + nvec[2] * pt[2]
                        + nvec[3] * pt[3]
                    ) % q_p == c_rhs:
                        cnt += 1
                if cnt > max_h_overlap:
                    max_h_overlap = cnt
        # A smooth quadratic paraboloid z = -x^2 - y^2 meets every affine hyperplane in <= (2*q_p - 1)*q_p points
        assert max_h_overlap <= (2 * q_p - 1) * q_p < q_p ** 3, (
            "Curved E_v should not contain O(q^3) points on any single hyperplane!"
        )
    print("  [PASS] Suite 4 verified (ratios K_q M/q^4 = %s)." % (
        ", ".join("%.4f" % r for r in ratios)
    ))


def run_self_test():
    print("=== Running probe_alternating_contact_and_pole_rigidity.py --self-test ===")
    print("Python %s | NumPy %s" % (sys.version.split()[0], np.__version__))
    verify_suite1_stokes_and_closing()
    verify_suite2_cone_girth10_and_type1()
    verify_suite3_spectra_cayley_and_slices()
    verify_suite4_type2_scaling_bL_and_pole_obstruction()
    print("=== ALL SELF-TESTS PASSED (EXIT 0) ===")


def main():
    parser = argparse.ArgumentParser(
        description="Verify alternating linear contact host bounds & pole-flag rigidity."
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run complete self-test verification suite and exit 0.",
    )
    args = parser.parse_args()
    if args.self_test:
        run_self_test()
        sys.exit(0)
    run_self_test()


if __name__ == "__main__":
    main()
