#!/usr/bin/env python3
"""
Verification script for Route B v2:
1. Section 6 3D bilinear dual-ruling model L_{a,b} = (a, t, a*t + b), N_{c,d} = (s, c, lam*c*s + d)
   over F_p^3 (p = 3, 5, 7):
   - Total 2*p^2 lines, C4-free
   - Every L_{a,b} reaches p*(p-1) skew L_{a',b'} via a UNIQUE transversal N_{c,d} in the entire family
   - Directions of the two rulings lie on just 2 projective lines in PG(2, F_p)
2. Hyperplane second-moment identity in F_p^4:
   sum_H u_H^2 = (p^2 + p + 1)*u + u*(u - 1) + 2*p*(I_U + P_U)
3. Per-line PG(2, F_p) second-moment identity over hyperplanes H supset L:
   sum_{H supset L} (d_{L,H} - mu_L)^2 = p * (sum_{Pi supset L} w_{L,Pi}^2 - d_L^2 / (p^2 + p + 1))
4. Exhaustive classification of all 2-walks L - M - N inside H:
   - Degenerate (backtracking N=L, or concurrent L cap M = M cap N = {X})
   - Coplanar distinct-vertex (finite triangle, or L || N including multiple shared-endpoint transversals!)
   - Skew (L, N) with extra transversal M' in full family L -> exact triangle {M, M', N} or {M, M', L}
"""

import itertools
from collections import defaultdict
from verify_conlon_B_v1 import (
    canon_proj,
    generate_all_lines_fp4,
    greedy_c4_free_sample,
    affine_plane_key,
)


def generate_all_hyperplanes_fp4(p):
    """All p*(p^3+p^2+p+1) affine 3-hyperplanes n . x = c in F_p^4."""
    normals = set()
    for v in itertools.product(range(p), repeat=4):
        if any(v):
            normals.add(canon_proj(v, p))
    normals = sorted(normals)
    hyps = []
    pts = list(itertools.product(range(p), repeat=4))
    for n in normals:
        for c in range(p):
            hpts = frozenset(
                x for x in pts if sum(n[j] * x[j] for j in range(4)) % p == c
            )
            hyps.append((n, c, hpts))
    assert len(hyps) == p * (p**3 + p**2 + p + 1)
    return hyps


def verify_sec6_3d_model(p, lam=2):
    assert p >= 3 and (lam % p) not in (0, 1)
    L_fam = []
    N_fam = []
    for a in range(p):
        for b in range(p):
            lpts = frozenset(((a, t, (a * t + b) % p) for t in range(p)))
            ldir = canon_proj((0, 1, a), p)
            L_fam.append(((a, b), lpts, ldir))
    for c in range(p):
        for d in range(p):
            npts = frozenset(((s, c, (lam * c * s + d) % p) for s in range(p)))
            ndir = canon_proj((1, 0, (lam * c) % p), p)
            N_fam.append(((c, d), npts, ndir))

    all_lines = [("L", idx, lpts, ldir) for idx, (_, lpts, ldir) in enumerate(L_fam)] + [
        ("N", idx, npts, ndir) for idx, (_, npts, ndir) in enumerate(N_fam)
    ]
    assert len(all_lines) == 2 * p * p

    # Verify pairwise disjoint within L_fam and within N_fam
    for i in range(len(L_fam)):
        for j in range(i + 1, len(L_fam)):
            assert L_fam[i][1].isdisjoint(L_fam[j][1])
            assert N_fam[i][1].isdisjoint(N_fam[j][1])

    # Verify cross-intersection iff b - d == (lam - 1)*a*c (mod p)
    adj_LN = defaultdict(list)
    for i, ((a, b), lpts, _) in enumerate(L_fam):
        for j, ((c, d), npts, _) in enumerate(N_fam):
            inter = lpts & npts
            cond = ((b - d) % p) == (((lam - 1) * a * c) % p)
            if cond:
                assert len(inter) == 1
                adj_LN[i].append((j, next(iter(inter))))
            else:
                assert len(inter) == 0

    # Verify C4-free and every L_{a,b} reaches p*(p-1) skew L_{a',b'} via unique transversal
    for i in range(len(L_fam)):
        a_i, b_i = L_fam[i][0]
        reached_L = defaultdict(list)
        for j, pt1 in adj_LN[i]:
            # find all i2 != i meeting N_j
            for i2, ((a2, b2), lpts2, _) in enumerate(L_fam):
                if i2 == i:
                    continue
                inter2 = N_fam[j][1] & lpts2
                if inter2:
                    pt2 = next(iter(inter2))
                    reached_L[i2].append((j, pt1, pt2))
        skew_unique = 0
        for i2, trans_list in reached_L.items():
            # Two distinct L-lines have at most 1 common N-neighbor => C4-free!
            assert len(trans_list) == 1, f"Found >=2 common neighbors: {trans_list}"
            a2, b2 = L_fam[i2][0]
            _, pt1, pt2 = trans_list[0]
            if a2 != a_i and pt1 != pt2:
                # Check if skew: L_{a,b} and L_{a',b'} are disjoint, and a2 != a_i => non-parallel => skew!
                skew_unique += 1
        assert skew_unique == p * (p - 1), (skew_unique, p * (p - 1))

    # Verify directions lie on 2 projective lines in PG(2, F_p)
    L_dirs = {ldir for _, _, ldir in L_fam}
    N_dirs = {ndir for _, _, ndir in N_fam}
    assert len(L_dirs) == p and all(d[0] == 0 for d in L_dirs)
    assert len(N_dirs) == p and all(d[1] == 0 for d in N_dirs)
    print(f"[OK] Sec 6 3D bilinear model F_{p}^3 (lam={lam}): 2*{p}^2 lines, C4-free, {p*(p-1)} unique skew endpoints/line")


def verify_b_v2_on_fp4(p, seed=11, cap_lines=None):
    all_lines, dirs, pts = generate_all_lines_fp4(p)
    chosen = greedy_c4_free_sample(all_lines, seed=seed, target_max=cap_lines)
    hyps = generate_all_hyperplanes_fp4(p)
    u = len(chosen)

    # 1. Compute I_U, P_U and hyperplane second moment identity
    pt_to_lines = defaultdict(list)
    dir_counts = defaultdict(int)
    for lid, (lpts, ldir) in enumerate(chosen):
        dir_counts[ldir] += 1
        for x in lpts:
            pt_to_lines[x].append(lid)

    I_U = sum(len(lids) * (len(lids) - 1) // 2 for lids in pt_to_lines.values())
    P_U = sum(c * (c - 1) // 2 for c in dir_counts.values())

    line_hyps = defaultdict(list)
    u_H = []
    for hid, (_, _, hpts) in enumerate(hyps):
        cnt = 0
        for lid, (lpts, _) in enumerate(chosen):
            if lpts.issubset(hpts):
                cnt += 1
                line_hyps[lid].append(hid)
        u_H.append(cnt)

    for lid in range(u):
        assert len(line_hyps[lid]) == p * p + p + 1

    lhs_u2 = sum(c * c for c in u_H)
    rhs_u2 = (p * p + p + 1) * u + u * (u - 1) + 2 * p * (I_U + P_U)
    assert lhs_u2 == rhs_u2, (lhs_u2, rhs_u2)

    # 2. Build selected intersection graph G (say T_cap = 3) and test per-line PG(2,p) variance identity
    plane_lines = defaultdict(set)
    inter_pairs = []
    for x, lids in pt_to_lines.items():
        for i in range(len(lids)):
            for j in range(i + 1, len(lids)):
                l1, l2 = lids[i], lids[j]
                pkey, _ = affine_plane_key(x, chosen[l1][1], chosen[l2][1], p)
                inter_pairs.append((x, l1, l2, pkey))
                plane_lines[pkey].add(l1)
                plane_lines[pkey].add(l2)

    # Complete plane_lines with parallel lines too
    for pkey in list(plane_lines.keys()):
        for lid, (lpts, _) in enumerate(chosen):
            if lpts.issubset(pkey):
                plane_lines[pkey].add(lid)

    T_cap = 3
    adj_G = defaultdict(list)
    w_LPi = defaultdict(lambda: defaultdict(int))
    for x, l1, l2, pkey in inter_pairs:
        local_deg = sum(1 for lid in plane_lines[pkey] if x in chosen[lid][0])
        if local_deg <= T_cap and len(plane_lines[pkey]) <= 2 * T_cap:
            adj_G[l1].append((l2, x, pkey))
            adj_G[l2].append((l1, x, pkey))
            w_LPi[l1][pkey] += 1
            w_LPi[l2][pkey] += 1

    Q = p * p + p + 1
    for lid in range(u):
        d_L = len(adj_G[lid])
        mu_L = (p + 1) * d_L / Q
        var_lhs = 0.0
        for hid in line_hyps[lid]:
            hpts = hyps[hid][2]
            d_LH = sum(1 for (m, _, _) in adj_G[lid] if chosen[m][0].issubset(hpts))
            var_lhs += (d_LH - mu_L) ** 2
        sum_w2 = sum(w * w for w in w_LPi[lid].values())
        var_rhs = p * (sum_w2 - (d_L * d_L) / Q)
        assert abs(var_lhs - var_rhs) < 1e-7, (var_lhs, var_rhs)

    # 3. Exhaustively classify all 2-walks L - M - N in G and verify Section 4-5 taxonomy!
    counts = defaultdict(int)
    for L in range(u):
        for M, x1, pkey1 in adj_G[L]:
            for N, x2, pkey2 in adj_G[M]:
                if N == L:
                    counts["backtrack"] += 1
                elif x1 == x2:
                    counts["same_vertex"] += 1
                else:
                    # Check relationship between L and N
                    L_pts, L_dir = chosen[L]
                    N_pts, N_dir = chosen[N]
                    if L_pts & N_pts:
                        counts["coplanar_triangle"] += 1
                    elif L_dir == N_dir:
                        # Must lie in same plane as M!
                        assert pkey1 == pkey2
                        counts["coplanar_parallel"] += 1
                    else:
                        # L and N are SKEW! Check all transversals M' in full family chosen
                        transversals = []
                        for Mp, (mp_pts, _) in enumerate(chosen):
                            if Mp == L or Mp == N:
                                continue
                            i1 = L_pts & mp_pts
                            i2 = N_pts & mp_pts
                            if i1 and i2:
                                transversals.append((Mp, next(iter(i1)), next(iter(i2))))
                        assert any(t[0] == M for t in transversals)
                        if len(transversals) == 1:
                            counts["skew_unique"] += 1
                        else:
                            counts["skew_extra_transversal"] += 1
                            # Verify Section 5 triangle property for every extra transversal M' != M!
                            for Mp, y1, y2 in transversals:
                                if Mp == M:
                                    continue
                                # Cannot have (y1 == x1 and y2 == x2) or (y1 != x1 and y2 != x2) [no C4!]
                                assert (y1 == x1) ^ (y2 == x2), (
                                    f"Violation of C4-free transversal dichotomy: {(x1, x2)} vs {(y1, y2)}"
                                )
                                if y1 == x1:
                                    # {M, Mp, N} form a finite non-degenerate triangle!
                                    assert len(chosen[M][0] & chosen[Mp][0]) == 1
                                    assert len(chosen[Mp][0] & N_pts) == 1
                                    assert len(chosen[M][0] & N_pts) == 1
                                else:
                                    # {M, Mp, L} form a finite non-degenerate triangle!
                                    assert len(chosen[M][0] & chosen[Mp][0]) == 1
                                    assert len(chosen[Mp][0] & L_pts) == 1
                                    assert len(chosen[M][0] & L_pts) == 1

    print(
        f"[OK] F_{p}^4 B_v2 checks: u={u}, I={I_U}, P={P_U}, walk_taxonomy={dict(counts)}"
    )


def main():
    for p in [3, 5, 7]:
        verify_sec6_3d_model(p, lam=2)
    verify_b_v2_on_fp4(2, seed=11)
    verify_b_v2_on_fp4(3, seed=11)
    verify_b_v2_on_fp4(3, seed=29)
    print("ALL ROUTE B v2 CHECKS PASSED!")


if __name__ == "__main__":
    main()
