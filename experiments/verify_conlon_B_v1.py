#!/usr/bin/env python3
"""
Verification script for Route B v1:
- Variance identities for A_D (directions in PG(3,q)) and A_Z (finite centers in F_q^4)
- Projection loss inequality G_P <= (T + 1) * Delta_P for BOTH infinite centers D and
  finite centers Z (with projective closure of affine lines, i.e. adding direction points!)
- Distinctness and lower bound >= 2*(q - 2)*G_P for fiber 2-segment paths
- Global non-unique path collision identity sum_{r>=2} r <= 2 * sum C(r,2) = 12*(q-2)*J
- Section 6 single-direction construction (q^3 lines, C4-free, projection loss q^3 - q^2,
  q^2*(q-1)*q*(q-1) unique 2-path ordered endpoint pairs along D)
"""

import itertools
import random
from collections import defaultdict


def canon_proj(vec, p):
    """Canonical representative of a nonzero vector in PG(n-1, F_p)."""
    for x in vec:
        if x % p != 0:
            inv = pow(x % p, p - 2, p)
            return tuple((v * inv) % p for v in vec)
    raise ValueError("Zero vector")


def generate_all_lines_fp4(p):
    """Return list of all affine lines in F_p^4, each as frozenset of 4-tuples, plus direction."""
    dirs = set()
    for v in itertools.product(range(p), repeat=4):
        if any(v):
            dirs.add(canon_proj(v, p))
    dirs = sorted(dirs)

    seen = set()
    lines = []
    pts = list(itertools.product(range(p), repeat=4))
    for d in dirs:
        # find first nonzero coord of d
        piv = next(i for i, x in enumerate(d) if x != 0)
        for pt in pts:
            if pt[piv] != 0:
                continue
            lpts = frozenset(
                tuple((pt[j] + t * d[j]) % p for j in range(4))
                for t in range(p)
            )
            if lpts not in seen:
                seen.add(lpts)
                lines.append((lpts, d))
    return lines, dirs, pts


def has_c4_with_new_line(chosen_lines, new_line, pt_to_lines):
    """Check if adding new_line creates a 4-cycle of 4 distinct lines at 4 distinct finite points:
    new_line --(u1)-- L1 --(v1)-- L2 --(v2)-- L3 --(u3)-- new_line.
    """
    lpts, _ = new_line
    # Map point v -> list of (u, lid) where lid meets new_line at u and v in lid \ {u}
    pt_from_nbr = defaultdict(list)
    line_hits = defaultdict(list)
    for u in lpts:
        for lid in pt_to_lines[u]:
            for v in chosen_lines[lid][0]:
                if v != u:
                    pt_from_nbr[v].append((u, lid))
                    for lid2 in pt_to_lines[v]:
                        if lid2 != lid:
                            line_hits[lid2].append((v, u, lid))
    for lid2, entries in line_hits.items():
        if len(entries) < 2:
            continue
        for i in range(len(entries)):
            v1, u1, lid1 = entries[i]
            for j in range(i + 1, len(entries)):
                v2, u3, lid3 = entries[j]
                if v1 != v2 and u1 != u3 and lid1 != lid3:
                    return True
    return False


def greedy_c4_free_sample(all_lines, seed, target_max=None):
    rng = random.Random(seed)
    order = list(range(len(all_lines)))
    rng.shuffle(order)
    chosen = []
    pt_to_lines = defaultdict(list)
    for idx in order:
        cand = all_lines[idx]
        if not has_c4_with_new_line(chosen, cand, pt_to_lines):
            new_id = len(chosen)
            chosen.append(cand)
            for u in cand[0]:
                pt_to_lines[u].append(new_id)
            if target_max and len(chosen) >= target_max:
                break
    return chosen


def affine_plane_key(pt, d1, d2, p):
    """Canonical representation of the affine 2-plane pt + span(d1, d2) in F_p^4."""
    pts = set()
    for a in range(p):
        for b in range(p):
            pts.add(tuple((pt[j] + a * d1[j] + b * d2[j]) % p for j in range(4)))
    # Also compute projective line at infinity (set of p+1 directions)
    inf_dirs = set()
    for a in range(p):
        for b in range(p):
            if a == 0 and b == 0:
                continue
            v = tuple((a * d1[j] + b * d2[j]) % p for j in range(4))
            inf_dirs.add(canon_proj(v, p))
    return frozenset(pts), frozenset(inf_dirs)


def proj_line_from_finite_center(line_pts, line_dir, Z, p):
    """
    Projective closure of affine line projected from finite center Z in F_p^4 to PG(3, F_p)
    Wait: in PG(4, F_p), points are [1 : x1 : x2 : x3 : x4] (finite) and [0 : d1 : d2 : d3 : d4] (infinite).
    Z = [1 : z1 : z2 : z3 : z4].
    Projection from Z maps Q != Z in PG(4, F_p) to the line span(Z, Q), i.e., Q mod Z:
    - For finite Y != Z: [1:Y] - [1:Z] = [0 : Y - Z], represented by canon_proj(Y - Z, p) in PG(3, F_p)!
    - For infinite point D = [0 : d]: span([1:Z], [0:d]) intersects H_inf = {x0 = 0} at [0 : d] itself!!
      Wait: let's check! Any point in span([1:Z], [0:d]) has form alpha*[1:Z] + beta*[0:d];
      its unique intersection with H_inf = {x0 = 0} is [0 : d] = canon_proj(d, p)!!
    Returns None if Z in line_pts (degenerate: collapses to single point canon_proj(d, p)),
    else frozenset of p+1 points in PG(3, F_p).
    """
    if Z in line_pts:
        return None
    img = set()
    for Y in line_pts:
        diff = tuple((Y[j] - Z[j]) % p for j in range(4))
        img.add(canon_proj(diff, p))
    img.add(line_dir)
    assert len(img) == p + 1, f"Expected p+1={p+1} projective image points, got {len(img)}"
    return frozenset(img)


def proj_line_from_direction(line_pts, line_dir, D, p):
    """
    Quotient projection along direction D:
    Returns None if line_dir == D (collapsed to point),
    else canonical coset set of p affine lines -> frozenset of p^2 points (the 2-plane L + span(D)).
    """
    if line_dir == D:
        return None
    plane_pts = set()
    for Y in line_pts:
        for t in range(p):
            plane_pts.add(tuple((Y[j] + t * D[j]) % p for j in range(4)))
    assert len(plane_pts) == p * p
    return frozenset(plane_pts)


def verify_family(chosen, dirs, pts, p, T_cap, label=""):
    M = len(chosen)
    pt_to_lines = defaultdict(list)
    for lid, (lpts, d) in enumerate(chosen):
        for u in lpts:
            pt_to_lines[u].append(lid)

    # 1. Enumerate all intersecting pairs and group by affine 2-plane
    plane_lines = defaultdict(set)
    plane_inf = {}
    all_intersections = []
    for u, lids in pt_to_lines.items():
        for i in range(len(lids)):
            for j in range(i + 1, len(lids)):
                l1, l2 = lids[i], lids[j]
                _, d1 = chosen[l1]
                _, d2 = chosen[l2]
                pkey, inf_dirs = affine_plane_key(u, d1, d2, p)
                plane_inf[pkey] = inf_dirs
                all_intersections.append((u, l1, l2, pkey))

    # Also find ALL lines of chosen lying in each active affine plane pkey
    for pkey in list(plane_inf.keys()):
        for lid, (lpts, _) in enumerate(chosen):
            if lpts.issubset(pkey):
                plane_lines[pkey].add(lid)

    # Select turns where number of lines in Pi through vertex u is <= T_cap
    selected_turns = []
    w_Pi = defaultdict(int)
    inf_line_weight = defaultdict(int)
    for u, l1, l2, pkey in all_intersections:
        local_deg = sum(1 for lid in plane_lines[pkey] if u in chosen[lid][0])
        if local_deg <= T_cap:
            selected_turns.append((u, l1, l2, pkey))
            w_Pi[pkey] += 1
            inf_line_weight[plane_inf[pkey]] += 1

    W = len(selected_turns)
    sum_w2 = sum(w * w for w in w_Pi.values())
    sum_u2 = sum(u * u for u in inf_line_weight.values())
    assert sum_u2 <= (p * p) * sum_w2

    # 2. Check infinite centers (directions D in PG(3,p))
    A_D = {}
    E_D = defaultdict(int)
    for u, l1, l2, pkey in selected_turns:
        d1 = chosen[l1][1]
        d2 = chosen[l2][1]
        E_D[d1] += 1
        E_D[d2] += 1
    assert sum(E_D.values()) == 2 * W

    for D in dirs:
        A_D[D] = sum(w for pkey, w in w_Pi.items() if D in plane_inf[pkey])

    num_dirs = p**3 + p**2 + p + 1
    assert len(dirs) == num_dirs
    mu_D = (p + 1) * W / num_dirs
    var_sum_D = sum((A_D[D] - mu_D) ** 2 for D in dirs)
    assert var_sum_D <= (p * p + p) * sum_u2 + 1e-7, (var_sum_D, (p * p + p) * sum_u2)

    # Check projection loss & paths for every direction D
    for D in dirs:
        G_D = A_D[D] - E_D[D]
        assert G_D >= 0
        imgs = set()
        for lpts, ld in chosen:
            im = proj_line_from_direction(lpts, ld, D, p)
            if im is not None:
                imgs.add(im)
        N_D = len(imgs)
        Delta_D = M - N_D
        assert G_D <= (T_cap + 1) * Delta_D, f"Dir loss failed: G_D={G_D}, T={T_cap}, Delta_D={Delta_D}"

        # Count distinct 2-segment paths on D-fibers from unremoved selected turns
        counted_paths = set()
        for u, l1, l2, pkey in selected_turns:
            if D not in plane_inf[pkey]:
                continue
            if D == chosen[l1][1] or D == chosen[l2][1]:
                continue
            # All affine lines in pkey with direction D
            l1_pts = chosen[l1][0]
            l2_pts = chosen[l2][0]
            for y1 in l1_pts:
                if y1 == u:
                    continue
                # fiber through y1 in direction D
                for t in range(1, p):
                    cand_y2 = tuple((y1[j] + t * D[j]) % p for j in range(4))
                    if cand_y2 in l2_pts and cand_y2 != u:
                        counted_paths.add((y1, u, cand_y2, l1, l2))
                        counted_paths.add((cand_y2, u, y1, l2, l1))
        # Note for infinite center D, line at infinity excludes BOTH d1 and d2 simultaneously, so >= 2*(p-1)*G_D >= 2*(p-2)*G_D!
        assert len(counted_paths) >= 2 * (p - 2) * G_D

    # 3. Check finite centers Z in F_p^4
    A_Z = {Z: 0 for Z in pts}
    E_Z = defaultdict(int)
    for pkey, w in w_Pi.items():
        for Z in pkey:
            A_Z[Z] += w
    for u, l1, l2, pkey in selected_turns:
        union_pts = chosen[l1][0] | chosen[l2][0]
        assert len(union_pts) == 2 * p - 1
        for Z in union_pts:
            E_Z[Z] += 1
    assert sum(E_Z.values()) == (2 * p - 1) * W

    mu_Z = W / (p * p)
    var_sum_Z = sum((A_Z[Z] - mu_Z) ** 2 for Z in pts)
    rhs_Z = (p * p) * (p * p + p + 1) * sum_w2
    assert var_sum_Z <= rhs_Z + 1e-7, (var_sum_Z, rhs_Z)

    # Sample finite centers (all for p=2,3; 80 centers for p=5 to stay super fast)
    test_Z = pts if p <= 3 else pts[:80]
    for Z in test_Z:
        G_Z = A_Z[Z] - E_Z[Z]
        assert G_Z >= 0
        imgs = set()
        for lpts, ld in chosen:
            im = proj_line_from_finite_center(lpts, ld, Z, p)
            if im is not None:
                imgs.add(im)
        N_Z = len(imgs)
        Delta_Z = M - N_Z
        assert G_Z <= (T_cap + 1) * Delta_Z, f"Finite loss failed: G_Z={G_Z}, T={T_cap}, Delta_Z={Delta_Z}"

        counted_paths = set()
        for u, l1, l2, pkey in selected_turns:
            if Z not in pkey:
                continue
            l1_pts = chosen[l1][0]
            l2_pts = chosen[l2][0]
            if Z in l1_pts or Z in l2_pts:
                continue
            for y1 in l1_pts:
                if y1 == u:
                    continue
                f_dir = canon_proj(tuple((y1[j] - Z[j]) % p for j in range(4)), p)
                for t in range(1, p):
                    cand = tuple((Z[j] + t * f_dir[j]) % p for j in range(4))
                    if cand != y1 and cand != u and cand in l2_pts:
                        counted_paths.add((y1, u, cand, l1, l2))
                        counted_paths.add((cand, u, y1, l2, l1))
        assert len(counted_paths) >= 2 * (p - 2) * G_Z, (len(counted_paths), 2 * (p - 2) * G_Z)

    # 4. Global path multiplicity identity: sum r = 2*(p-1)^2 * I, sum C(r,2) = 6*(p-2) * J
    I_tot = len(all_intersections)
    r_map = defaultdict(int)
    for u, l1, l2, _ in all_intersections:
        for y1 in chosen[l1][0]:
            if y1 == u:
                continue
            for y2 in chosen[l2][0]:
                if y2 == u:
                    continue
                r_map[(y1, y2)] += 1
                r_map[(y2, y1)] += 1
    assert sum(r_map.values()) == 2 * ((p - 1) ** 2) * I_tot
    coll = sum(r * (r - 1) // 2 for r in r_map.values())
    non_unique = sum(r for r in r_map.values() if r >= 2)
    assert non_unique <= 2 * coll
    if p > 2:
        assert coll % (6 * (p - 2)) == 0
        J_tot = coll // (6 * (p - 2))
        assert J_tot <= I_tot

    print(
        f"[OK] F_{p}^4 {label}: M={M}, I={I_tot}, T_cap={T_cap}, W={W}, "
        f"varD_ratio={var_sum_D / max(1.0, (p*p+p)*sum_u2):.3f}, "
        f"varZ_ratio={var_sum_Z / max(1.0, rhs_Z):.3f}"
    )


def verify_sec6_example(p):
    """Verify Section 6 single-direction construction in F_p^4."""
    D = (1, 0, 0, 0)
    # Partition F_p^4 into p^2 parallel 2-planes containing D=(1,0,0,0) and e2=(0,1,0,0):
    # indexed by (x3, x4) in F_p^2. In each plane, pick center (0, 0, x3, x4) and all p non-D lines!
    lines = []
    for x3 in range(p):
        for x4 in range(p):
            for slope in range(p):
                d = canon_proj((slope, 1, 0, 0), p)
                lpts = frozenset(
                    ((t * slope) % p, t % p, x3, x4) for t in range(p)
                )
                lines.append((lpts, d))
    assert len(lines) == p**3
    # Project along D: each plane projects to a single line {( *, x3, x4 )} -> p^2 image lines
    imgs = set()
    for lpts, ld in lines:
        im = proj_line_from_direction(lpts, ld, D, p)
        assert im is not None
        imgs.add(im)
    assert len(imgs) == p**2
    delta = len(lines) - len(imgs)
    assert delta == p**3 - p**2

    # Count ordered endpoint pairs along D-fibers and verify r == 1 for all of them
    pt_to_lines = defaultdict(list)
    for lid, (lpts, _) in enumerate(lines):
        for u in lpts:
            pt_to_lines[u].append(lid)

    r_map = defaultdict(int)
    for u, lids in pt_to_lines.items():
        for i in range(len(lids)):
            for j in range(i + 1, len(lids)):
                l1, l2 = lids[i], lids[j]
                for y1 in lines[l1][0]:
                    if y1 == u:
                        continue
                    for y2 in lines[l2][0]:
                        if y2 == u:
                            continue
                        r_map[(y1, y2)] += 1
                        r_map[(y2, y1)] += 1

    d_fiber_unique_pairs = 0
    for (y1, y2), r in r_map.items():
        assert r == 1, f"Expected unique 2-path, got r={r}"
        diff = tuple((y2[j] - y1[j]) % p for j in range(4))
        if canon_proj(diff, p) == D:
            d_fiber_unique_pairs += 1

    expected = (p**2) * (p - 1) * p * (p - 1)
    assert d_fiber_unique_pairs == expected, (d_fiber_unique_pairs, expected)
    print(
        f"[OK] Sec 6 single-direction example F_{p}^4: M={len(lines)}, "
        f"Delta_D={delta}, unique_D_fiber_pairs={d_fiber_unique_pairs}"
    )


def main():
    for p, cap_lines in [(2, None), (3, None), (5, 160)]:
        all_lines, dirs, pts = generate_all_lines_fp4(p)
        for seed in [7, 42]:
            chosen = greedy_c4_free_sample(all_lines, seed=seed, target_max=cap_lines)
            for T_cap in [2, 3, p + 1]:
                verify_family(chosen, dirs, pts, p, T_cap=T_cap, label=f"seed={seed}")
        verify_sec6_example(p)
    print("ALL ROUTE B v1 CHECKS PASSED!")


if __name__ == "__main__":
    main()
