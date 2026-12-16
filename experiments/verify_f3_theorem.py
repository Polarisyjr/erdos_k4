"""
Verify two new results:
1. Pairwise disjointness of P_2^{s-good}(u) and B_{s-bad} <= 4*sqrt(N_Pi * I) in F_p^3
   (the core mechanism proving M(F_q^3) <= (2^{3/4} + o(1)) q^{9/4}).
2. Explicit Sidon-restricted v1 host in F_p^4 giving |A|*p^3 lines with NO C_3 and NO C_4
   (for p=5, |A|=3 gives 375 girth->=10 lines; asymptotically (1-o(1)) q^{7/2}).
"""

from collections import defaultdict
import itertools
import math
import random
import sys

sys.path.insert(0, "/mnt/raid0/Jirong/icml/erdos-girth-k4/experiments")
from lines_fq4 import LineSpace, greedy_search, canonical_line, verify_family


def plane_key(sp: LineSpace, l1: int, l2: int):
    """Canonical key for the unique affine 2-plane spanned by intersecting lines l1, l2 in F_p^3."""
    p = sp.p
    b1, d1 = sp.lines[l1]
    _, d2 = sp.lines[l2]
    # Cross product in F_p^3 gives normal vector
    nx = (d1[1] * d2[2] - d1[2] * d2[1]) % p
    ny = (d1[2] * d2[0] - d1[0] * d2[2]) % p
    nz = (d1[0] * d2[1] - d1[1] * d2[0]) % p
    n = [nx, ny, nz]
    # Normalize normal vector
    for x in n:
        if x != 0:
            inv = pow(x, p - 2, p)
            n = [(c * inv) % p for c in n]
            break
    c = sum(n[i] * b1[i] for i in range(3)) % p
    return (tuple(n), c)


def verify_f3_disjointness(p: int, seed: int = 0):
    sp = LineSpace.build(p=p, dim=3)
    # Test both random greedy and star-seeded greedy
    for mode in ("greedy", "star+greedy"):
        rng = random.Random(seed)
        order = list(range(len(sp.lines)))
        if mode == "star+greedy":
            star = [i for i in order if 0 in sp.line_pts[i]]
            rest = [i for i in order if 0 not in sp.line_pts[i]]
            rng.shuffle(star)
            rng.shuffle(rest)
            order = star + rest
        else:
            rng.shuffle(order)

        chosen = set()
        pt_adj = [set() for _ in range(sp.n_points)]
        for lid in order:
            if not sp.creates_c4(chosen, pt_adj, lid):
                chosen.add(lid)
                for pid in sp.line_pts[lid]:
                    pt_adj[pid].add(lid)

        fam = sorted(chosen)
        # Group lines into affine 2-planes
        planes = defaultdict(set)
        I_pairs = 0
        for pid in range(sp.n_points):
            adj = list(pt_adj[pid])
            I_pairs += len(adj) * (len(adj) - 1) // 2
            for l1, l2 in itertools.combinations(adj, 2):
                planes[plane_key(sp, l1, l2)].add(l1)
                planes[plane_key(sp, l1, l2)].add(l2)

        # Identify triangle-containing 2-planes, their finite center c(Pi), and unique e(Pi)
        strictly_bad = set()  # ordered pairs (u, L)
        sum_s_pi = 0
        for pkey, plines in planes.items():
            if len(plines) < 3:
                continue
            # Count point degrees restricted to plines
            local_deg = defaultdict(int)
            for l in plines:
                for pid in sp.line_pts[l]:
                    local_deg[pid] += 1
            # Check if there's a triangle in plines
            max_pt, max_d = max(local_deg.items(), key=lambda kv: kv[1])
            if max_d < len(plines):
                # Must have max_d == len(plines) - 1 by Plane Lemma!
                # Wait: could plines be parallel + 1 transversal (max_d == 2, no triangles)?
                # Check if at least two lines through max_pt meet an exceptional line!
                not_through = [l for l in plines if max_pt not in sp.line_pts[l]]
                if len(not_through) == 1 and max_d >= 2:
                    e_pi = not_through[0]
                    star_lines = [l for l in plines if max_pt in sp.line_pts[l]]
                    # Verify whether e_pi actually creates triangles (meets >= 2 star lines)
                    e_pts = set(sp.line_pts[e_pi])
                    hitting = [l for l in star_lines if e_pts & set(sp.line_pts[l])]
                    if len(hitting) >= 2:
                        sum_s_pi += len(star_lines)
                        for l in star_lines:
                            if e_pts & set(sp.line_pts[l]):
                                strictly_bad.add((l, e_pi))  # Type 1
                                strictly_bad.add((e_pi, l))  # Type 2
                else:
                    # Must have zero triangles in this plane (e.g., parallel pencil + 1 line)
                    for l1, l2, l3 in itertools.combinations(plines, 3):
                        p12 = set(sp.line_pts[l1]) & set(sp.line_pts[l2])
                        p23 = set(sp.line_pts[l2]) & set(sp.line_pts[l3])
                        p13 = set(sp.line_pts[l1]) & set(sp.line_pts[l3])
                        assert not (p12 and p23 and p13 and p12 != p23)

        # Build P_2^{s-good}(u) for every u and assert ZERO collisions!
        seen_pairs = {}
        total_p2_good = 0
        for u in fam:
            good_by_pt = []
            for pid in sp.line_pts[u]:
                good_here = [l for l in pt_adj[pid] if l != u and (u, l) not in strictly_bad]
                good_by_pt.append(good_here)
            for i in range(len(good_by_pt)):
                for j in range(i + 1, len(good_by_pt)):
                    for l1 in good_by_pt[i]:
                        for l2 in good_by_pt[j]:
                            pair = (l1, l2) if l1 < l2 else (l2, l1)
                            assert pair not in seen_pairs, (
                                f"Collision {pair} between u={u} and v={seen_pairs[pair]}!"
                            )
                            seen_pairs[pair] = u
                            total_p2_good += 1

        N_pi = p**3 + p**2 + p
        rhs_bad = 4 * math.sqrt(N_pi * I_pairs)
        assert len(strictly_bad) <= rhs_bad + 1e-9
        print(
            f"F_{p}^3 [{mode:11s}] | M={len(fam):2d}, I={I_pairs:3d}, "
            f"B_sbad={len(strictly_bad):3d} <= {rhs_bad:6.1f}, "
            f"|P2_good|={total_p2_good:4d} <= C(M,2)={len(fam)*(len(fam)-1)//2:4d} | DISJOINT OK"
        )


def verify_sidon_v1_fq4(p: int, A: list):
    """Verify v1 host restricted to Sidon slope set A in F_p^4 has 0 C3 and 0 C4."""
    sp = LineSpace.build(p=p, dim=4)
    line_to_id = {line: i for i, line in enumerate(sp.lines)}
    fam = []
    for m in A:
        for b, z0, w0 in itertools.product(range(p), repeat=3):
            pt = (0, b, z0, w0)
            d = (1, m % p, (m * m) % p, b % p)
            fam.append(line_to_id[canonical_line(pt, d, p)])
    c3, c4 = verify_family(sp, fam)
    assert c3 == 0 and c4 == 0, f"Found cycles: c3={c3}, c4={c4}"
    print(
        f"F_{p}^4 Sidon-v1 (A={A}) | M={len(fam)} "
        f"(ratio M/q^(7/2)={len(fam)/(p**3.5):.3f}) | C3={c3}, C4={c4} OK"
    )


if __name__ == "__main__":
    for p in (3, 5):
        verify_f3_disjointness(p, seed=7)
    verify_sidon_v1_fq4(3, [0, 1, 2])
    verify_sidon_v1_fq4(5, [0, 1, 2])
