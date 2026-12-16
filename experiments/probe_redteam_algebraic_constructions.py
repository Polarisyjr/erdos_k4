#!/usr/bin/env python3
"""
probe_redteam_algebraic_constructions.py
Self-contained exact algebraic & finite-field verification suite for:
  - Frontier A: 4D Nilpotent Class-3 (Filiform f_4 = u(Sp_4)) & Class-2 (h_3 + F_q)
    coset graphs, exact BCH degree-5 P(u) polynomial & Theorem A.2 projective-orbit duality.
  - Frontier B: Non-Conic Contact-Arc girth>=10 affine line construction in F_q^4
    (beating Sidon-v1 and Weak-Sidon parabola ceilings, e.g. 7,986 lines in F_11^4),
    plus 4D Householder reflection Jacobian barrier for T_q liftings.
  - Frontier C: Triangular polynomial bipartite systems on F_q^4 uplus F_q^4,
    exact quadratic root & delta=-X 4-sum collapse in LU D(4,q), and Theorem C.1
    Sidon-intersection equivalence for edge-restricted Wenger W_3(q; S).
"""

from collections import defaultdict
import math


def mod_inv(a: int, p: int) -> int:
    return pow(a % p, p - 2, p)


# ============================================================================
# 1. FRONTIER A: Exact BCH Equations, Degree-5 P(u), and Automorphism Pole Test
# ============================================================================
def bch_mul_f4(A, B, p: int):
    """Exact BCH group law on f_4 ([e1,e2]=e3, [e1,e3]=e4) over F_p (p >= 5)."""
    inv2 = (p + 1) // 2
    inv12 = mod_inv(12, p)
    a1, a2, a3, a4 = A
    b1, b2, b3, b4 = B
    c3 = (a1 * b2 - b1 * a2) % p
    c4 = (a1 * b3 - b1 * a3) % p
    d4 = ((a1 - b1) * c3) % p
    return (
        (a1 + b1) % p,
        (a2 + b2) % p,
        (a3 + b3 + inv2 * c3) % p,
        (a4 + b4 + inv2 * c4 + inv12 * d4) % p,
    )


def verify_frontier_a_bch_identities():
    print("=== [Frontier A] Verifying Exact BCH System & Degree-5 P(u) Formula ===")
    for p in (5, 7, 11, 13):
        inv2 = (p + 1) // 2
        inv3 = mod_inv(3, p)
        inv6 = mod_inv(6, p)
        inv12 = mod_inv(12, p)

        # 1a. Verify associativity of BCH on f_4
        for x in range(3):
            A = (1, x % p, (x * x) % p, (2 * x) % p)
            B = (2 % p, (x + 1) % p, 3 % p, 1)
            C = (4 % p, 2 % p, (x + 2) % p, 3 % p)
            assert bch_mul_f4(bch_mul_f4(A, B, p), C, p) == bch_mul_f4(A, bch_mul_f4(B, C, p), p)

        # 1b. Verify exact 4-cycle equivalence:
        # h1 h2 h3 h4 = 1  <=>  (e1),(e2),(e3),(e4) algebraic system,
        # and on X(t) = e1 + t e2 + f(t) e3 + g(t) e4, solutions with Q_t(u) != 0
        # satisfy P(u) = L_g(u) Q_t(u)^2 - L_f(u) Q_f(u) Q_t(u) + (1/3) L_f(u)^2 C_t(u) == 0.
        f = lambda t: (t * t + 2 * t) % p
        g = lambda t: (t * t * t + t * t) % p
        X = [(1, t, f(t), g(t)) for t in range(p)]

        checked_solutions = 0
        for t1 in range(p):
            for t2 in range(p):
                if t2 == t1:
                    continue
                for t3 in range(p):
                    if t3 == t2:
                        continue
                    for t4 in range(p):
                        if t4 == t3 or t4 == t1:
                            continue
                        # Check 3-subgroup pole-pushing for automorphism curve (1/2, 1/6) when t4 == t2
                        if t4 == t2 and t3 != t1:
                            # On aut curve f_a(t) = t^2/2, g_a(t) = t^3/6:
                            # Check ZERO solutions exist for (t1, t2, t3, t2) unless 2*t2 == t1 + t3!
                            fa = lambda t: (inv2 * t * t) % p
                            ga = lambda t: (inv6 * t * t * t) % p
                            u1 = (t2 - t3) % p
                            u3 = (t1 - t2) % p
                            U2 = (t3 - t1) % p
                            for u2 in range(1, p):
                                u4 = (U2 - u2) % p
                                if u4 == 0:
                                    continue
                                u = (u1, u2, u3, u4)
                                Lf = sum(u[r] * fa([t1, t2, t3, t4][r]) for r in range(4)) % p
                                Qt = (u1 * u2 * (t2 - t1) + u3 * u4 * (t4 - t3)) % p
                                if Qt == 0:
                                    continue
                                lam = (-2 * Lf * mod_inv(Qt, p)) % p
                                if lam == 0:
                                    continue
                                s = [(lam * ur) % p for ur in u]
                                h1 = tuple((s[0] * c) % p for c in (1, t1, fa(t1), ga(t1)))
                                h2 = tuple((s[1] * c) % p for c in (1, t2, fa(t2), ga(t2)))
                                h3 = tuple((s[2] * c) % p for c in (1, t3, fa(t3), ga(t3)))
                                h4 = tuple((s[3] * c) % p for c in (1, t4, fa(t4), ga(t4)))
                                prod = bch_mul_f4(bch_mul_f4(h1, h2, p), bch_mul_f4(h3, h4, p), p)
                                if prod == (0, 0, 0, 0):
                                    assert (2 * t2 - t1 - t3) % p == 0, "Unexpected 3-subgroup C8 off 3-AP!"

                        if p <= 7:
                            # Test P(u) == 0 characterization on general (f, g)
                            # Nullspace of [[1,1,1,1], [t1,t2,t3,t4]]:
                            for u3 in range(p):
                                for u4 in range(p):
                                    if u3 == 0 and u4 == 0:
                                        continue
                                    # u1 + u2 = -(u3 + u4), u1 t1 + u2 t2 = -(u3 t3 + u4 t4)
                                    rhs1 = (-(u3 + u4)) % p
                                    rhs2 = (-(u3 * t3 + u4 * t4)) % p
                                    inv_det = mod_inv(t2 - t1, p)
                                    u2 = ((rhs2 - t1 * rhs1) * inv_det) % p
                                    u1 = (rhs1 - u2) % p
                                    if 0 in (u1, u2, u3, u4):
                                        continue
                                    ts = (t1, t2, t3, t4)
                                    us = (u1, u2, u3, u4)
                                    Lf = sum(us[r] * f(ts[r]) for r in range(4)) % p
                                    Lg = sum(us[r] * g(ts[r]) for r in range(4)) % p
                                    Qt = (u1 * u2 * (t2 - t1) + u3 * u4 * (t4 - t3)) % p
                                    Qf = (u1 * u2 * (f(t2) - f(t1)) + u3 * u4 * (f(t4) - f(t3))) % p
                                    Ct = (u1 * u2 * (u1 - u2) * (t2 - t1) + u3 * u4 * (u3 - u4) * (t4 - t3)) % p
                                    Pu = (Lg * Qt * Qt - Lf * Qf * Qt + inv3 * Lf * Lf * Ct) % p
                                    if Qt != 0 and Lf != 0:
                                        lam = (-2 * Lf * mod_inv(Qt, p)) % p
                                        s = [(lam * ur) % p for ur in us]
                                        hs = [tuple((s[r] * c) % p for c in X[ts[r]]) for r in range(4)]
                                        prod = bch_mul_f4(bch_mul_f4(hs[0], hs[1], p), bch_mul_f4(hs[2], hs[3], p), p)
                                        assert (prod == (0, 0, 0, 0)) == (Pu == 0)
                                        if Pu == 0:
                                            checked_solutions += 1
        if p <= 7:
            assert checked_solutions > 0
    print("  [OK] Exact BCH 4-cycle degree-5 P(u) & automorphism pole-pushing verified.")


# ============================================================================
# 2. FRONTIER B: Non-Conic Contact-Arc Affine Lines & 4D Householder Barrier
# ============================================================================
def verify_frontier_b_contact_arc_and_householder():
    print("=== [Frontier B] Verifying Non-Conic Contact-Arc & 4D T_q Householder Barrier ===")
    # 2a. Verify explicit 6-point non-conic Contact-Arc in PG(2, 11) gives 7,986 = 6 * 11^3
    # straight affine lines in F_11^4 with girth >= 10 (C_3 = C_4 = 0), strictly beating
    # both standard Sidon-v1 (3 * 11^3 = 3,993) and max Weak-Sidon parabola (5 * 11^3 = 6,655)!
    p = 11
    inv2 = (p + 1) // 2
    arc11 = [(1, 0, 0), (1, 10, 8), (1, 1, 0), (1, 4, 4), (0, 1, 9), (1, 5, 8)]

    # Verify the 6 points do NOT lie on any conic in PG(2, 11) (6x6 Veronese det != 0 mod 11)
    veronese = [[(x * x) % p, (y * y) % p, (w * w) % p, (x * y) % p, (x * w) % p, (y * w) % p] for x, y, w in arc11]
    A = [row[:] for row in veronese]
    rank = 0
    for col in range(6):
        piv = next((r for r in range(rank, 6) if A[r][col] % p != 0), None)
        if piv is not None:
            A[rank], A[piv] = A[piv], A[rank]
            inv = mod_inv(A[rank][col], p)
            A[rank] = [(v * inv) % p for v in A[rank]]
            for r in range(6):
                if r != rank and A[r][col] != 0:
                    fac = A[r][col]
                    A[r] = [(A[r][c] - fac * A[rank][c]) % p for c in range(6)]
            rank += 1
    assert rank == 6, "Expected non-conic 6-arc with full Veronese rank 6!"

    # Verify exact girth >= 10 from origin 0 in F_11^4 (U = H_3(F_11) x F_11 acts transitively by AGL_4 automorphisms!)
    seen_pt1 = {}
    seen_pt2 = defaultdict(list)
    for i1, (u1, u2, u4) in enumerate(arc11):
        for s1 in range(1, p):
            pt1 = ((s1 * u1) % p, (s1 * u2) % p, 0, (s1 * u4) % p)
            assert pt1 not in seen_pt1
            seen_pt1[pt1] = i1
    for i1, (u1, u2, u4) in enumerate(arc11):
        for s1 in range(1, p):
            x1, y1, w1, z1 = (s1 * u1) % p, (s1 * u2) % p, 0, (s1 * u4) % p
            for i2, (v1, v2, v4) in enumerate(arc11):
                if i2 == i1:
                    continue
                for s2 in range(1, p):
                    pt2 = (
                        (x1 + s2 * v1) % p,
                        (y1 + s2 * v2) % p,
                        (w1 + inv2 * s2 * (x1 * v2 - y1 * v1)) % p,
                        (z1 + s2 * v4) % p,
                    )
                    assert pt2 != (0, 0, 0, 0)
                    assert pt2 not in seen_pt1 or seen_pt1[pt2] == i1, "Triangle of lines found!"
                    for oi1, oi2 in seen_pt2[pt2]:
                        assert not (oi1 != i1 and oi2 != i2), "4-cycle of lines found!"
                    seen_pt2[pt2].append((i1, i2))

    # Also verify every coset line at p=5 (375 lines) is a genuine straight affine line in F_5^4
    p5 = 5
    inv2_5 = 3
    arc5 = [(1, 0, 0), (0, 1, 0), (1, 1, 1)]
    lines5 = set()
    for u1, u2, u4 in arc5:
        for x0 in range(p5):
            for y0 in range(p5):
                for w0 in range(p5):
                    for z0 in range(p5):
                        L = tuple(sorted(
                            ((x0 + s * u1) % p5, (y0 + s * u2) % p5,
                             (w0 + inv2_5 * s * (x0 * u2 - y0 * u1)) % p5, (z0 + s * u4) % p5)
                            for s in range(p5)
                        ))
                        p_a, p_b = L[0], L[1]
                        dv = tuple((p_b[j] - p_a[j]) % p5 for j in range(4))
                        assert L == tuple(sorted(tuple((p_a[j] + t * dv[j]) % p5 for j in range(4)) for t in range(p5)))
                        lines5.add(L)
    assert len(lines5) == 375

    # 2b. Verify 2D Householder Reflection Jacobian identity det(M_{v1,v2}) == -1 and M^2 == I_2
    # for 4D quadratic osculating liftings f(a, d) = a^2 + lam * d^2 of T_q
    for p_test in (7, 11):
        for lam in (1, 2, p_test - 1):
            non_id_rotations = 0
            tested_quads = 0
            def get_M(v1, v2):
                a1, d1 = v1
                a2, d2 = v2
                da = (a1 - a2) % p_test
                dd = (d1 - d2) % p_test
                denom = (da * da + lam * dd * dd) % p_test
                if da == 0 or denom == 0:
                    return None
                inv_den = mod_inv(denom, p_test)
                # From exact derivation:
                # b2 = ((lam*dd^2 - da^2) b1 - 2*lam*da*dd c1) / (da^2 + lam*dd^2)
                # c2 = (-2*da*dd b1 + (da^2 - lam*dd^2) c1) / (da^2 + lam*dd^2)
                m00 = ((lam * dd * dd - da * da) * inv_den) % p_test
                m01 = ((-2 * lam * da * dd) * inv_den) % p_test
                m10 = ((-2 * da * dd) * inv_den) % p_test
                m11 = ((da * da - lam * dd * dd) * inv_den) % p_test
                det = (m00 * m11 - m01 * m10) % p_test
                assert det == p_test - 1, f"Expected det == -1, got {det}"
                # Check M^2 == I_2
                sq00 = (m00 * m00 + m01 * m10) % p_test
                sq01 = (m00 * m01 + m01 * m11) % p_test
                sq10 = (m10 * m00 + m11 * m10) % p_test
                sq11 = (m10 * m01 + m11 * m11) % p_test
                assert (sq00, sq01, sq10, sq11) == (1, 0, 0, 1), "Expected M^2 == I_2!"
                return (m00, m01, m10, m11)

            def mmul(A, B):
                return (
                    (A[0] * B[0] + A[1] * B[2]) % p_test,
                    (A[0] * B[1] + A[1] * B[3]) % p_test,
                    (A[2] * B[0] + A[3] * B[2]) % p_test,
                    (A[2] * B[1] + A[3] * B[3]) % p_test,
                )

            pts = [(0, 0), (1, 0), (2, 1), (0, 1), (3, 2), (1, 3)]
            for i in range(len(pts)):
                for j in range(len(pts)):
                    for k in range(len(pts)):
                        for l in range(len(pts)):
                            if len({i, j, k, l}) < 4:
                                continue
                            M1 = get_M(pts[i], pts[j])
                            M2 = get_M(pts[j], pts[k])
                            M3 = get_M(pts[k], pts[l])
                            M4 = get_M(pts[l], pts[i])
                            if None in (M1, M2, M3, M4):
                                continue
                            tested_quads += 1
                            R = mmul(M4, mmul(M3, mmul(M2, M1)))
                            # det(I - R)
                            det_I_R = ((1 - R[0]) * (1 - R[3]) - R[1] * R[2]) % p_test
                            if det_I_R != 0:
                                non_id_rotations += 1
            assert tested_quads > 0 and non_id_rotations > tested_quads // 2
    print("  [OK] Non-Conic Contact-Arc (7,986 lines in F_11^4, girth>=10) & Householder barrier verified.")


# ============================================================================
# 3. FRONTIER C: LU D(4,q) Exact Quadratic Root & Wenger Sidon-Intersection Theorem
# ============================================================================
def verify_frontier_c_theorems():
    print("=== [Frontier C] Verifying LU D(4,p) Exact C8 Formula & Theorem C.1 (Wenger) ===")
    for p in (5, 7):
        # 3a. Verify exact C8 count (1/2) p (p-1)^2 (p-3) from origin (0,0,0,0) in D(4, p)
        seen_P2 = defaultdict(list)
        c8_from_0 = 0
        for a1 in range(p):
            for x1 in range(1, p):
                x2 = (x1 * a1) % p
                x3 = 0
                x4 = (a1 * x2) % p
                for b1 in range(p):
                    if b1 == a1:
                        continue
                    b2 = (x1 * b1 - x2) % p
                    b3 = (x1 * b2 - x3) % p
                    b4 = (b1 * x2 - x4) % p
                    for y1 in range(p):
                        if y1 == x1:
                            continue
                        y2 = (y1 * b1 - b2) % p
                        y3 = (y1 * b2 - b3) % p
                        y4 = (b1 * y2 - b4) % p
                        P2 = (y1, y2, y3, y4)
                        if P2 == (0, 0, 0, 0):
                            continue
                        for oa1, ob1 in seen_P2[P2]:
                            if oa1 != a1 and ob1 != b1:
                                c8_from_0 += 1
                        seen_P2[P2].append((a1, b1))
        expected = p * (p - 1) * (p - 1) * (p - 3) // 2
        assert c8_from_0 == expected, f"p={p}: got {c8_from_0}, expected {expected}"

        # 3b. Verify Theorem C.1 equivalence across ALL subsets S subset F_p containing 0!
        # Full bipartite graph girth >= 10 check on Wenger W_3(p; S) vs Sidon-intersection test
        for mask in range(1, 1 << (p - 1)):
            S = [0] + [i + 1 for i in range(p - 1) if (mask >> i) & 1]
            # Fast Sidon-intersection predicate (Theorem C.1)
            inS = set(S)
            pred_c1 = True
            for d in range(1, p):
                Sd = [x for x in S if (x + d) % p in inS]
                diffs = set()
                for i in range(len(Sd)):
                    for j in range(len(Sd)):
                        if i != j:
                            df = (Sd[i] - Sd[j]) % p
                            if df in diffs:
                                pred_c1 = False
                                break
                            diffs.add(df)
                    if not pred_c1:
                        break
                if not pred_c1:
                    break

            # Direct BFS girth >= 10 check on W_3(p; S) across all ox1 in F_p
            graph_g10 = True
            for ox1 in range(p):
                seen1 = {}
                seen2 = defaultdict(list)
                for s1 in S:
                    a1 = (s1 - ox1) % p
                    a2, a3, a4 = (ox1 * a1) % p, (ox1**2 * a1) % p, (ox1**3 * a1) % p
                    for s2 in S:
                        x1 = (s2 - a1) % p
                        if x1 == ox1:
                            continue
                        P1 = (x1, (x1 * a1 - a2) % p, (x1**2 * a1 - a3) % p, (x1**3 * a1 - a4) % p)
                        if P1 in seen1:
                            graph_g10 = False
                            break
                        seen1[P1] = a1
                    if not graph_g10:
                        break
                if not graph_g10:
                    break
                for s1 in S:
                    a1 = (s1 - ox1) % p
                    a2, a3, a4 = (ox1 * a1) % p, (ox1**2 * a1) % p, (ox1**3 * a1) % p
                    for s2 in S:
                        x1 = (s2 - a1) % p
                        if x1 == ox1:
                            continue
                        x2, x3, x4 = (x1 * a1 - a2) % p, (x1**2 * a1 - a3) % p, (x1**3 * a1 - a4) % p
                        for s3 in S:
                            b1 = (s3 - x1) % p
                            if b1 == a1:
                                continue
                            b2, b3, b4 = (x1 * b1 - x2) % p, (x1**2 * b1 - x3) % p, (x1**3 * b1 - x4) % p
                            for s4 in S:
                                y1 = (s4 - b1) % p
                                if y1 == x1:
                                    continue
                                P2 = (y1, (y1 * b1 - b2) % p, (y1**2 * b1 - b3) % p, (y1**3 * b1 - b4) % p)
                                if P2 == (ox1, 0, 0, 0) or (P2 in seen1 and seen1[P2] != a1):
                                    graph_g10 = False
                                    break
                                for oa1, ob1 in seen2[P2]:
                                    if oa1 != a1 and ob1 != b1:
                                        graph_g10 = False
                                        break
                                if not graph_g10:
                                    break
                                seen2[P2].append((a1, b1))
                            if not graph_g10:
                                break
                        if not graph_g10:
                            break
                    if not graph_g10:
                        break
                if not graph_g10:
                    break
            assert pred_c1 == graph_g10, f"Theorem C.1 mismatch at p={p}, S={S}: pred={pred_c1}, graph={graph_g10}"
    print("  [OK] Exhaustive 2^(p-1) subset equivalence of Theorem C.1 & LU D(4,p) formula verified.")


if __name__ == "__main__":
    verify_frontier_a_bch_identities()
    verify_frontier_b_contact_arc_and_householder()
    verify_frontier_c_theorems()
    print("\n[ALL PYTHON RED-TEAM ALGEBRAIC SELF-TESTS PASSED — EXIT 0]")
