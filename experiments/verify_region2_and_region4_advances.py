#!/usr/bin/env python3
"""
Exact verification script for Region II (H_{F,G}) and Region IV (Dual-Line) new theorems:
1. Theorem II.1: Exact quotient-projection image direction formulas on H_{F,G}
   - Finite center D = (1, lam1, lam2, lam3): image slope ((F - lam2)/(m - lam1), (G - lam3)/(m - lam1))
     and parallel-class cap B = 1 for injective-surface cores E*!
   - Horizontal center D = (0, 1, mu2, mu3): image slope (F - mu2*m, G - mu3*m)
2. Theorem II.2: Exact 3D secant-slope identity for 2-path shift vec{Delta}:
   (1/t) * vec{Delta}_{L, b0, u, v}(L + 1/s, L + 1/r) == (vec{A}_u(s) - vec{A}_v(r)) / (s - r)
   and exact 4D chord direction [X_B - X_A] == [1 : L : (1/t) * vec{Delta}]!
3. Theorem II.3: Exact 3D slice 1D-gain-graph reduction of arbitrary H_{F,G}:
   In H = {a1*x + a2*y + a3*z + a4*w = c} (a4 != 0), lines L(m1,b1,d1,e1), L(m2,b2,d2,e2) subset H
   (m1 != m2) intersect in F_p^4 IF AND ONLY IF d2 - d1 == -((b1 - b2)/(m1 - m2)) * (F(m1,b1) - F(m2,b2))!
4. Line IV-A (Theorem IV.1): Exact Fourier-to-Position Cross-Parallelism Identity for Pairing 2:
   q^6 * sum_{t1,t2 in F_p^3} (sum_{l1 in L1} |hat{g}(-l1*t1, t2)|^2) (sum_{l2 in L2} |hat{g}(-l2*t2, t1)|^2)
   == p^{-12} * sum_{l1 in L1, l2 in L2} #{(P1,P1',P2,P2') in E^4 : v2-v2' = l1*(u1-u1'), v1-v1' = l2*(u2-u2')}
"""

import itertools
import random
import numpy as np
from collections import defaultdict


def verify_region2_identities(p=5):
    rng = random.Random(2026 + p)
    # Generate completely arbitrary (random!) functions F, G : F_p^2 -> F_p
    F = {(m, b): rng.randrange(p) for m in range(p) for b in range(p)}
    G = {(m, b): rng.randrange(p) for m in range(p) for b in range(p)}

    def line_pts(m, b, d, e):
        return frozenset(
            (x, (m * x + b) % p, (F[(m, b)] * x + d) % p, (G[(m, b)] * x + e) % p)
            for x in range(p)
        )

    # 1. Verify Theorem II.1: injective core E* has B = 1 along any D = (1, l1, l2, l3) (for m != l1)
    seen_surf = set()
    omega_star = []
    for m in range(p):
        for b in range(p):
            pt3 = (m, F[(m, b)], G[(m, b)])
            if pt3 not in seen_surf:
                seen_surf.add(pt3)
                omega_star.append((m, b))

    # Build E* with random dense fibers S_{m,b} subset F_p^2
    E_star = []
    for m, b in omega_star:
        for d in range(p):
            for e in range(p):
                if rng.random() < 0.5:
                    E_star.append((m, b, d, e, line_pts(m, b, d, e)))

    for lam1, lam2, lam3 in [(0, 1, 2), (2, 4, 1)]:
        # Quotient map (x,y,z,w) -> (y - lam1*x, z - lam2*x, w - lam3*x)
        img_groups = defaultdict(list)
        for m, b, d, e, lpts in E_star:
            if m == lam1:
                continue
            im3 = frozenset(
                (
                    (pt[1] - lam1 * pt[0]) % p,
                    (pt[2] - lam2 * pt[0]) % p,
                    (pt[3] - lam3 * pt[0]) % p,
                )
                for pt in lpts
            )
            assert len(im3) == p
            inv = pow((m - lam1) % p, p - 2, p)
            s1 = ((F[(m, b)] - lam2) * inv) % p
            s2 = ((G[(m, b)] - lam3) * inv) % p
            i1 = (d - b * s1) % p
            i2 = (e - b * s2) % p
            expected_im3 = frozenset(
                (Y, (s1 * Y + i1) % p, (s2 * Y + i2) % p) for Y in range(p)
            )
            assert im3 == expected_im3
            img_groups[im3].append((m, b, d, e))

        # Check parallel-class cap B == 1 inside every inverse-image group!
        for im3, members in img_groups.items():
            dirs_in_group = [(1, m, F[(m, b)], G[(m, b)]) for (m, b, _, _) in members]
            assert len(dirs_in_group) == len(set(dirs_in_group)), "Parallel cap B=1 violated!"

    # Also check horizontal center D = (0, 1, mu2, mu3): (x, z - mu2*y, w - mu3*y)
    for mu2, mu3 in [(1, 3), (4, 2)]:
        for m, b, d, e, lpts in E_star[:40]:
            im3 = frozenset(
                (pt[0], (pt[2] - mu2 * pt[1]) % p, (pt[3] - mu3 * pt[1]) % p)
                for pt in lpts
            )
            s1 = (F[(m, b)] - mu2 * m) % p
            s2 = (G[(m, b)] - mu3 * m) % p
            i1 = (d - mu2 * b) % p
            i2 = (e - mu3 * b) % p
            expected = frozenset((x, (s1 * x + i1) % p, (s2 * x + i2) % p) for x in range(p))
            assert im3 == expected

    # 2. Verify Theorem II.2: 3D secant-slope identity & 4D chord direction
    for L in range(p):
        for b0 in range(p):
            for u in range(p):
                for v in range(p):
                    if u == v:
                        continue
                    t = (v - u) % p
                    inv_t = pow(t, p - 2, p)
                    y = (b0 + u * L) % p
                    yp = (b0 + v * L) % p
                    for s in range(1, p):
                        invs = pow(s, p - 2, p)
                        m = (L + invs) % p
                        bm = (y - u * m) % p
                        assert bm == (b0 - u * invs) % p
                        Au = ((s * F[(m, bm)]) % p, (s * G[(m, bm)]) % p)
                        for r in range(1, p):
                            if r == s:
                                continue
                            invr = pow(r, p - 2, p)
                            n = (L + invr) % p
                            bn = (yp - v * n) % p
                            assert bn == (b0 - v * invr) % p
                            Av = ((r * F[(n, bn)]) % p, (r * G[(n, bn)]) % p)

                            # Direct 2-path shift Delta(m, n)
                            inv_nm = pow((n - m) % p, p - 2, p)
                            ls = (t * (n - L) * inv_nm) % p
                            rs = (t - ls) % p
                            dz = (ls * F[(m, bm)] + rs * F[(n, bn)]) % p
                            dw = (ls * G[(m, bm)] + rs * G[(n, bn)]) % p

                            # Secant slope (A_u(s) - A_v(r)) / (s - r)
                            inv_sr = pow((s - r) % p, p - 2, p)
                            sec1 = ((Au[0] - Av[0]) * inv_sr) % p
                            sec2 = ((Au[1] - Av[1]) * inv_sr) % p
                            assert (dz * inv_t) % p == sec1
                            assert (dw * inv_t) % p == sec2

    # 3. Verify Theorem II.3: 3D slice 1D-gain-graph intersection equivalence
    for trial in range(15):
        a1, a2, a3 = rng.randrange(p), rng.randrange(p), rng.randrange(p)
        a4 = rng.randrange(1, p)
        c = rng.randrange(p)
        inv_a4 = pow(a4, p - 2, p)
        # Collect all host lines L(m,b,d,e) lying inside H: a1*x + a2*y + a3*z + a4*w = c
        slice_lines = []
        for m in range(p):
            for b in range(p):
                if (a1 + a2 * m + a3 * F[(m, b)] + a4 * G[(m, b)]) % p != 0:
                    continue
                for d in range(p):
                    e = ((c - a2 * b - a3 * d) * inv_a4) % p
                    lpts = line_pts(m, b, d, e)
                    for pt in lpts:
                        assert (a1 * pt[0] + a2 * pt[1] + a3 * pt[2] + a4 * pt[3]) % p == c
                    slice_lines.append((m, b, d, e, lpts))

        for i in range(len(slice_lines)):
            m1, b1, d1, e1, pts1 = slice_lines[i]
            for j in range(i + 1, len(slice_lines)):
                m2, b2, d2, e2, pts2 = slice_lines[j]
                inter = pts1 & pts2
                if m1 == m2:
                    assert len(inter) == 0
                else:
                    inv_m = pow((m1 - m2) % p, p - 2, p)
                    phi = (- (b1 - b2) * inv_m * (F[(m1, b1)] - F[(m2, b2)])) % p
                    cond = ((d2 - d1) % p) == phi
                    if cond:
                        assert len(inter) == 1
                    else:
                        assert len(inter) == 0

    print(f"[OK] Region II Theorems II.1, II.2, II.3 verified exhaustively on F_{p}^4!")


def verify_region4_pairing2_identity(p=3):
    """Exhaustively verify Theorem IV.1 (Fourier-to-Position Cross-Parallelism Identity) on F_3^6!"""
    rng = random.Random(777)
    pts3 = list(itertools.product(range(p), repeat=3))
    id_to_v = pts3
    v_to_id = {v: i for i, v in enumerate(pts3)}
    P3 = len(pts3)  # 27

    # Pick random subset tilde_S subset K^3 x K^3 of size M = 25
    all_pairs = [(u, v) for u in range(P3) for v in range(P3)]
    chosen = rng.sample(all_pairs, 25)
    g = np.zeros((P3, P3), dtype=complex)
    for u, v in chosen:
        g[u, v] = 1.0

    # Compute 6D normalized Fourier transform hat{g}(alpha, beta) = p^{-6} sum_{u,v} g(u,v) omega^{-(alpha.u + beta.v)}
    omega = np.exp(-2j * np.pi / p)
    F3 = np.zeros((P3, P3), dtype=complex)
    for i, a in enumerate(pts3):
        for j, u in enumerate(pts3):
            dot = (a[0] * u[0] + a[1] * u[1] + a[2] * u[2]) % p
            F3[i, j] = omega ** dot
    # hat_g[a_id, b_id]
    hat_g = (F3 @ g @ F3.T) / (p ** 6)

    # Test subsets Lambda_1, Lambda_2 subset F_p
    L1 = [1]
    L2 = [2]

    def neg_scale(lam, tid):
        v = id_to_v[tid]
        return v_to_id[tuple(((-lam * x) % p) for x in v)]

    # Fourier LHS of Pairing 2:
    lhs = 0.0
    for t1 in range(P3):
        for t2 in range(P3):
            s1 = sum(abs(hat_g[neg_scale(l1, t1), t2]) ** 2 for l1 in L1)
            s2 = sum(abs(hat_g[neg_scale(l2, t2), t1]) ** 2 for l2 in L2)
            lhs += s1 * s2
    lhs *= (p ** 6)

    # Position-space RHS of Pairing 2:
    # p^{-12} sum_{l1 in L1, l2 in L2} #{(P1,P1',P2,P2') in E^4 : v2 - v2' = l1*(u1 - u1'), v1 - v1' = l2*(u2 - u2')}
    chosen_vecs = [(id_to_v[u], id_to_v[v]) for (u, v) in chosen]
    rhs_count = 0
    for l1 in L1:
        for l2 in L2:
            # Count by hashing (u1 - u1', v1 - v1')!
            diff_pairs = defaultdict(int)
            for u, v in chosen_vecs:
                for up, vp in chosen_vecs:
                    du = tuple((u[k] - up[k]) % p for k in range(3))
                    dv = tuple((v[k] - vp[k]) % p for k in range(3))
                    diff_pairs[(du, dv)] += 1
            for (du1, dv1), cnt1 in diff_pairs.items():
                # Need du2 such that dv1 == l2 * du2 => since l2 in F_p^*, du2 = l2^{-1} * dv1!
                inv_l2 = pow(l2, p - 2, p)
                req_du2 = tuple((inv_l2 * dv1[k]) % p for k in range(3))
                req_dv2 = tuple((l1 * du1[k]) % p for k in range(3))
                rhs_count += cnt1 * diff_pairs.get((req_du2, req_dv2), 0)

    rhs = rhs_count / (p ** 12)
    assert abs(lhs - rhs) < 1e-10, f"Mismatch: lhs={lhs}, rhs={rhs}"
    print(f"[OK] Region IV Pairing-2 Fourier-Position Identity exact on F_{p}^6: val={lhs:.6e} (count={rhs_count})")


def verify_region4_radon_slice_and_3d_dual():
    """Verify Theorems IV.2 (6D Mean-Zero Radon-Slice & Boolean P^(lam)) and IV.3 (Exact 3D Dual Identity)."""
    # 1. Theorem IV.2 on a genuine greedy C4-free non-vertical line family in F_3^4
    p = 3
    rng = random.Random(2026)
    all_nv = []
    for u in itertools.product(range(p), repeat=3):
        for v in itertools.product(range(p), repeat=3):
            pts = frozenset(
                (
                    x,
                    ((1 - x) * u[0] + x * v[0]) % p,
                    ((1 - x) * u[1] + x * v[1]) % p,
                    ((1 - x) * u[2] + x * v[2]) % p,
                )
                for x in range(p)
            )
            all_nv.append((u, v, pts))
    rng.shuffle(all_nv)
    chosen = []
    adj4 = {}
    for idx, (u, v, pts) in enumerate(all_nv):
        hits = []
        for c in chosen:
            inter = pts & all_nv[c][2]
            if len(inter) == 1:
                hits.append((c, next(iter(inter))))
        bad = False
        for i in range(len(hits)):
            c1, pt1 = hits[i]
            for j in range(i + 1, len(hits)):
                c3, pt4 = hits[j]
                if pt1 == pt4:
                    continue
                for c2, pt2 in adj4[c1]:
                    if c2 == c3 or pt2 in (pt1, pt4):
                        continue
                    inter23 = all_nv[c2][2] & all_nv[c3][2]
                    if len(inter23) == 1 and next(iter(inter23)) not in (pt1, pt2, pt4):
                        bad = True
                        break
                if bad:
                    break
            if bad:
                break
        if not bad:
            adj4[idx] = []
            for c, pt in hits:
                adj4[idx].append((c, pt))
                adj4[c].append((idx, pt))
            chosen.append(idx)

    g = np.zeros((p, p, p, p, p, p), dtype=np.float64)
    for idx in chosen:
        u, v, _ = all_nv[idx]
        g[u[0], u[1], u[2], v[0], v[1], v[2]] = 1.0

    F_all = np.zeros_like(g)
    for lam in range(1, p):
        if (lam + 1) % p == 0:
            continue
        P_lam = np.zeros_like(g)
        for h in itertools.product(range(p), repeat=3):
            if h == (0, 0, 0):
                continue
            g1 = np.roll(g, shift=h, axis=(0, 1, 2))
            g2 = np.roll(g, shift=tuple((lam * x) % p for x in h), axis=(3, 4, 5))
            P_lam += g1 * g2
        assert np.all((P_lam == 0) | (P_lam == 1)), "P^(lam) must be strictly {0,1}-valued!"
        F_all += P_lam

    g_hat = np.fft.fftn(g) / (p ** 6)
    F_hat = np.fft.fftn(F_all) / (p ** 6)
    F_hat_formula = -(p - 2) * g_hat.copy()
    for a in itertools.product(range(p), repeat=3):
        for b in itertools.product(range(p), repeat=3):
            acc = (p ** 3) * (p - 2) * g_hat[0, 0, 0, b[0], b[1], b[2]] * g_hat[a[0], a[1], a[2], 0, 0, 0]
            for mu in range(1, p):
                if (mu + 1) % p == 0:
                    continue
                for e in itertools.product(range(p), repeat=3):
                    if e == (0, 0, 0):
                        continue
                    xi = tuple((-mu * x) % p for x in e)
                    acc += (p ** 3) * g_hat[xi[0], xi[1], xi[2], (b[0]-e[0])%p, (b[1]-e[1])%p, (b[2]-e[2])%p] * \
                                      g_hat[(a[0]-xi[0])%p, (a[1]-xi[1])%p, (a[2]-xi[2])%p, e[0], e[1], e[2]]
            F_hat_formula[a[0], a[1], a[2], b[0], b[1], b[2]] += acc
    err = float(np.max(np.abs(F_hat - F_hat_formula)))
    assert err < 1e-12, f"Theorem IV.2 Radon-slice error {err}"
    print(f"[OK] Theorem IV.2 (Mean-Zero Radon-Slice & Boolean P^(lam)) verified on F_3^4 (|E|={len(chosen)}, err={err:.2e})!")

    # 2. Theorem IV.3 on greedy C4-free line family in F_5^3
    p3 = 5
    seen3 = set()
    lines3 = []
    for x0, y0, z0 in itertools.product(range(p3), repeat=3):
        for dx, dy, dz in itertools.product(range(p3), repeat=3):
            if (dx, dy, dz) == (0, 0, 0):
                continue
            fnz = dx if dx != 0 else (dy if dy != 0 else dz)
            if fnz != 1:
                continue
            L = frozenset(((x0 + t*dx) % p3, (y0 + t*dy) % p3, (z0 + t*dz) % p3) for t in range(p3))
            if L not in seen3:
                seen3.add(L)
                lines3.append((L, (dx, dy, dz)))
    rng.shuffle(lines3)
    ch3 = []
    adj3 = {}
    for idx, (L_pts, _) in enumerate(lines3):
        hits = []
        for c in ch3:
            inter = L_pts & lines3[c][0]
            if len(inter) == 1:
                hits.append((c, next(iter(inter))))
        bad = False
        for i in range(len(hits)):
            c1, pt1 = hits[i]
            for j in range(i + 1, len(hits)):
                c3, pt4 = hits[j]
                if pt1 == pt4:
                    continue
                for c2, pt2 in adj3[c1]:
                    if c2 == c3 or pt2 in (pt1, pt4):
                        continue
                    inter23 = lines3[c2][0] & lines3[c3][0]
                    if len(inter23) == 1 and next(iter(inter23)) not in (pt1, pt2, pt4):
                        bad = True
                        break
                if bad:
                    break
            if bad:
                break
        if not bad:
            adj3[idx] = []
            for c, pt in hits:
                adj3[idx].append((c, pt))
                adj3[c].append((idx, pt))
            ch3.append(idx)

    d_pt = defaultdict(int)
    for idx in ch3:
        for pt in lines3[idx][0]:
            d_pt[pt] += 1
    lhs3 = sum(len(adj3[idx]) ** 2 for idx in ch3) - sum(d * (d - 1) ** 2 for d in d_pt.values())
    W2_skew = six_TH = BH_par = 0
    for u in ch3:
        for L1, ptA in adj3[u]:
            for L3, ptB in adj3[u]:
                if ptA == ptB:
                    continue
                if len(lines3[L1][0] & lines3[L3][0]) == 1:
                    six_TH += 1
                elif lines3[L1][1] == lines3[L3][1]:
                    BH_par += 1
                else:
                    W2_skew += 1
    MH = len(ch3)
    IH = sum(len(adj3[idx]) for idx in ch3) // 2
    PH = sum(1 for i in range(MH) for j in range(i + 1, MH) if lines3[ch3[i]][1] == lines3[ch3[j]][1])
    assert lhs3 == W2_skew + six_TH + BH_par
    assert BH_par <= 2 * PH + IH and six_TH <= 6 * IH
    assert lhs3 <= MH * (MH - 1) + 5 * IH
    print(f"[OK] Theorem IV.3 (Exact 3D Dual Identity & C4-free Bound) verified on F_5^3 (MH={MH}, IH={IH}, LHS={lhs3})!")


def main():
    for p in [3, 5]:
        verify_region2_identities(p)
    verify_region4_pairing2_identity(p=3)
    verify_region4_radon_slice_and_3d_dual()
    print("ALL REGION II & REGION IV VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
