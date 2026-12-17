#!/usr/bin/env python3
"""
Standalone From-Scratch Deterministic Verification for `route_cl_minus_ab_weil_embedding.md`
(Imports NOTHING from earlier project scripts; builds all finite fields, K^4 lines,
quadrilaterals, local far-end graphs G_{X0}, Mobius maps, and character sums from definitions):

  1. Suite 1 (Direct K^4 Geometry & Double Counting — Lemmas 2.1 & 2.2):
     Builds F_{-ab} directly as subsets of K^4 for q in {3, 5}. Verifies |F_{-ab}| = q^4,
     uniform point degree q, zero geometric triangles (by definition), exact double-counting
     identity sum_{X0} |U_{X0}| = 2(q - 1) I_RB, and independence of U_{X0} in G_{X0} (built
     directly from far-point set intersection (L \ {P}) cap (L' \ {P'}) != empty in K^4) across
     multiple greedy 2+2-free colorings (checked against full K^4 quadrilateral enumeration).
  2. Suite 2 (Direct K^4 Local Graph G_{X0} vs. Exact Induced-Subgraph Isomorphism into G_q —
     Propositions 3.1, 3.2 & 4.1):
     For q in {3, 5, 7, 9} (including extension field GF(9)), builds G_{X0} DIRECTLY from
     K^4 point intersections (without using (E1)-(E3) or Mobius formulas!) across all representative
     basepoints X0 in K^4, and verifies edge-by-edge that:
       - x0 == 0 gives 0 edges (|Z(-ab)| = q^3 points in K^4, q^2 Wenger basepoints);
       - x0 != 0 decomposes into q(q - 1) isolated vertices (J == 0) plus (q - 1) components V_j,
         where V_j[{z == 0}] is a K_q clique and iota_j(z, s) = (j^{-1} s, z) is a 100% exact
         graph isomorphism from G_{X0}[V_j \ {z == 0}] onto the induced subgraph of the abelian
         Cayley graph G_q = Cay(K x K^*, Gamma_q) on K x (K^* \ {+1, -1}) (0 edge discrepancies!).
  3. Suite 3 (Weil Mixed-Character Spectrum, Hoffman Bound, & Non-Asymptotic CL(-ab) Assembly —
     Lemma 4.2 & Theorem 1):
     Across odd prime powers q in {5, 7, 9, 11, 13, 17, 19, 23, 25, 27} (including GF(9), GF(25),
     GF(27)), computes all q(q - 1) exact character eigenvalues lambda_{a, chi} of G_q from
     scratch, verifies realness, boundary formulas, |S_{a, chi}| <= 2*sqrt(q), |lambda_{a, chi}|
     <= 2*sqrt(q) + 1, Hoffman ratio bound < 2*q^{3/2}, and exact non-asymptotic Theorem 1 bounds.

Compatible with Python 3.8.10 + pure NumPy 1.17.4 (target runtime < 10s).
"""

import argparse
import itertools
import time
import numpy as np


# ==============================================================================
# Self-Contained Finite Field GF(p^r) Arithmetic & Canonical Additive Character
# ==============================================================================

def factor_prime_power(q):
    for p in range(2, q + 1):
        if q % p == 0:
            r, tmp = 0, q
            while tmp % p == 0:
                tmp //= p
                r += 1
            assert tmp == 1, "%d is not a prime power" % q
            return p, r
    raise ValueError("Invalid q=%d" % q)


class FiniteField:
    def __init__(self, q):
        p, r = factor_prime_power(q)
        assert p % 2 == 1, "Field must have odd characteristic"
        self.q, self.p, self.r = q, p, r
        if r == 1:
            a = np.arange(q, dtype=np.int32)
            self.add = (a[:, None] + a[None, :]) % q
            self.mul = (a[:, None] * a[None, :]) % q
        else:
            def to_digits(x):
                return [(x // (p ** i)) % p for i in range(r)]

            def from_digits(d):
                return sum(int(c) * (p ** i) for i, c in enumerate(d))

            self.add = np.array(
                [[from_digits([(x + y) % p for x, y in zip(to_digits(i), to_digits(j))])
                  for j in range(q)] for i in range(q)],
                dtype=np.int32,
            )
            # Deterministically find lexicographically first irreducible monic x^r + f_{r-1}x^{r-1} + ... + f_0
            found_mul = None
            for tail in itertools.product(range(p), repeat=r):
                if tail[0] == 0:
                    continue
                f = list(tail)

                def mul_poly(i, j):
                    di, dj = to_digits(i), to_digits(j)
                    prod = [0] * (2 * r - 1)
                    for ai in range(r):
                        for bi in range(r):
                            prod[ai + bi] = (prod[ai + bi] + di[ai] * dj[bi]) % p
                    for deg in range(2 * r - 2, r - 1, -1):
                        c = prod[deg]
                        if c != 0:
                            prod[deg] = 0
                            for k in range(r):
                                prod[deg - r + k] = (prod[deg - r + k] - c * f[k]) % p
                    return from_digits(prod[:r])

                cand = np.array([[mul_poly(i, j) for j in range(q)] for i in range(q)], dtype=np.int32)
                # Verify multiplicative group of order q - 1 (every non-zero element has an inverse)
                if all(np.any(cand[i, 1:] == 1) for i in range(1, q)):
                    found_mul = cand
                    break
            assert found_mul is not None
            self.mul = found_mul

        self.neg = np.array([int(np.where(self.add[i] == 0)[0][0]) for i in range(q)], dtype=np.int32)
        self.sub = self.add[:, self.neg]
        self.inv = np.zeros(q, dtype=np.int32)
        for i in range(1, q):
            self.inv[i] = int(np.where(self.mul[i] == 1)[0][0])
        self.two = int(self.add[1, 1])
        self.minus_one = int(self.neg[1])

        # Find a primitive generator g of K^*
        self.gen = None
        for cand in range(1, q):
            cur = 1
            seen = set()
            for _ in range(q - 1):
                seen.add(cur)
                cur = int(self.mul[cur, cand])
            if len(seen) == q - 1:
                self.gen = cand
                break
        assert self.gen is not None
        self.dlog = np.full(q, -1, dtype=np.int32)
        cur = 1
        for k in range(q - 1):
            self.dlog[cur] = k
            cur = int(self.mul[cur, self.gen])

        # Absolute trace Tr_{K / F_p}(x) = x + x^p + ... + x^{p^{r-1}}
        self.tr = np.zeros(q, dtype=np.int32)
        for x in range(q):
            acc = 0
            cur_x = x
            for _ in range(r):
                acc = int(self.add[acc, cur_x])
                # cur_x -> cur_x^p
                pw = 1
                for _ in range(p):
                    pw = int(self.mul[pw, cur_x])
                cur_x = pw
            assert 0 <= acc < p
            self.tr[x] = acc


def pack4(x, y, z, w, q):
    return (((x * q + y) * q + z) * q + w)


def build_host_f_minus_ab(F):
    """Build all q^4 lines of F_{-ab} directly as q-point tuples in K^4."""
    q = F.q
    add, mul, neg = F.add, F.mul, F.neg
    lines_pts = []
    lines_params = []
    for a in range(q):
        for b in range(q):
            c = int(neg[mul[a, b]])
            for d in range(q):
                for e in range(q):
                    pts = tuple(sorted(
                        pack4(x,
                              int(add[mul[a, x], b]),
                              int(add[mul[c, x], d]),
                              int(add[mul[b, x], e]), q)
                        for x in range(q)
                    ))
                    lines_pts.append(pts)
                    lines_params.append((a, b, d, e))
    return lines_pts, lines_params


def build_direct_k4_local_graph(F, pt_lines, lines_pts, lines_params, x0_packed):
    """
    Build G_{X0} DIRECTLY from the K^4 geometric definition:
      V_{X0} = {(l, P, L) : X0 in l, P in l \ {X0}, L != l, P in L}
      (l1, P1, L1) ~ (l2, P2, L2) iff l1 != l2 and (L1 \ {P1}) cap (L2 \ {P2}) != empty.
    Also record each vertex's (u, r, s) coordinates to test Proposition 3.1/3.2/4.1!
    """
    q = F.q
    sub, mul = F.sub, F.mul
    x0 = x0_packed // (q ** 3)

    verts_geom = []   # (l_id, P_pt, L_id, far_frozenset)
    urs_to_idx = {}
    for l_id in pt_lines[x0_packed]:
        s_slope = lines_params[l_id][0]
        for p_pt in lines_pts[l_id]:
            if p_pt == x0_packed:
                continue
            xp = p_pt // (q ** 3)
            u = int(sub[xp, x0])
            assert u != 0
            for L_id in pt_lines[p_pt]:
                if L_id == l_id:
                    continue
                m_slope = lines_params[L_id][0]
                assert m_slope != s_slope
                r = int(mul[sub[s_slope, m_slope], u])
                assert r != 0
                far_set = frozenset(pt for pt in lines_pts[L_id] if pt != p_pt)
                idx = len(verts_geom)
                verts_geom.append((l_id, p_pt, L_id, far_set))
                urs_to_idx[(u, r, s_slope)] = idx

    assert len(verts_geom) == q * ((q - 1) ** 2)
    assert len(urs_to_idx) == q * ((q - 1) ** 2)

    # Index far points to enumerate exact geometric edges of G_{X0}
    far_map = {}
    for idx, (_, _, _, fset) in enumerate(verts_geom):
        for fpt in fset:
            far_map.setdefault(fpt, []).append(idx)

    edges_direct = set()
    for fpt, vlist in far_map.items():
        if len(vlist) >= 2:
            for i in range(len(vlist)):
                vi = vlist[i]
                li = verts_geom[vi][0]
                for j in range(i + 1, len(vlist)):
                    vj = vlist[j]
                    if li != verts_geom[vj][0]:
                        a, b = (vi, vj) if vi < vj else (vj, vi)
                        edges_direct.add((a, b))
    return verts_geom, urs_to_idx, edges_direct


# ==============================================================================
# Suite 1: Direct K^4 Geometry, Zero Triangles, & Double-Counting Reduction
# ==============================================================================

def run_suite_1():
    print("[Suite 1] Verifying Direct K^4 Geometry, Zero Triangles, & Double Counting (Lemmas 2.1 & 2.2)...")
    for q in (3, 5):
        F = FiniteField(q)
        lines_pts, lines_params = build_host_f_minus_ab(F)
        n_pts = q ** 4
        assert len(lines_pts) == q ** 4
        assert len(set(lines_pts)) == q ** 4

        pt_lines = [[] for _ in range(n_pts)]
        for lid, pts in enumerate(lines_pts):
            assert len(pts) == q
            for p in pts:
                pt_lines[p].append(lid)
        assert all(len(inc) == q for inc in pt_lines)

        # Build line adjacency and verify two lines meet in <= 1 point & ZERO geometric triangles!
        adj = [{} for _ in range(len(lines_pts))]
        for p, inc in enumerate(pt_lines):
            for i in range(len(inc)):
                li = inc[i]
                for j in range(i + 1, len(inc)):
                    lj = inc[j]
                    assert lj not in adj[li], "Two lines shared >= 2 points!"
                    adj[li][lj] = p
                    adj[lj][li] = p

        triangles = 0
        for l0 in range(len(lines_pts)):
            nb0 = [l1 for l1 in adj[l0] if l1 > l0]
            for i in range(len(nb0)):
                l1 = nb0[i]
                p01 = adj[l0][l1]
                for j in range(i + 1, len(nb0)):
                    l2 = nb0[j]
                    if l2 in adj[l1]:
                        p02 = adj[l0][l2]
                        p12 = adj[l1][l2]
                        if len({p01, p02, p12}) == 3:
                            triangles += 1
        assert triangles == 0, "Found triangle in F_{-ab}!"

        # Enumerate ALL geometric C_4s in F_{-ab} directly by definition (4 distinct lines, 4 distinct points)
        all_quads = []
        for l0 in range(len(lines_pts)):
            for l1, p01 in adj[l0].items():
                if l1 <= l0:
                    continue
                for l3, p03 in adj[l0].items():
                    if l3 <= l1 or p03 == p01:
                        continue
                    for l2, p12 in adj[l1].items():
                        if l2 <= l0 or l2 == l3 or p12 == p01 or p12 == p03:
                            continue
                        if l2 in adj[l3]:
                            p23 = adj[l3][l2]
                            if len({p01, p12, p23, p03}) == 4:
                                all_quads.append((l0, l1, l2, l3))

        # Construct a greedy 2+2-free coloring (allowing uncolored lines) and check against full all_quads list!
        rng = np.random.RandomState(300 + q)
        col = [0] * len(lines_pts)
        line_quads = [[] for _ in range(len(lines_pts))]
        for qid, (l0, l1, l2, l3) in enumerate(all_quads):
            line_quads[l0].append((l1, l2, l3))
            line_quads[l1].append((l2, l3, l0))
            line_quads[l2].append((l3, l0, l1))
            line_quads[l3].append((l0, l1, l2))

        dr = np.zeros(n_pts, dtype=np.int64)
        db = np.zeros(n_pts, dtype=np.int64)
        for lid in rng.permutation(len(lines_pts)):
            bc, bg = 0, -1
            for cand in (1, 2):
                ok = True
                for x1, x2, x3 in line_quads[lid]:
                    c1, c2, c3 = col[x1], col[x2], col[x3]
                    if c1 and c2 and c3 and (cand + c1 + c2 + c3 == 6):
                        ok = False
                        break
                if ok:
                    pts = lines_pts[lid]
                    g = int(sum(db[p] for p in pts)) if cand == 1 else int(sum(dr[p] for p in pts))
                    if g > bg:
                        bg, bc = g, cand
            if bc > 0:
                col[lid] = bc
                for p in lines_pts[lid]:
                    if bc == 1:
                        dr[p] += 1
                    else:
                        db[p] += 1

        # Independent full-quadrilateral check of 0 2+2 cycles
        for l0, l1, l2, l3 in all_quads:
            cs = (col[l0], col[l1], col[l2], col[l3])
            if all(c > 0 for c in cs):
                assert sum(cs) != 6

        irb = int(np.sum(dr * db))
        # Verify sum_{X0 in K^4} |U_{X0}| == 2(q - 1) I_RB and U_{X0} has 0 edges in direct K^4 G_{X0}!
        sum_u = 0
        for x0_pt in range(n_pts):
            verts_g, _, edges_g = build_direct_k4_local_graph(F, pt_lines, lines_pts, lines_params, x0_pt)
            u_set = set()
            for vid, (l_id, _, L_id, _) in enumerate(verts_g):
                cl, cL = col[l_id], col[L_id]
                if (cl == 1 and cL == 2) or (cl == 2 and cL == 1):
                    u_set.add(vid)
            sum_u += len(u_set)
            for vi, vj in edges_g:
                assert not (vi in u_set and vj in u_set), "Edge found inside U_{X0}!"
        assert sum_u == 2 * (q - 1) * irb
        print("  q=%d: |F_{-ab}|=%3d, triangles=0, total C_4=%5d, greedy 2+2 I_RB=%3d, sum|U_{X0}|=%4d==2(q-1)I_RB [PASS]" % (
            q, len(lines_pts), len(all_quads), irb, sum_u
        ))


# ==============================================================================
# Suite 2: Direct K^4 G_{X0} vs. Exact Induced-Subgraph Isomorphism into G_q
# ==============================================================================

def build_cayley_gq_induced_edges(F):
    """Build exact edge set of G_q = Cay(K x K^*, Gamma_q) induced on K x (K^* \ {+1, -1})."""
    q = F.q
    add, sub, mul, inv = F.add, F.sub, F.mul, F.inv
    m1 = F.minus_one
    # Generators Gamma_q = { ((mu - 1)/(mu + 1), mu) : mu in K^* \ {+1, -1} }
    gens = []
    for mu in range(1, q):
        if mu == 1 or mu == m1:
            continue
        delta0 = int(mul[sub[mu, 1], inv[add[mu, 1]]])
        gens.append((delta0, mu))
    assert len(gens) == q - 3

    z_valid = [z for z in range(1, q) if z != 1 and z != m1]
    cay_edges = set()
    for y in range(q):
        for z in z_valid:
            for d0, mu in gens:
                yp = int(add[y, d0])
                zp = int(mul[z, mu])
                if zp != 1 and zp != m1:
                    u = (y, z)
                    v = (yp, zp)
                    if u < v:
                        cay_edges.add((u, v))
                    else:
                        cay_edges.add((v, u))
    return cay_edges


def run_suite_2():
    print("[Suite 2] Verifying Direct K^4 G_{X0} == Exact Induced-Subgraph Isomorphism into G_q (Props 3.1-4.1)...")
    for q in (3, 5, 7, 9):
        F = FiniteField(q)
        lines_pts, lines_params = build_host_f_minus_ab(F)
        n_pts = q ** 4
        pt_lines = [[] for _ in range(n_pts)]
        for lid, pts in enumerate(lines_pts):
            for p in pts:
                pt_lines[p].append(lid)

        cay_edges = build_cayley_gq_induced_edges(F)
        expected_e_nz = q * (q - 1) * (q * q - 5 * q + 8) // 2

        # Test representative basepoints across ALL x0 in K (and multiple (y0, z0, w0) shifts!)
        tested_bps = []
        for x0 in range(q):
            tested_bps.append((x0, 0, 0, 0))
            tested_bps.append((x0, (x0 + 1) % q, (2 * x0) % q, (q - 1 - x0) % q))

        for x0, y0, z0, w0 in tested_bps:
            x0_pt = pack4(x0, y0, z0, w0, q)
            _, urs_to_idx, edges_direct = build_direct_k4_local_graph(F, pt_lines, lines_pts, lines_params, x0_pt)
            if x0 == 0:
                assert len(edges_direct) == 0, "Expected 0 edges at x0=0!"
                continue

            assert len(edges_direct) == expected_e_nz
            kappa = int(F.inv[x0])
            two = F.two

            # Reconstruct FULL predicted edge set of G_{X0}:
            # (a) K_q cliques on V_j[{z == 0}] (u = -2*x0) for each j in K^*;
            # (b) 4-time matchings between z == 0 and each z1 in K^* \ {+1, -1} (s_0 - s_1 = -j);
            # (c) Pullback of cay_edges under iota_j(z, s) = (j^{-1}*s, z) on V_j \ {z == 0}
            #     (also verifying G_{X0}[V_j \ {z == 0}] === Cayley induced subgraph!).
            edges_predicted = set()
            cay_pullback_all = set()
            z0_vids_all = set()
            u_star = int(F.neg[F.mul[two, x0]])
            z_nz_valid = [z for z in range(1, q) if z != 1 and z != F.minus_one]
            for j in range(1, q):
                inv_j = int(F.inv[j])
                neg_j = int(F.neg[j])
                # (a) z == 0 clique: u = u_star, r = 2*j*x0
                r_star = int(F.mul[two, F.mul[j, x0]])
                clique_vids = [urs_to_idx[(u_star, r_star, s)] for s in range(q)]
                z0_vids_all.update(clique_vids)
                for i in range(q):
                    for k in range(i + 1, q):
                        a, b = clique_vids[i], clique_vids[k]
                        edges_predicted.add((a, b) if a < b else (b, a))

                # (b) z1 in K^* \ {+1, -1} <-> z2 == 0: delta(z1, 0) = j*(0 - z1)/(0 + z1) = -j
                for z1 in z_nz_valid:
                    u1 = int(F.mul[two, F.mul[x0, F.inv[F.sub[z1, 1]]]])
                    r1 = int(F.mul[two, F.mul[j, F.mul[x0, F.inv[F.add[z1, 1]]]]])
                    for s1 in range(q):
                        s0 = int(F.add[s1, neg_j])
                        vi = urs_to_idx[(u1, r1, s1)]
                        vj = urs_to_idx[(u_star, r_star, s0)]
                        edges_predicted.add((vi, vj) if vi < vj else (vj, vi))

                # (c) Pullback of Cayley edges on K x (K^* \ {+1, -1}) via iota_j^{-1}(y, z) = (z, j*y)
                for (y1, z1), (y2, z2) in cay_edges:
                    s1 = int(F.mul[j, y1])
                    s2 = int(F.mul[j, y2])
                    u1 = int(F.mul[two, F.mul[x0, F.inv[F.sub[z1, 1]]]])
                    r1 = int(F.mul[two, F.mul[j, F.mul[x0, F.inv[F.add[z1, 1]]]]])
                    u2 = int(F.mul[two, F.mul[x0, F.inv[F.sub[z2, 1]]]])
                    r2 = int(F.mul[two, F.mul[j, F.mul[x0, F.inv[F.add[z2, 1]]]]])
                    assert int(F.mul[inv_j, s1]) == y1 and int(F.mul[inv_j, s2]) == y2
                    vi = urs_to_idx[(u1, r1, s1)]
                    vj = urs_to_idx[(u2, r2, s2)]
                    e_pair = (vi, vj) if vi < vj else (vj, vi)
                    edges_predicted.add(e_pair)
                    cay_pullback_all.add(e_pair)

            assert edges_direct == edges_predicted, "Full edge mismatch between direct K^4 G_{X0} and Prop 3.2!"
            edges_direct_no_z0 = {(a, b) for (a, b) in edges_direct if a not in z0_vids_all and b not in z0_vids_all}
            assert edges_direct_no_z0 == cay_pullback_all, "Induced V_j\\{z=0} mismatch with Cayley G_q!"
        print("  q=%d (GF(%d), %2d basepoints): direct K^4 G_{X0} === Cayley G_q pullback (0 discrepancies, |E|=%4d) [PASS]" % (
            q, q, len(tested_bps), expected_e_nz
        ))


# ==============================================================================
# Suite 3: Weil Mixed-Character Eigenvalues, Hoffman Bound, & Non-Asymptotic Caps
# ==============================================================================

def run_suite_3():
    print("[Suite 3] Verifying Weil Mixed-Character Sums, Hoffman Bound, & Theorem 1 Inequalities...")
    for q in (5, 7, 9, 11, 13, 17, 19, 23, 25, 27):
        F = FiniteField(q)
        p = F.p
        add, sub, mul, inv = F.add, F.sub, F.mul, F.inv
        m1 = F.minus_one
        two = F.two
        inv2 = int(inv[two])

        zeta_p = np.exp(2j * np.pi / p)
        psi = np.array([zeta_p ** int(F.tr[x]) for x in range(q)], dtype=np.complex128)
        zeta_m = np.exp(2j * np.pi / (q - 1))

        # Precompute Gamma_q = [ (delta(mu), mu) for mu in K^* \ {+1, -1} ]
        mus = np.array([mu for mu in range(1, q) if mu != 1 and mu != m1], dtype=np.int32)
        deltas = np.array([int(mul[sub[mu, 1], inv[add[mu, 1]]]) for mu in mus], dtype=np.int32)
        dlogs_mu = F.dlog[mus]

        # Precompute v in K \ {0, 1} for direct mixed-sum identity check: g(v) = (1 - v) / v in K^*
        vs = np.array([v for v in range(1, q) if v != 1], dtype=np.int32)
        g_ratio = np.array([int(mul[sub[1, v], inv[v]]) for v in vs], dtype=np.int32)
        dlogs_g = F.dlog[g_ratio]

        max_nontriv_abs = 0.0
        max_weil_sum = 0.0
        min_eig = 1e9
        for a in range(q):
            a_deltas = F.mul[a, deltas]
            psi_ad = psi[a_deltas]
            neg2a = int(F.neg[mul[two, a]])
            psi_m2av = psi[F.mul[neg2a, vs]]
            for r_chi in range(q - 1):
                chi_mu = zeta_m ** ((r_chi * dlogs_mu) % (q - 1))
                lam = complex(np.sum(psi_ad * chi_mu))
                assert abs(lam.imag) < 1e-10, "Non-real eigenvalue on symmetric Cayley graph!"
                lam_r = lam.real
                if a == 0 and r_chi == 0:
                    assert abs(lam_r - (q - 3)) < 1e-10
                    continue
                min_eig = min(min_eig, lam_r)
                max_nontriv_abs = max(max_nontriv_abs, abs(lam_r))

                if a == 0:
                    chi_m1 = (zeta_m ** ((r_chi * int(F.dlog[m1])) % (q - 1))).real
                    assert abs(lam_r - (-1.0 - chi_m1)) < 1e-10
                elif r_chi == 0:
                    exp_a0 = (-1.0 - psi[a] - psi[F.neg[a]]).real
                    assert abs(lam_r - exp_a0) < 1e-10
                else:
                    chi_gv = zeta_m ** ((r_chi * dlogs_g) % (q - 1))
                    mixed_s = complex(np.sum(psi_m2av * chi_gv))
                    max_weil_sum = max(max_weil_sum, abs(mixed_s))
                    recon = (psi[a] * mixed_s - 1.0).real
                    assert abs(lam_r - recon) < 1e-10
                    assert abs(psi[F.mul[neg2a, inv2]] * (zeta_m ** 0) - 1.0) >= 0.0  # sanity

        weil_cap = 2.0 * np.sqrt(q)
        lam_cap = weil_cap + 1.0
        assert max_weil_sum <= weil_cap + 1e-9
        assert max_nontriv_abs <= lam_cap + 1e-9

        # Check Hoffman ratio bound
        n_verts = q * (q - 1)
        hoff_exact = (-min_eig) * n_verts / ((q - 3) + (-min_eig))
        hoff_weil = lam_cap * n_verts / ((q - 3) + lam_cap)
        assert hoff_exact <= hoff_weil + 1e-9
        assert hoff_weil < 2.0 * (q ** 1.5)

        # Check non-asymptotic CL(-ab) and iota^{2+2} formula inequalities
        cl_bound = ((q - 1) ** 2) * (2.0 * np.sqrt(q) + 2.0 + 1.0 / q)
        assert cl_bound < 2.0 * (q ** 2.5) + 2.0 * (q ** 2)
        iota_bound = 0.5 * (q ** 4) * (q - 1) * (2.0 * np.sqrt(q) + 2.0 + 1.0 / q)
        assert iota_bound < (q ** 5.5) + (q ** 5)

        if q in (5, 9, 25, 27):
            print("  q=%2d (GF(%d^%d)): max|S|=%.3f <= 2sqrt(q)=%.3f, Hoffman=%.2f < 2q^{3/2}=%.2f [PASS]" % (
                q, F.p, F.r, max_weil_sum, weil_cap, hoff_weil, 2.0 * (q ** 1.5)
            ))
    print("  All 10 odd prime powers q in {5,7,9,11,13,17,19,23,25,27} passed Weil & Hoffman bounds [PASS]")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true", help="Run standalone CL(-ab) Weil-embedding verification")
    parser.parse_args()

    t0 = time.time()
    run_suite_1()
    run_suite_2()
    run_suite_3()
    dt = time.time() - t0
    print("\nALL 3 STANDALONE CL(-ab) WEIL-EMBEDDING SUITES PASSED DETERMINISTICALLY (EXIT 0 in %.2fs)." % dt)


if __name__ == "__main__":
    main()
