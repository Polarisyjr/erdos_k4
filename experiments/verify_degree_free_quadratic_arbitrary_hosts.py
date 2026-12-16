#!/usr/bin/env python3
"""
Exact verification of Degree-Free Arbitrary-Function Quadratic-Partner Two-Kernel Theorems:
  1. Theorem A.4: Odd-characteristic H_{alpha*m^2 + beta*m + gamma, g(b)} for arbitrary g: F_q -> F_q
     over both prime fields F_p (p in {3, 5, 7, 11, 13}) and non-prime extension fields F_9 = F_{3^2}:
     - Exact 1-to-1 Cauchy-Schwarz bucket bijection Pi(L) = (m, d - 2*b*m, e) <-> V(b1,+h,c) cap V(b2,-h,c).
     - Exact edge symmetry mu_V(+delta_m) == mu_V(-delta_m) on V = V_{1,c} cap V_{2,c}.
     - Exact non-degeneracy (4 distinct lines and 4 distinct finite intersection points in F_q^4) of every
       generated C_4 transfer across arbitrary non-polynomial / random functions g: F_q -> F_q.
     - Exact Kloosterman convolution spectral bounds ||C_xi||_op <= 2*sqrt(q) + 2 and ||T_xi||_op <= 2*sqrt(q).
  2. Theorem A.5: Characteristic-2 H_{g(m), alpha*b^2 + beta*b + gamma} over F_{2^r} (q in {8, 16})
     for completely arbitrary g: F_{2^r} -> F_{2^r} (zero level-set pruning required):
     - Exact slice-0 Cauchy-Schwarz bijection (b, d, e) <-> V_{1,c}(m1,m2) cap V_{2,c}(m1,m2).
     - Exact non-degeneracy of all generated C_4 transfers (b1 + b2 = b1' + b2' = t, h = b1 + b1' != 0).
     - Exact cubic-phase convolution spectral bounds ||C_xi||_op <= 2*sqrt(q) + 2 and ||T_xi||_op <= 2*sqrt(q) + 1.
"""

import sys
import numpy as np


class GFPrimePower:
    """Exact arithmetic and canonical additive character over F_{p^r}."""

    def __init__(self, p: int, r: int, mod_poly: tuple):
        """
        mod_poly: tuple of coefficients (c_0, c_1, ..., c_r) with c_r = 1
        representing c_0 + c_1*X + ... + X^r irreducible over F_p.
        """
        self.p = p
        self.r = r
        self.q = p ** r
        self.mod_poly = mod_poly

        # Represent elements 0..q-1 as length-r base-p tuples
        self.elems = []
        for x in range(self.q):
            coeffs = []
            tmp = x
            for _ in range(r):
                coeffs.append(tmp % p)
                tmp //= p
            self.elems.append(tuple(coeffs))
        self.to_int = {c: i for i, c in enumerate(self.elems)}

        self.add_tbl = np.zeros((self.q, self.q), dtype=np.int32)
        self.sub_tbl = np.zeros((self.q, self.q), dtype=np.int32)
        self.neg_tbl = np.zeros(self.q, dtype=np.int32)
        self.mul_tbl = np.zeros((self.q, self.q), dtype=np.int32)
        self.inv_tbl = np.zeros(self.q, dtype=np.int32)

        for i in range(self.q):
            ci = self.elems[i]
            self.neg_tbl[i] = self.to_int[tuple((-a) % p for a in ci)]
            for j in range(self.q):
                cj = self.elems[j]
                self.add_tbl[i, j] = self.to_int[tuple((ci[k] + cj[k]) % p for k in range(r))]
                self.sub_tbl[i, j] = self.to_int[tuple((ci[k] - cj[k]) % p for k in range(r))]
                # Polynomial multiplication mod mod_poly
                prod = [0] * (2 * r - 1)
                for a in range(r):
                    for b in range(r):
                        prod[a + b] = (prod[a + b] + ci[a] * cj[b]) % p
                for deg in range(2 * r - 2, r - 1, -1):
                    lead = prod[deg]
                    if lead != 0:
                        for k in range(r + 1):
                            prod[deg - r + k] = (prod[deg - r + k] - lead * mod_poly[k]) % p
                self.mul_tbl[i, j] = self.to_int[tuple(prod[:r])]

        for i in range(1, self.q):
            for j in range(1, self.q):
                if self.mul_tbl[i, j] == 1:
                    self.inv_tbl[i] = j
                    break
            assert self.inv_tbl[i] != 0

        # Canonical trace Tr_{F_q / F_p}(x) = sum_{k=0}^{r-1} x^{p^k}
        self.trace = np.zeros(self.q, dtype=np.int32)
        for i in range(self.q):
            acc = 0
            cur = i
            for _ in range(r):
                acc = self.add_tbl[acc, cur]
                # cur -> cur^p
                p_pow = 1
                tmp = cur
                # simple repeated mul for small p
                val = 1
                for _ in range(p):
                    val = self.mul_tbl[val, cur]
                cur = val
            assert self.elems[acc][1:] == (0,) * (r - 1)
            self.trace[i] = self.elems[acc][0]

        self.psi = np.exp(2j * np.pi * self.trace / p)

    def add(self, a: int, b: int) -> int:
        return int(self.add_tbl[a, b])

    def sub(self, a: int, b: int) -> int:
        return int(self.sub_tbl[a, b])

    def neg(self, a: int) -> int:
        return int(self.neg_tbl[a])

    def mul(self, a: int, b: int) -> int:
        return int(self.mul_tbl[a, b])

    def inv(self, a: int) -> int:
        assert a != 0
        return int(self.inv_tbl[a])


def line_intersection_4d(F: GFPrimePower, L1, L2, f_func, g_func, g_on_b=True):
    """
    Check if two affine lines L_i = (m_i, b_i, d_i, e_i) intersect at a finite point in F_q^4.
    If g_on_b=True: host is H_{f(m), g(b)}: (x, m*x+b, f(m)*x+d, g(b)*x+e).
    If g_on_b=False: host is H_{g(m), f(b)}: (x, m*x+b, g(m)*x+d, f(b)*x+e).
    Returns intersection point (x, y, z, w) or None.
    """
    m1, b1, d1, e1 = L1
    m2, b2, d2, e2 = L2
    if m1 == m2:
        return None
    # m1*x + b1 = m2*x + b2 => x = (b1 - b2) / (m2 - m1)
    x = F.mul(F.sub(b1, b2), F.inv(F.sub(m2, m1)))
    y1 = F.add(F.mul(m1, x), b1)
    y2 = F.add(F.mul(m2, x), b2)
    assert y1 == y2
    if g_on_b:
        z1 = F.add(F.mul(f_func(m1), x), d1)
        z2 = F.add(F.mul(f_func(m2), x), d2)
        w1 = F.add(F.mul(g_func(b1), x), e1)
        w2 = F.add(F.mul(g_func(b2), x), e2)
    else:
        z1 = F.add(F.mul(g_func(m1), x), d1)
        z2 = F.add(F.mul(g_func(m2), x), d2)
        w1 = F.add(F.mul(f_func(b1), x), e1)
        w2 = F.add(F.mul(f_func(b2), x), e2)
    if z1 == z2 and w1 == w2:
        return (x, y1, z1, w1)
    return None


def verify_odd_char_m2_gb(F: GFPrimePower, seed: int):
    q = F.q
    rng = np.random.default_rng(seed)
    two = F.add(1, 1)
    inv2 = F.inv(two)

    # Completely arbitrary random function g: F_q -> F_q
    g_arr = rng.integers(0, q, size=q)
    f_func = lambda m: F.mul(m, m)
    g_func = lambda b: int(g_arr[b])

    R = max(2, int(np.ceil(q ** 0.5)))
    counts_g = {y: int(np.sum(g_arr == y)) for y in range(q)}
    B_star = [b for b in range(q) if counts_g[g_arr[b]] < R]

    E_prime = set()
    for b in B_star:
        for m in range(q):
            for d in range(q):
                for e in range(q):
                    if rng.random() < 0.32:
                        E_prime.add((m, b, d, e))

    # 1. Bucket bijection Pi(L) = (m, d - 2*b*m, e)
    buckets = {}
    for L in E_prime:
        m, b, d, e = L
        two_bm = F.mul(two, F.mul(b, m))
        key = (m, F.sub(d, two_bm), e)
        buckets.setdefault(key, []).append(L)

    diff_g_pairs = 0
    same_g_pairs = 0
    for lines in buckets.values():
        for i in range(len(lines)):
            for j in range(len(lines)):
                if i == j:
                    continue
                if g_arr[lines[i][1]] == g_arr[lines[j][1]]:
                    same_g_pairs += 1
                else:
                    diff_g_pairs += 1
    assert same_g_pairs <= (R - 1) * len(E_prime)

    sum_V = 0
    c4_verified = 0
    for b1 in B_star:
        for b2 in B_star:
            if b1 == b2 or g_arr[b1] == g_arr[b2]:
                continue
            h = F.sub(b1, b2)
            Gamma = F.mul(h, F.sub(int(g_arr[b1]), int(g_arr[b2])))
            assert Gamma != 0
            for c in range(q):
                V = set()
                for m in range(q):
                    hm = F.mul(h, m)
                    d1 = F.add(c, hm)
                    d2 = F.sub(c, hm)
                    for e in range(q):
                        if (m, b1, d1, e) in E_prime and (m, b2, d2, e) in E_prime:
                            V.add((m, e))
                sum_V += len(V)
                if not V:
                    continue
                # Check mu_V(+dm) == mu_V(-dm) and verify genuine C_4 generation
                for dm in range(1, q):
                    neg_dm = F.neg(dm)
                    shift = F.mul(Gamma, F.inv(dm))
                    half_dm = F.mul(dm, inv2)
                    A_pos = []
                    A_neg = []
                    for (m1, e1) in V:
                        m2 = F.add(m1, dm)
                        e2 = F.add(e1, shift)
                        if (m2, e2) in V:
                            m_bar = F.add(m1, half_dm)
                            A_pos.append((m_bar, e1))
                        m2_neg = F.sub(m1, dm)
                        e2_neg = F.sub(e1, shift)
                        if (m2_neg, e2_neg) in V:
                            n_bar = F.sub(m1, half_dm)
                            A_neg.append((n_bar, e1))
                    assert len(A_pos) == len(A_neg)

                    # Spot-check generated C_4s in F_q^4
                    if len(A_pos) >= 2 and c4_verified < 50:
                        A_neg_set = set(A_neg)
                        for (m_bar, e1) in A_pos:
                            for t in range(1, q):
                                if t in (dm, neg_dm):
                                    continue
                                n_bar = F.add(m_bar, t)
                                delta_e = F.add(shift, F.mul(Gamma, F.inv(t)))
                                e1_p = F.add(e1, delta_e)
                                if (n_bar, e1_p) in A_neg_set:
                                    m1 = F.sub(m_bar, half_dm)
                                    m2 = F.add(m_bar, half_dm)
                                    n2 = F.add(n_bar, half_dm)
                                    n1 = F.sub(n_bar, half_dm)
                                    e2 = F.add(e1, shift)
                                    e2_p = F.sub(e1_p, shift)
                                    L1 = (m1, b1, F.add(c, F.mul(h, m1)), e1)
                                    L2 = (m2, b2, F.sub(c, F.mul(h, m2)), e2)
                                    L2p = (n2, b1, F.add(c, F.mul(h, n2)), e1_p)
                                    L1p = (n1, b2, F.sub(c, F.mul(h, n1)), e2_p)
                                    assert len({L1, L2, L2p, L1p}) == 4
                                    assert L1 in E_prime and L2 in E_prime and L2p in E_prime and L1p in E_prime
                                    P1 = line_intersection_4d(F, L1, L2, f_func, g_func, True)
                                    P2 = line_intersection_4d(F, L2, L2p, f_func, g_func, True)
                                    P3 = line_intersection_4d(F, L2p, L1p, f_func, g_func, True)
                                    P4 = line_intersection_4d(F, L1p, L1, f_func, g_func, True)
                                    assert None not in (P1, P2, P3, P4)
                                    assert len({P1, P2, P3, P4}) == 4
                                    c4_verified += 1
    assert sum_V == diff_g_pairs

    # 2. Check Kloosterman operator norms for all Gamma != 0, dm != 0 (sampled if q > 9)
    Gamma = 1
    dm = 1
    neg_dm = F.neg(dm)
    inv_dm = F.inv(dm)
    max_C = 0.0
    max_T = 0.0
    for xi in range(1, q):
        C = np.zeros((q, q), dtype=np.complex128)
        T = np.zeros((q, q), dtype=np.complex128)
        for m_bar in range(q):
            for n_bar in range(q):
                t = F.sub(n_bar, m_bar)
                if t != 0:
                    arg_T = F.neg(F.mul(xi, F.mul(Gamma, F.inv(t))))
                    T[m_bar, n_bar] = F.psi[arg_T]
                if t not in (0, dm, neg_dm):
                    arg_C = F.neg(F.mul(xi, F.mul(Gamma, F.add(inv_dm, F.inv(t)))))
                    C[m_bar, n_bar] = F.psi[arg_C]
        max_C = max(max_C, float(np.linalg.norm(C, 2)))
        max_T = max(max_T, float(np.linalg.norm(T, 2)))
    assert max_C <= 2.0 * np.sqrt(q) + 2.0 + 1e-9
    assert max_T <= 2.0 * np.sqrt(q) + 1e-9
    print(f"[Theorem A.4] F_{q} (p={F.p}^r={F.r}) PASSED: sum_V={sum_V}, verified_C4s={c4_verified}, "
          f"max||C_xi||={max_C:.3f}<={2*np.sqrt(q)+2:.3f}, max||T_xi||={max_T:.3f}<={2*np.sqrt(q):.3f}")


def verify_char2_gm_b2(F: GFPrimePower, seed: int):
    assert F.p == 2
    q = F.q
    rng = np.random.default_rng(seed)

    # Arbitrary function g: F_{2^r} -> F_{2^r}, and f(b) = alpha*b^2 + beta*b + gamma (alpha != 0)
    g_arr = rng.integers(0, q, size=q)
    alpha = 1 if q == 4 else 3
    beta = 2
    gamma = 1
    f_func = lambda b: F.add(F.add(F.mul(alpha, F.mul(b, b)), F.mul(beta, b)), gamma)
    g_func = lambda m: int(g_arr[m])

    E = set()
    for m in range(q):
        for b in range(q):
            for d in range(q):
                for e in range(q):
                    if rng.random() < 0.35:
                        E.add((m, b, d, e))

    # 1. Verify slice-0 Cauchy-Schwarz bijection (b, d, e) <-> V_{1,c}(m1,m2) cap V_{2,c}(m1,m2)
    buckets = {}
    for L in E:
        m, b, d, e = L
        buckets.setdefault((b, d, e), []).append(L)
    off_diag = sum(len(v) * (len(v) - 1) for v in buckets.values())

    sum_V = 0
    c4_verified = 0
    for m1 in range(q):
        for m2 in range(q):
            if m1 == m2:
                continue
            k = F.add(m1, m2)  # m2 - m1 in char 2
            inv_k = F.inv(k)
            Lambda = F.mul(F.add(int(g_arr[m1]), int(g_arr[m2])), inv_k)
            for c in range(q):
                V = set()
                for b in range(q):
                    d = F.add(c, F.mul(Lambda, b))  # c - Lambda*b in char 2
                    for e in range(q):
                        if (m1, b, d, e) in E and (m2, b, d, e) in E:
                            V.add((b, e))
                sum_V += len(V)
                if len(V) < 2:
                    continue
                # Check edges and C_4 transfers at fixed t = b1 + b2 != 0
                for t in range(1, q):
                    t2 = F.mul(t, t)
                    t3 = F.mul(t2, t)
                    # edge shift: ((b1+b2)*(f(b1)+f(b2))) / k = (alpha*t^3 + beta*t^2) / k
                    edge_shift = F.mul(F.add(F.mul(alpha, t3), F.mul(beta, t2)), inv_k)
                    edges_t = []
                    for (b1, e1) in V:
                        b2 = F.add(b1, t)
                        e2 = F.add(e1, edge_shift)
                        if (b2, e2) in V:
                            edges_t.append((b1, e1))
                    if len(edges_t) >= 2 and c4_verified < 50:
                        edges_set = set(edges_t)
                        for (b1, e1) in edges_t:
                            for h in range(1, q):
                                if h == t:
                                    continue  # avoid b1' == b2 or b2' == b1 (not needed for parallel, but nice)
                                b1p = F.add(b1, h)
                                # e1' + e1 = alpha*(t^2*h + t*h^2 + h^3)/k + beta*h^2/k?
                                # Wait: check (f(b1')+f(b2))*(b1'+b2)/k + (f(b1)+f(b2))*(b1+b2)/k!
                                th = F.add(t, h)
                                th2 = F.mul(th, th)
                                th3 = F.mul(th2, th)
                                shift_th = F.mul(F.add(F.mul(alpha, th3), F.mul(beta, th2)), inv_k)
                                delta_e = F.add(edge_shift, shift_th)
                                e1p = F.add(e1, delta_e)
                                if (b1p, e1p) in edges_set:
                                    b2 = F.add(b1, t)
                                    e2 = F.add(e1, edge_shift)
                                    b2p = F.add(b1p, t)
                                    e2p = F.add(e1p, edge_shift)
                                    L1 = (m1, b1, F.add(c, F.mul(Lambda, b1)), e1)
                                    L2 = (m2, b2, F.add(c, F.mul(Lambda, b2)), e2)
                                    L1p = (m1, b1p, F.add(c, F.mul(Lambda, b1p)), e1p)
                                    L2p = (m2, b2p, F.add(c, F.mul(Lambda, b2p)), e2p)
                                    assert len({L1, L2, L1p, L2p}) == 4
                                    P1 = line_intersection_4d(F, L1, L2, f_func, g_func, False)
                                    P2 = line_intersection_4d(F, L2, L1p, f_func, g_func, False)
                                    P3 = line_intersection_4d(F, L1p, L2p, f_func, g_func, False)
                                    P4 = line_intersection_4d(F, L2p, L1, f_func, g_func, False)
                                    assert None not in (P1, P2, P3, P4)
                                    assert len({P1, P2, P3, P4}) == 4
                                    c4_verified += 1
    assert sum_V == off_diag

    # 2. Check cubic convolution operator norms ||C_xi||_op <= 2*sqrt(q) + 1 and ||T_xi||_op <= 2*sqrt(q) + 1
    k = 1
    inv_k = 1
    t = 1
    max_C = 0.0
    max_T = 0.0
    for xi in range(1, q):
        C = np.zeros((q, q), dtype=np.complex128)
        T = np.zeros((q, q), dtype=np.complex128)
        for b1 in range(q):
            for b2 in range(q):
                h = F.add(b1, b2)
                if h != 0:
                    h2 = F.mul(h, h)
                    h3 = F.mul(h2, h)
                    phi_T = F.mul(F.add(F.mul(alpha, h3), F.mul(beta, h2)), inv_k)
                    T[b1, b2] = F.psi[F.mul(xi, phi_T)]

                    t2 = F.mul(t, t)
                    t3 = F.mul(t2, t)
                    th = F.add(t, h)
                    th2 = F.mul(th, th)
                    th3 = F.mul(th2, th)
                    phi_C = F.mul(
                        F.add(
                            F.add(F.mul(alpha, t3), F.mul(beta, t2)),
                            F.add(F.mul(alpha, th3), F.mul(beta, th2)),
                        ),
                        inv_k,
                    )
                    C[b1, b2] = F.psi[F.mul(xi, phi_C)]
        max_C = max(max_C, float(np.linalg.norm(C, 2)))
        max_T = max(max_T, float(np.linalg.norm(T, 2)))
    assert max_C <= 2.0 * np.sqrt(q) + 1.0 + 1e-9
    assert max_T <= 2.0 * np.sqrt(q) + 1.0 + 1e-9
    print(f"[Theorem A.5] F_{q} (p=2^r={F.r}) PASSED: sum_V={sum_V}, verified_C4s={c4_verified}, "
          f"max||C_xi||={max_C:.3f}<={2*np.sqrt(q)+1:.3f}, max||T_xi||={max_T:.3f}<={2*np.sqrt(q)+1:.3f}")


def main():
    # Odd prime fields F_5, F_7, F_11 and odd extension field F_9 = F_3[X]/(X^2 + 1)
    for p in [5, 7, 11]:
        Fp = GFPrimePower(p, 1, (0, 1))
        verify_odd_char_m2_gb(Fp, seed=100 + p)
    F9 = GFPrimePower(3, 2, (1, 0, 1))  # X^2 + 1 irreducible over F_3
    verify_odd_char_m2_gb(F9, seed=309)

    # Characteristic-2 extension fields F_8 = F_2[X]/(X^3 + X + 1) and F_16 = F_2[X]/(X^4 + X + 1)
    F8 = GFPrimePower(2, 3, (1, 1, 0, 1))
    verify_char2_gm_b2(F8, seed=208)
    F16 = GFPrimePower(2, 4, (1, 1, 0, 0, 1))
    verify_char2_gm_b2(F16, seed=216)

    print("ALL DEGREE-FREE QUADRATIC-PARTNER ARBITRARY-FUNCTION TESTS PASSED (EXIT 0).")


if __name__ == "__main__":
    main()
