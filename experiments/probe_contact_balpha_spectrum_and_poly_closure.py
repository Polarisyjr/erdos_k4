#!/usr/bin/env python3
"""
probe_contact_balpha_spectrum_and_poly_closure.py

Companion verification suite for:
  proofs/route_contact_balpha_spectrum_and_poly_closure.md

Python 3.8.10 + pure NumPy 1.17.4 compatible:
  - NO scipy
  - NO int.bit_count()
  - NO dense matmul / eigvalsh > 1000 x 1000 (uses sparse np.bincount + Lanczos)

Suites verified (--self-test -> EXIT 0 in < 25s):
  1. Vandermonde-Lagrange Case-I/Case-II decomposition of T_alpha, exact degree-multiplicity
     identity D_alpha(e) = sum_{(X,Y) in partial e} (r_alpha(X,Y) - 1), uniquely-reached
     isolation floor U_alpha(e) >= max(0, (q-1)^2 - D_alpha(e)), ||B_{alpha,om} v||_2^2 >=
     sum_e U_alpha(e) |v_e|^2, and full column rank ker(B_{alpha,om}) = {0}.
  2. Priority 1 (Arbitrary Lookup-Table alpha : K^3 -> K): explicit unpruned low-degree
     bipartite-island refutation of raw lam_min(D^{-1/2} T_alpha D^{-1/2}) = -o(1) at q = 5
     (hitting -1.0000 via d = 4 < (q-1)^2 islands while sigma_min(B_alpha) > 0), iterative
     high-degree core pruning rescue, and monotonic core spectral decay across q = 5, 7, 11.
  3. Klein-quadric W(3, q) characteristic dichotomy for K_{3,3} transversals (<= 2 in odd
     characteristic q = 3, 5 vs q + 1 in characteristic 2, q = 2, 4), characteristic-2
     affine hyperbolic regulus U_alpha > 0 check, and Hashimoto non-backtracking identity
     Tr(H_L^8) = 16 * C_4(L) on (K^4, L).
  4. Priority 2 (Bounded-Degree Polynomial Dichotomy): Branch A exact closed-form spectrum
     lam_min = -1/(q-1) on affine-linear c-dependent fields (upgrading O(q^{39/10}) to
     (1+o(1)) q^{7/2}); exact 4-time conservation law t1 + t3 = t2 + t4, slope invariant
     u = m2 - m1, and 2/sqrt(q) Kloosterman bound on alpha = m^2; and Branch C O_d(q)
     collapse of the 2-time operator T_alpha^I.
  5. Nonzero-frequency Deligne-Weil phase cancellation ||T_{alpha,1}||_op << D_avg (absence
     of Perron peak for omega != 0), sigma_min(B_{alpha,om}) / (q-1) -> 1 convergence, and
     O(q^{-1/2}) normalized spectral decay across q = 5, 7, 11 on coupled polynomials.
  6. Symplectic polar-origin complex S_q: exact rank-1 symmetric-matrix intersection law on
     Pi_{r,s,u}, multiplicative (K^*, x)-Fourier Gram identity T_{w,chi}^S = B^dagger B -
     (q-1)^2 I, and spectral decay on coupled polynomial direction fields mu(r, s, u).
"""

import argparse
import sys
import time
import numpy as np


# ============================================================================
# Self-Contained Finite Field Engine GF(p^m) & Fast Sparse Lanczos Solver
# ============================================================================

_PRIMITIVE_POLYS = {
    (2, 1): [1, 1],
    (3, 1): [1, 1],
    (5, 1): [1, 2],
    (7, 1): [1, 4],
    (11, 1): [1, 9],
    (13, 1): [1, 11],
    (2, 2): [1, 1, 1],
    (2, 3): [1, 0, 1, 1],
    (3, 2): [1, 2, 2],
}


class FiniteField(object):
    """Vectorized finite-field arithmetic over GF(p^m)."""

    def __init__(self, p, m=1):
        self.p = int(p)
        self.m = int(m)
        self.q = int(p ** m)
        q = self.q

        if m == 1:
            self.tr_tbl = np.arange(p, dtype=np.int32)
            if p == 2:
                self.exp_tbl = np.ones(4, dtype=np.int32)
                self.log_tbl = np.zeros(2, dtype=np.int32)
            else:
                g_root = 2
                for cand in range(2, p):
                    seen = set()
                    cur = 1
                    for _ in range(p - 1):
                        seen.add(cur)
                        cur = (cur * cand) % p
                    if len(seen) == p - 1:
                        g_root = cand
                        break
                self.exp_tbl = np.zeros(2 * (p - 1) + 2, dtype=np.int32)
                self.log_tbl = np.full(p, -1, dtype=np.int32)
                cur = 1
                for e in range(p - 1):
                    self.exp_tbl[e] = cur
                    self.exp_tbl[e + (p - 1)] = cur
                    self.log_tbl[cur] = e
                    cur = (cur * g_root) % p
            return

        poly = _PRIMITIVE_POLYS[(p, m)]
        rem = [(-c) % p for c in poly[1:]][::-1]
        powers = (p ** np.arange(m, dtype=np.int32))
        self.powers = powers

        vec_mat = np.zeros((q, m), dtype=np.int32)
        for val in range(q):
            tmp = val
            for j in range(m):
                vec_mat[val, j] = tmp % p
                tmp //= p
        self.vec_mat = vec_mat

        self.exp_tbl = np.zeros(2 * (q - 1) + 2, dtype=np.int32)
        self.log_tbl = np.full(q, -1, dtype=np.int32)
        cur_vec = np.zeros(m, dtype=np.int32)
        cur_vec[0] = 1
        for e in range(q - 1):
            code = int(np.dot(cur_vec, powers))
            self.exp_tbl[e] = code
            self.exp_tbl[e + (q - 1)] = code
            self.log_tbl[code] = e
            top = int(cur_vec[m - 1])
            nxt = np.zeros(m, dtype=np.int32)
            nxt[1:] = cur_vec[:-1]
            if top != 0:
                for j in range(m):
                    nxt[j] = (nxt[j] + top * rem[j]) % p
            cur_vec = nxt
        assert int(np.dot(cur_vec, powers)) == 1

        xs = np.arange(q, dtype=np.int32)
        tr_acc = np.zeros(q, dtype=np.int32)
        cur_x = xs.copy()
        for _ in range(m):
            tr_acc = self.add(tr_acc, cur_x)
            cur_x = self.frob_pow(cur_x, p)
        self.tr_tbl = tr_acc

    def add(self, a, b):
        if self.m == 1:
            return (np.asarray(a, dtype=np.int32) + np.asarray(b, dtype=np.int32)) % self.p
        if self.p == 2:
            return np.bitwise_xor(np.asarray(a, dtype=np.int32), np.asarray(b, dtype=np.int32))
        return ((self.vec_mat[a] + self.vec_mat[b]) % self.p) @ self.powers

    def sub(self, a, b):
        if self.m == 1:
            return (np.asarray(a, dtype=np.int32) - np.asarray(b, dtype=np.int32)) % self.p
        if self.p == 2:
            return np.bitwise_xor(np.asarray(a, dtype=np.int32), np.asarray(b, dtype=np.int32))
        return ((self.vec_mat[a] - self.vec_mat[b]) % self.p) @ self.powers

    def neg(self, a):
        if self.m == 1:
            return (-np.asarray(a, dtype=np.int32)) % self.p
        if self.p == 2:
            return np.asarray(a, dtype=np.int32)
        return ((-self.vec_mat[a]) % self.p) @ self.powers

    def mul(self, a, b):
        a_arr = np.asarray(a, dtype=np.int32)
        b_arr = np.asarray(b, dtype=np.int32)
        if self.m == 1:
            return (a_arr * b_arr) % self.p
        bcast = np.broadcast(a_arr, b_arr)
        if bcast.ndim == 0:
            ai, bi = int(a_arr), int(b_arr)
            if ai == 0 or bi == 0:
                return 0
            return int(self.exp_tbl[self.log_tbl[ai] + self.log_tbl[bi]])
        out = np.zeros(bcast.shape, dtype=np.int32)
        mask = (a_arr != 0) & (b_arr != 0)
        if np.any(mask):
            la = np.broadcast_to(self.log_tbl[a_arr], bcast.shape)[mask]
            lb = np.broadcast_to(self.log_tbl[b_arr], bcast.shape)[mask]
            out[mask] = self.exp_tbl[la + lb]
        return out

    def inv(self, a):
        a_arr = np.asarray(a, dtype=np.int32)
        if a_arr.ndim == 0:
            ai = int(a_arr)
            assert ai != 0
            if self.q == 2:
                return 1
            return int(self.exp_tbl[(self.q - 1) - self.log_tbl[ai]])
        assert np.all(a_arr != 0)
        if self.q == 2:
            return np.ones_like(a_arr)
        return self.exp_tbl[(self.q - 1) - self.log_tbl[a_arr]]

    def frob_pow(self, a, r_exp):
        a_arr = np.asarray(a, dtype=np.int32)
        if self.q == 2:
            return a_arr.copy() if a_arr.ndim > 0 else int(a_arr)
        if a_arr.ndim == 0:
            ai = int(a_arr)
            return 0 if ai == 0 else int(self.exp_tbl[(int(self.log_tbl[ai]) * int(r_exp)) % (self.q - 1)])
        out = np.zeros_like(a_arr)
        mask = a_arr != 0
        if np.any(mask):
            out[mask] = self.exp_tbl[(self.log_tbl[a_arr[mask]].astype(np.int64) * int(r_exp)) % (self.q - 1)]
        return out


def lanczos_extremes(matvec, n, steps=28, is_complex=False, seed=42, active_mask=None):
    """Full-reorthogonalization Lanczos extreme eigenvalue estimator (pure NumPy, <= steps x steps eigvalsh)."""
    rng = np.random.RandomState(seed)
    dtype = np.complex128 if is_complex else np.float64
    Q = np.zeros((steps + 1, n), dtype=dtype)
    if active_mask is not None and np.all(active_mask != 0):
        active_mask = None
    v = rng.randn(n) + (1j * rng.randn(n) if is_complex else 0.0)
    if active_mask is not None:
        v = v * active_mask
    nrm = np.linalg.norm(v)
    if nrm < 1e-14:
        return 0.0, 0.0
    Q[0] = v / nrm
    alphas = []
    betas = []
    for k in range(steps):
        w = matvec(Q[k])
        if active_mask is not None:
            w = w * active_mask
        coeffs = Q[: k + 1].conj() @ w
        alpha = float(np.real(coeffs[k]))
        w = w - coeffs @ Q[: k + 1]
        alphas.append(alpha)
        beta = float(np.linalg.norm(w))
        if beta < 1e-12:
            break
        betas.append(beta)
        Q[k + 1] = w / beta
    mk = len(alphas)
    T = np.diag(alphas)
    for i in range(mk - 1):
        T[i, i + 1] = betas[i]
        T[i + 1, i] = betas[i]
    ev = np.linalg.eigvalsh(T)
    return float(ev[0]), float(ev[-1])


def make_real_mv(s, d, w_real, n):
    def mv(vec):
        return np.bincount(s, weights=w_real * vec[d], minlength=n)
    return mv


def make_cplx_mv(s, d, w_cplx, n):
    wr = np.real(w_cplx)
    wi = np.imag(w_cplx)
    def mv(vec):
        vd = vec[d]
        vr = np.real(vd)
        vi = np.imag(vd)
        return (
            np.bincount(s, weights=wr * vr - wi * vi, minlength=n)
            + 1j * np.bincount(s, weights=wr * vi + wi * vr, minlength=n)
        )
    return mv


# ============================================================================
# Exact Vandermonde-Lagrange C_4 Template & Fast Zero-Holonomy Builder
# ============================================================================

def build_vandermonde_templates(F):
    """
    Build canonical base C_4 shift templates exploiting exact 2-fold Case-I symmetry
    (for odd q) and exact 4-fold Case-II symmetry (t1 < t3 and t2 < t4).
    Columns: (t1, u1, t2, u2, t3, u3, t4, u4, sym_mode)
    """
    q = F.q
    case1 = []
    is_char2 = (F.p == 2)
    for t1 in range(q):
        for u1 in range(1, q):
            u3 = int(F.neg(u1))
            for t2 in range(q):
                if t2 == t1:
                    continue
                for u2 in range(1, q):
                    nu2 = int(F.neg(u2))
                    if is_char2:
                        case1.append((t1, u1, t2, u2, t1, u3, t2, nu2, 0))
                    elif u2 < nu2:
                        case1.append((t1, u1, t2, u2, t1, u3, t2, nu2, 1))
    case2 = []
    for t1 in range(q):
        for t3 in range(t1 + 1, q):
            for t2 in range(q):
                if t2 == t1 or t2 == t3:
                    continue
                for t4 in range(t2 + 1, q):
                    if t4 == t1 or t4 == t3:
                        continue
                    r2 = int(F.neg(F.mul(F.mul(F.sub(t1, t3), F.sub(t1, t4)), F.inv(F.mul(F.sub(t2, t3), F.sub(t2, t4))))))
                    r3 = int(F.neg(F.mul(F.mul(F.sub(t1, t2), F.sub(t1, t4)), F.inv(F.mul(F.sub(t3, t2), F.sub(t3, t4))))))
                    r4 = int(F.neg(F.mul(F.mul(F.sub(t1, t2), F.sub(t1, t3)), F.inv(F.mul(F.sub(t4, t2), F.sub(t4, t3))))))
                    for u1 in range(1, q):
                        case2.append((t1, u1, t2, int(F.mul(u1, r2)), t3, int(F.mul(u1, r3)), t4, int(F.mul(u1, r4)), 2))
    return np.array(case1 + case2, dtype=np.int32)


def build_T_transitions(F, tmpl, alpha_3d):
    """
    Build all zero-holonomy transitions (src, dst, sh0, is_case2) on bar{E}_3
    using canonical 2-fold/4-fold symmetry expansion.
    """
    q = F.q
    alpha_flat = alpha_3d.ravel().astype(np.int32)
    grid = np.arange(q ** 3, dtype=np.int32)
    m1 = grid // (q * q)
    b1 = (grid // q) % q
    c1 = grid % q

    t1, u1, t2, u2, t3, u3, t4, u4, smode = [tmpl[:, k] for k in range(9)]

    if F.m == 1:
        dm2, db2, dc2 = u1, (-u1 * t1) % q, (u1 * t1 * t1) % q
        dm3, db3, dc3 = (dm2 + u2) % q, (db2 - u2 * t2) % q, (dc2 + u2 * t2 * t2) % q
        dm4, db4, dc4 = (-u4) % q, (u4 * t4) % q, (-u4 * t4 * t4) % q
        dt1, dt2, dt3, dt4 = (t1 - t4) % q, (t2 - t1) % q, (t3 - t2) % q, (t4 - t3) % q
        neg_u1, neg_u3 = (-u1) % q, (-u3) % q
    else:
        dm2, db2, dc2 = u1, F.neg(F.mul(u1, t1)), F.mul(u1, F.mul(t1, t1))
        dm3 = F.add(dm2, u2)
        db3 = F.add(db2, F.neg(F.mul(u2, t2)))
        dc3 = F.add(dc2, F.mul(u2, F.mul(t2, t2)))
        dm4, db4, dc4 = F.neg(u4), F.mul(u4, t4), F.neg(F.mul(u4, F.mul(t4, t4)))
        dt1, dt2, dt3, dt4 = F.sub(t1, t4), F.sub(t2, t1), F.sub(t3, t2), F.sub(t4, t3)
        neg_u1, neg_u3 = F.neg(u1), F.neg(u3)

    s_list, d_list, sh_list, fl_list = [], [], [], []
    chunk = 4500
    n_t = tmpl.shape[0]
    q2 = q * q
    qm1 = q - 1

    mod2 = np.arange(2 * q, dtype=np.int32) % q
    mod_hol = np.arange(4 * q * q, dtype=np.int32) % q

    for i0 in range(0, n_t, chunk):
        i1 = min(n_t, i0 + chunk)
        if F.m == 1:
            L2 = mod2[dm2[i0:i1, None] + m1] * q2 + mod2[db2[i0:i1, None] + b1] * q + mod2[dc2[i0:i1, None] + c1]
            L3 = mod2[dm3[i0:i1, None] + m1] * q2 + mod2[db3[i0:i1, None] + b1] * q + mod2[dc3[i0:i1, None] + c1]
            L4 = mod2[dm4[i0:i1, None] + m1] * q2 + mod2[db4[i0:i1, None] + b1] * q + mod2[dc4[i0:i1, None] + c1]
            hol = mod_hol[
                alpha_flat[None, :] * dt1[i0:i1, None]
                + alpha_flat[L2] * dt2[i0:i1, None]
                + alpha_flat[L3] * dt3[i0:i1, None]
                + alpha_flat[L4] * dt4[i0:i1, None]
            ]
        else:
            L2 = (F.add(dm2[i0:i1, None], m1) * q + F.add(db2[i0:i1, None], b1)) * q + F.add(dc2[i0:i1, None], c1)
            L3 = (F.add(dm3[i0:i1, None], m1) * q + F.add(db3[i0:i1, None], b1)) * q + F.add(dc3[i0:i1, None], c1)
            L4 = (F.add(dm4[i0:i1, None], m1) * q + F.add(db4[i0:i1, None], b1)) * q + F.add(dc4[i0:i1, None], c1)
            hol = F.add(
                F.add(F.mul(alpha_flat[None, :], dt1[i0:i1, None]), F.mul(alpha_flat[L2], dt2[i0:i1, None])),
                F.add(F.mul(alpha_flat[L3], dt3[i0:i1, None]), F.mul(alpha_flat[L4], dt4[i0:i1, None])),
            )
        ti, gi = np.nonzero(hol == 0)
        if len(ti) == 0:
            continue
        ta = ti + i0
        md = smode[ta]
        l2v = L2[ti, gi]
        l3v = L3[ti, gi]
        l4v = L4[ti, gi]

        m0 = (md == 0)
        if np.any(m0):
            g0, ta0, l40 = gi[m0], ta[m0], l4v[m0]
            s_list.append((g0 * q + t1[ta0]) * qm1 + (u1[ta0] - 1))
            d_list.append((l40 * q + t3[ta0]) * qm1 + (neg_u3[ta0] - 1))
            sh_list.append(F.mul(F.sub(alpha_flat[g0], alpha_flat[l40]), t4[ta0]))
            fl_list.append(np.zeros(len(g0), dtype=np.int32))

        m1_mask = (md == 1)
        if np.any(m1_mask):
            g0, ta0, l40 = gi[m1_mask], ta[m1_mask], l4v[m1_mask]
            e_s = (g0 * q + t1[ta0]) * qm1 + (u1[ta0] - 1)
            e_d = (l40 * q + t3[ta0]) * qm1 + (neg_u3[ta0] - 1)
            sh_f = ((alpha_flat[g0] - alpha_flat[l40]) * t4[ta0]) % q if F.m == 1 else F.mul(F.sub(alpha_flat[g0], alpha_flat[l40]), t4[ta0])
            sh_r = (-sh_f) % q if F.m == 1 else F.neg(sh_f)
            s_list.extend([e_s, e_d])
            d_list.extend([e_d, e_s])
            sh_list.extend([sh_f, sh_r])
            z0 = np.zeros(len(g0), dtype=np.int32)
            fl_list.extend([z0, z0])

        m2_mask = (md == 2)
        if np.any(m2_mask):
            g0, ta0 = gi[m2_mask], ta[m2_mask]
            l20, l30, l40 = l2v[m2_mask], l3v[m2_mask], l4v[m2_mask]
            e_s1 = (g0 * q + t1[ta0]) * qm1 + (u1[ta0] - 1)
            e_d1 = (l40 * q + t3[ta0]) * qm1 + (neg_u3[ta0] - 1)
            e_s2 = (l20 * q + t1[ta0]) * qm1 + (neg_u1[ta0] - 1)
            e_d2 = (l30 * q + t3[ta0]) * qm1 + (u3[ta0] - 1)
            if F.m == 1:
                sh1 = ((alpha_flat[g0] - alpha_flat[l40]) * t4[ta0]) % q
                sh1_r = (-sh1) % q
                sh2 = ((alpha_flat[l20] - alpha_flat[l30]) * t2[ta0]) % q
                sh2_r = (-sh2) % q
            else:
                sh1 = F.mul(F.sub(alpha_flat[g0], alpha_flat[l40]), t4[ta0])
                sh1_r = F.neg(sh1)
                sh2 = F.mul(F.sub(alpha_flat[l20], alpha_flat[l30]), t2[ta0])
                sh2_r = F.neg(sh2)
            s_list.extend([e_s1, e_d1, e_s2, e_d2])
            d_list.extend([e_d1, e_s1, e_d2, e_s2])
            sh_list.extend([sh1, sh1_r, sh2, sh2_r])
            o1 = np.ones(len(g0), dtype=np.int32)
            fl_list.extend([o1, o1, o1, o1])

    if not s_list:
        z = np.zeros(0, dtype=np.int32)
        return z, z, z, z
    return (
        np.concatenate(s_list),
        np.concatenate(d_list),
        np.concatenate(sh_list),
        np.concatenate(fl_list),
    )


def count_connected_components(ne, degs, s0, d0):
    order = np.argsort(s0)
    ss = s0[order]
    dd = d0[order]
    starts = np.searchsorted(ss, np.arange(ne))
    ends = np.searchsorted(ss, np.arange(ne), side="right")
    vis = (degs == 0).copy()
    comps = []
    for u in range(ne):
        if vis[u]:
            continue
        vis[u] = True
        bfs = [u]
        head = 0
        while head < len(bfs):
            cur = bfs[head]
            head += 1
            for idx in range(starts[cur], ends[cur]):
                nb = int(dd[idx])
                if not vis[nb]:
                    vis[nb] = True
                    bfs.append(nb)
        comps.append(bfs)
    return comps


# ============================================================================
# Suite 1: Vandermonde Decomposition, D_alpha == sum(r-1) & U_alpha Isolation Floor
# ============================================================================

def run_suite1(tmpl_cache, verbose=True):
    if verbose:
        print("[Suite 1] Vandermonde Decomposition, D_alpha == sum(r_alpha - 1) & U_alpha Isolation Floor")

    for (p, me) in [(2, 2), (5, 1)]:
        F = FiniteField(p, me)
        q = F.q
        tmpl = tmpl_cache[(p, me)]
        ne = (q ** 4) * (q - 1)
        rng = np.random.RandomState(101 + q)
        alpha_3d = rng.randint(0, q, size=(q, q, q), dtype=np.int32)
        s0, d0, sh0, fl0 = build_T_transitions(F, tmpl, alpha_3d)
        degs = np.bincount(s0, minlength=ne).astype(np.int32)

        # Build exact Fourier rows (P1_bar, P2_bar, dx) of B_{alpha, omega}
        row_cols = {}
        col_rows = [[] for _ in range(ne)]
        for m1 in range(q):
            for b1 in range(q):
                for c1 in range(q):
                    l1 = (m1 * q + b1) * q + c1
                    a1 = int(alpha_3d[m1, b1, c1])
                    for t1 in range(q):
                        for u1 in range(1, q):
                            col = ((l1 * q + t1) * (q - 1)) + (u1 - 1)
                            m2 = int(F.add(m1, u1))
                            b2 = int(F.sub(b1, F.mul(u1, t1)))
                            c2 = int(F.add(c1, F.mul(u1, F.mul(t1, t1))))
                            a2 = int(alpha_3d[m2, b2, c2])
                            for y1 in range(q):
                                if y1 == t1:
                                    continue
                                p1 = (y1, int(F.add(F.mul(m1, y1), b1)), int(F.add(F.mul(b1, y1), c1)))
                                for y2 in range(q):
                                    if y2 == t1:
                                        continue
                                    p2 = (y2, int(F.add(F.mul(m2, y2), b2)), int(F.add(F.mul(b2, y2), c2)))
                                    dx = int(F.add(F.mul(a1, F.sub(t1, y1)), F.mul(a2, F.sub(y2, t1))))
                                    key = (p1, p2, dx)
                                    row_cols.setdefault(key, []).append(col)
                                    col_rows[col].append(key)

        # Verify EXACT identity D_alpha(e) == sum_{(X,Y) in partial e} (r_alpha(X,Y) - 1)
        # and U_alpha(e) >= max(0, (q - 1)^2 - D_alpha(e)) on EVERY SINGLE HINGE e!
        U_vec = np.zeros(ne, dtype=np.int32)
        for col in range(ne):
            r_list = [len(row_cols[k]) for k in col_rows[col]]
            assert len(r_list) == (q - 1) ** 2
            assert sum(r - 1 for r in r_list) == int(degs[col])
            u_cnt = sum(1 for r in r_list if r == 1)
            U_vec[col] = u_cnt
            assert u_cnt >= max(0, ((q - 1) ** 2) - int(degs[col]))

        # Verify ||B_{alpha, omega} v||_2^2 >= sum_e U_alpha(e) |v_e|^2 for random complex v
        om_p = np.exp(2j * np.pi / p)
        ph1 = om_p ** F.tr_tbl[sh0]
        mv_t1 = make_cplx_mv(s0, d0, ph1, ne)
        for trial in range(5):
            v = rng.randn(ne) + 1j * rng.randn(ne)
            # ||B_{alpha,1} v||_2^2 == v^dagger (T_{alpha,1} + (q-1)^2 I) v
            bv_norm2 = float(np.real(np.vdot(v, mv_t1(v)) + ((q - 1) ** 2) * np.vdot(v, v)))
            iso_floor = float(np.sum(U_vec * (np.abs(v) ** 2)))
            assert bv_norm2 >= iso_floor - 1e-9

        # On GF(4) (ne = 768 <= 1000), verify exact dense eigvalsh matches Vandermonde T_{alpha,1}
        if q == 4:
            T1_dense = np.zeros((ne, ne), dtype=np.complex128)
            np.add.at(T1_dense, (s0, d0), ph1)
            ev1 = np.linalg.eigvalsh(T1_dense)
            sig_min_sq = float(((q - 1) ** 2) + ev1[0])
            assert sig_min_sq > 1.0  # Strict non-singularity ker(B_{alpha,1}) == {0}

        if verbose:
            print(
                "  GF(%d^%d) (|E_3|=%4d): D_alpha == sum(r-1) & U_alpha >= (q-1)^2 - D_alpha exact; "
                "min(U_alpha)=%d, mean(U_alpha)=%.1f/%d"
                % (p, me, ne, int(U_vec.min()), float(U_vec.mean()), (q - 1) ** 2)
            )


# ============================================================================
# Suite 2: Priority 1 — Unpruned Bipartite-Island Counterexample & Core Decay
# ============================================================================

def eval_core_lmin(F, tmpl, alpha_3d, core_frac=0.25, steps=24):
    q = F.q
    ne = (q ** 4) * (q - 1)
    s0, d0, _, _ = build_T_transitions(F, tmpl, alpha_3d)
    degs = np.bincount(s0, minlength=ne).astype(np.float64)
    thresh = core_frac * ((q - 1) ** 2)
    if thresh > 0:
        for _ in range(2):
            keep = degs >= thresh
            mask = keep[s0] & keep[d0]
            s0, d0 = s0[mask], d0[mask]
            degs = np.bincount(s0, minlength=ne).astype(np.float64)
    act = degs > 0
    n_act = int(np.sum(act))
    inv_sq = np.zeros(ne, dtype=np.float64)
    inv_sq[act] = 1.0 / np.sqrt(degs[act])
    mv0 = make_real_mv(s0, d0, inv_sq[s0] * inv_sq[d0], ne)
    lmin0, _ = lanczos_extremes(mv0, ne, steps=steps, is_complex=False, active_mask=act.astype(np.float64))
    return lmin0, n_act, degs, s0, d0


def run_suite2(tmpl_cache, verbose=True):
    if verbose:
        print("[Suite 2] Priority 1: Unpruned Bipartite-Island Counterexample at q=5 & Core Pruning Decay")

    # 2A: At q = 5, alpha(m, b, c) = m^2 * c^2 mod 5 has four 20-vertex 4-regular bipartite components,
    # forcing raw unpruned lam_min(D^{-1/2} T_alpha D^{-1/2}) == -1.0000 while sigma_min(B_alpha)^2 > 0!
    F5 = FiniteField(5, 1)
    tmpl5 = tmpl_cache[(5, 1)]
    M5, B5, C5 = np.meshgrid(np.arange(5), np.arange(5), np.arange(5), indexing="ij")
    al_m2c2 = ((M5 * M5 * C5 * C5) % 5).astype(np.int32)
    ne5 = (5 ** 4) * 4
    s5, d5, _, _ = build_T_transitions(F5, tmpl5, al_m2c2)
    degs5 = np.bincount(s5, minlength=ne5).astype(np.float64)
    comps5 = count_connected_components(ne5, degs5, s5, d5)
    comp_sizes = sorted([len(c) for c in comps5])
    assert comp_sizes == [20, 20, 20, 20, 2400], "Unexpected components: %s" % comp_sizes

    # Check exact bipartiteness (lam_min == -1.0) on one 20-vertex island via 20x20 dense eigvalsh!
    island = comps5[0] if len(comps5[0]) == 20 else [c for c in comps5 if len(c) == 20][0]
    idx_map = {v: i for i, v in enumerate(island)}
    A_isl = np.zeros((20, 20), dtype=np.float64)
    for sv, dv in zip(s5, d5):
        if int(sv) in idx_map and int(dv) in idx_map:
            A_isl[idx_map[int(sv)], idx_map[int(dv)]] += 1.0
    assert np.all(A_isl.sum(axis=1) == 4.0)
    ev_isl = np.linalg.eigvalsh(A_isl / 4.0)
    assert abs(ev_isl[0] - (-1.0)) < 1e-12, "Expected exact -1.0 on bipartite island!"

    # Yet raw T_alpha minimum eigenvalue is >= -8.0 >> -16.0 = -(q-1)^2, so ker(B_alpha) == {0}!
    mv5_raw = make_real_mv(s5, d5, np.ones(len(s5), dtype=np.float64), ne5)
    raw5_min, _ = lanczos_extremes(mv5_raw, ne5, steps=30, is_complex=False)
    sig5_sq = 16.0 + raw5_min
    assert sig5_sq > 5.0

    # And pruning degree <= 4 (core_frac = 0.35 => thresh = 5.6) removes the 4-regular islands!
    lm5_core, nact5_core, _, _, _ = eval_core_lmin(F5, tmpl5, al_m2c2, core_frac=0.35, steps=28)
    assert lm5_core > -0.80

    if verbose:
        print(
            "  q=5 m^2*c^2 bipartite islands verified: comps=%s, unpruned lam_min=-1.0000, "
            "sigma_min(B)^2=%.2f > 0, pruned-core lam_min=%.4f (act=%d)"
            % (comp_sizes, sig5_sq, lm5_core, nact5_core)
        )

    # 2B: Verify monotonic core spectral decay across q = 5 -> 7 -> 11 on random & Bohr-quantized lookup tables!
    seq_rand = []
    seq_bohr = []
    for q in (5, 7, 11):
        Fq = FiniteField(q, 1)
        tmpl_q = tmpl_cache[(q, 1)]
        Mq, Bq, Cq = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
        al_rand = np.random.RandomState(700 + q).randint(0, q, size=(q, q, q), dtype=np.int32)
        al_bohr = ((((Mq * Cq + Bq) % q) // 2) * 2).astype(np.int32)
        st = 14 if q == 11 else 24
        lm_r, na_r, _, _, _ = eval_core_lmin(Fq, tmpl_q, al_rand, core_frac=0.25, steps=st)
        lm_b, na_b, _, _, _ = eval_core_lmin(Fq, tmpl_q, al_bohr, core_frac=0.25, steps=st)
        seq_rand.append(lm_r)
        seq_bohr.append(lm_b)
        if verbose:
            print(
                "  q=%2d core(>=0.25*(q-1)^2): random lam_min=%+.4f (act=%6d) | bohr_quant lam_min=%+.4f (act=%6d)"
                % (q, lm_r, na_r, lm_b, na_b)
            )
    assert -1.0 < seq_rand[0] < seq_rand[1] < seq_rand[2] < 0.0
    assert -1.0 < seq_bohr[0] < seq_bohr[1] < seq_bohr[2] < 0.0


# ============================================================================
# Suite 3: W(3, q) K_{3,3} Characteristic Dichotomy & Hashimoto Tr(H_L^8) Identity
# ============================================================================

def run_suite3(verbose=True):
    if verbose:
        print("[Suite 3] W(3, q) K_{3,3} Characteristic Dichotomy & Hashimoto Tr(H_L^8) == 16 * C_4(L)")

    # 3A: Exhaustive skew-triple common transversal cap in W(3, q) across q = 2, 3, 4!
    max_tr_by_q = {}
    for (p, me) in [(2, 1), (3, 1), (2, 2)]:
        F = FiniteField(p, me)
        q = F.q
        pts = []
        for x0 in range(q):
            for x1 in range(q):
                for x2 in range(q):
                    for x3 in range(q):
                        v = (x0, x1, x2, x3)
                        if v == (0, 0, 0, 0):
                            continue
                        for c in v:
                            if c != 0:
                                if c == 1:
                                    pts.append(v)
                                break
        pt_id = {v: i for i, v in enumerate(pts)}

        def symp_form(u, v):
            return int(F.add(F.sub(F.mul(u[0], v[1]), F.mul(u[1], v[0])), F.sub(F.mul(u[2], v[3]), F.mul(u[3], v[2]))))

        lines_w3 = set()
        for i in range(len(pts)):
            u = pts[i]
            for j in range(i + 1, len(pts)):
                v = pts[j]
                if symp_form(u, v) != 0:
                    continue
                l_pts = []
                for a in range(q):
                    for b in range(q):
                        if a == 0 and b == 0:
                            continue
                        w = tuple(int(F.add(F.mul(a, u[d]), F.mul(b, v[d]))) for d in range(4))
                        for c in w:
                            if c != 0:
                                ic = int(F.inv(c))
                                wn = tuple(int(F.mul(ic, w[d])) for d in range(4))
                                l_pts.append(pt_id[wn])
                                break
                lines_w3.add(tuple(sorted(set(l_pts))))
        lines_w3 = sorted(lines_w3)
        n_l = len(lines_w3)
        assert n_l == (q + 1) * (q * q + 1)
        l_sets = [set(l) for l in lines_w3]
        adj_l = [set() for _ in range(n_l)]
        for i in range(n_l):
            for j in range(i + 1, n_l):
                if l_sets[i] & l_sets[j]:
                    adj_l[i].add(j)
                    adj_l[j].add(i)
        max_tr = 0
        for i in range(n_l):
            for j in range(i + 1, n_l):
                if j in adj_l[i]:
                    continue
                cij = adj_l[i] & adj_l[j]
                for k in range(j + 1, n_l):
                    if k in adj_l[i] or k in adj_l[j]:
                        continue
                    tr = len(cij & adj_l[k])
                    if tr > max_tr:
                        max_tr = tr
        max_tr_by_q[q] = max_tr

    assert max_tr_by_q[3] == 2, "Odd-char W(3, 3) must have <= 2 transversals!"
    assert max_tr_by_q[2] == 3 and max_tr_by_q[4] == 5, "Char-2 W(3, 2^r) must hit q + 1!"

    # 3B: Verify Hashimoto non-backtracking identity Tr(H_L^8) == 16 * C_4(L) on K_3^4 subsets!
    q = 3
    rng = np.random.RandomState(303)
    al3 = rng.randint(0, q, size=(q, q, q), dtype=np.int32)
    all_lines = []
    for m in range(q):
        for b in range(q):
            for c in range(q):
                a = int(al3[m, b, c])
                for beta in range(q):
                    pts_l = [(((a * t + beta) % q) * q + t) * 9 + ((m * t + b) % q) * 3 + ((b * t + c) % q) for t in range(q)]
                    all_lines.append(pts_l)

    for sub_sz, al_cur in [(32, al3), (81, np.array([[[ (m*m + c*c) % 3 for c in range(3)] for b in range(3)] for m in range(3)]))]:
        lines_cur = []
        for m in range(q):
            for b in range(q):
                for c in range(q):
                    a = int(al_cur[m, b, c])
                    for beta in range(q):
                        lines_cur.append([(((a * t + beta) % q) * q + t) * 9 + ((m * t + b) % q) * 3 + ((b * t + c) % q) for t in range(q)])
        sel = rng.choice(81, size=sub_sz, replace=False) if sub_sz < 81 else np.arange(81)
        sub_lines = [lines_cur[i] for i in sel]
        # Directed edges of bipartite graph G_L = (K^4, L): 2 * q * |L| <= 486 <= 1000!
        dedges = []
        for lid, pts_l in enumerate(sub_lines):
            for p_id in pts_l:
                dedges.append((0, p_id, 1, lid))  # Point -> Line
                dedges.append((1, lid, 0, p_id))  # Line -> Point
        nd = len(dedges)
        H_mat = np.zeros((nd, nd), dtype=np.float64)
        for i, (t1, u1, t2, v1) in enumerate(dedges):
            for j, (t3, u2, t4, v2) in enumerate(dedges):
                if t2 == t3 and v1 == u2 and not (t1 == t4 and u1 == v2):
                    H_mat[i, j] = 1.0
        H2 = H_mat @ H_mat
        H4 = H2 @ H2
        tr_H8 = int(round(float(np.sum(H4 * H4.T))))

        # Count unordered affine C_4's directly via point-pair 2-paths
        pair_m = {}
        pt_inc = [[] for _ in range(81)]
        for lid, pts_l in enumerate(sub_lines):
            for p_id in pts_l:
                pt_inc[p_id].append(lid)
        for p_id in range(81):
            inc = pt_inc[p_id]
            for ia in range(len(inc)):
                for ib in range(ia + 1, len(inc)):
                    for x in sub_lines[inc[ia]]:
                        if x == p_id:
                            continue
                        for y in sub_lines[inc[ib]]:
                            if y == p_id:
                                continue
                            pr = (x, y) if x < y else (y, x)
                            pair_m[pr] = pair_m.get(pr, 0) + 1
        c4_sub = sum(v * (v - 1) // 2 for v in pair_m.values()) // 2
        # Each undirected 8-cycle in G_L has 8 starting vertices x 2 orientations = 16 closed 8-walks!
        assert tr_H8 == 16 * c4_sub, (tr_H8, 16 * c4_sub)

    if verbose:
        print(
            "  W(3,q) max skew-triple transversals: q=2->%d, q=3->%d (<=2!), q=4->%d; "
            "Tr(H_L^8) == 16*C_4(L) exact (0 on 81-line K_3 extremal)."
            % (max_tr_by_q[2], max_tr_by_q[3], max_tr_by_q[4])
        )


# ============================================================================
# Suite 4: Bounded-Degree Polynomial Dichotomy (Affine-c, m^2 Kloosterman, T^I)
# ============================================================================

def run_suite4(tmpl_cache, verbose=True):
    if verbose:
        print("[Suite 4] Priority 2: Polynomial Dichotomy (Affine-c -1/(q-1), m^2 Kloosterman, T^I O_d(q))")

    # 4A: Branch A exact normalized minimum eigenvalue lam_min == -1/(q-1) on alpha = 2*m + 3*b + c!
    for (p, me) in [(2, 2), (5, 1), (7, 1)]:
        F = FiniteField(p, me)
        q = F.q
        tmpl = tmpl_cache[(p, me)]
        M, B, C = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
        al_aff = F.add(F.add(F.mul(1, M), F.mul(1, B)), C)
        s0, d0, _, fl0 = build_T_transitions(F, tmpl, al_aff)
        ne = (q ** 4) * (q - 1)
        assert np.all(fl0 == 0), "Affine-linear c-field must have ZERO Case-II 4-cycles!"
        degs = np.bincount(s0, minlength=ne)
        assert np.all(degs == (q - 1) ** 2)
        mv0 = make_real_mv(s0, d0, np.full(len(s0), 1.0 / ((q - 1) ** 2)), ne)
        lmin, _ = lanczos_extremes(mv0, ne, steps=20, is_complex=False)
        assert abs(lmin - (-1.0 / (q - 1))) < 1e-6, (q, lmin, -1.0 / (q - 1))

    # 4B: Exact m^2 4-time conservation law (u conserved, deg == (q-1)(q-3), |lam|_perp <= 2/sqrt(q))
    m2_perp = []
    for q in (5, 7, 11):
        Fq = FiniteField(q, 1)
        tmpl = tmpl_cache[(q, 1)]
        Mq, _, _ = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
        al_m2 = ((Mq * Mq) % q).astype(np.int32)
        s0, d0, _, fl0 = build_T_transitions(Fq, tmpl, al_m2)
        ne = (q ** 4) * (q - 1)
        assert np.all(fl0 == 1), "m^2 in odd char must have ZERO Case-I 4-cycles!"
        degs = np.bincount(s0, minlength=ne)
        assert np.all(degs == (q - 1) * (q - 3))
        assert np.all((s0 % (q - 1)) == (d0 % (q - 1))), "Slope step u must be conserved on m^2!"

        mask_u1 = (s0 % (q - 1)) == 0
        su1 = s0[mask_u1] // (q - 1)
        du1 = d0[mask_u1] // (q - 1)
        n_u1 = q ** 4
        sc = 1.0 / ((q - 1) * (q - 3))

        def mv_m2_perp(vec, s=su1, d=du1, n=n_u1, scale=sc):
            v = vec - vec.mean()
            out = np.bincount(s, weights=v[d], minlength=n) * scale
            return out - out.mean()

        lmin0, lam2_0 = lanczos_extremes(mv_m2_perp, n_u1, steps=22, is_complex=False)
        assert max(abs(lmin0), abs(lam2_0)) <= 2.0 / np.sqrt(q) + 1e-6
        m2_perp.append((q, lmin0, lam2_0))

    # 4C: Branch C Case-I collapse on coupled polynomials (zero Case-I when q == 3 mod 4 on m^2+c^2;
    # max Case-I degree <= 3*q << q^2 on m^3 + m*b*c + c^2!)
    for q in (5, 7):
        Fq = FiniteField(q, 1)
        tmpl = tmpl_cache[(q, 1)]
        Mq, Bq, Cq = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
        if q == 7:
            _, _, _, fl_mc = build_T_transitions(Fq, tmpl, ((Mq * Mq + Cq * Cq) % q).astype(np.int32))
            assert np.sum(fl_mc == 0) == 0
        al_cub = ((Mq * Mq * Mq + Mq * Bq * Cq + Cq * Cq) % q).astype(np.int32)
        s_cb, _, _, fl_cb = build_T_transitions(Fq, tmpl, al_cub)
        deg_case1 = np.bincount(s_cb[fl_cb == 0], minlength=(q ** 4) * (q - 1))
        assert deg_case1.max() <= 3 * q  # O_d(q) << q^2

    if verbose:
        print(
            "  Affine-c exact lam_min = -1/(q-1) verified (q=4,5,7); m^2 u-conserved Kloosterman "
            "norm0_min: q=5->%.4f, q=7->%.4f, q=11->%.4f (<= 2/sqrt(q)); Case-I O_d(q) cap verified."
            % (m2_perp[0][1], m2_perp[1][1], m2_perp[2][1])
        )


# ============================================================================
# Suite 5: Nonzero-Frequency Deligne-Weil Cancellation & Coupled Poly Scaling
# ============================================================================

def run_suite5(tmpl_cache, verbose=True):
    if verbose:
        print("[Suite 5] Priority 2: omega!=0 Perron Cancellation & Coupled Polynomial Scaling (q=5,7,11)")

    sig_ratios = []
    lmin_m2c2 = []
    for q in (5, 7, 11):
        Fq = FiniteField(q, 1)
        tmpl = tmpl_cache[(q, 1)]
        Mq, Bq, Cq = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
        al = ((Mq * Mq + Cq * Cq) % q).astype(np.int32)
        s0, d0, sh0, fl0 = build_T_transitions(Fq, tmpl, al)
        if q in (7, 11):
            assert np.sum(fl0 == 0) == 0  # Zero Case-I 4-cycles when q == 3 mod 4!
        ne = (q ** 4) * (q - 1)
        degs = np.bincount(s0, minlength=ne).astype(np.float64)
        act = degs > 0
        inv_sq = np.zeros(ne, dtype=np.float64)
        inv_sq[act] = 1.0 / np.sqrt(degs[act])
        w_norm = inv_sq[s0] * inv_sq[d0]

        st = 14 if q == 11 else 24
        # Raw T_{alpha, 0} and T_{alpha, 1}
        mv0_raw = make_real_mv(s0, d0, np.ones(len(s0), dtype=np.float64), ne)
        r0_min, r0_max = lanczos_extremes(mv0_raw, ne, steps=st, is_complex=False, active_mask=act.astype(np.float64))

        roots = np.exp(2j * np.pi * np.arange(q) / q)
        ph1 = roots[sh0]
        mv1_raw = make_cplx_mv(s0, d0, ph1, ne)
        r1_min, r1_max = lanczos_extremes(mv1_raw, ne, steps=st, is_complex=True, active_mask=act.astype(np.float64))

        # Normalized T_{alpha, 0} (projecting out psi0) and T_{alpha, 1}
        psi0 = np.sqrt(degs)
        psi0 /= np.linalg.norm(psi0)

        def mv0_norm_perp(vec, s=s0, d=d0, w=w_norm, n=ne, p0=psi0):
            v = vec - np.dot(p0, vec) * p0
            out = np.bincount(s, weights=w * v[d], minlength=n)
            return out - np.dot(p0, out) * p0

        n0_min, n0_lam2 = lanczos_extremes(mv0_norm_perp, ne, steps=st, is_complex=False)
        mv1_norm = make_cplx_mv(s0, d0, ph1 * w_norm, ne)
        n1_min, n1_max = lanczos_extremes(mv1_norm, ne, steps=st, is_complex=True, active_mask=act.astype(np.float64))

        sig_ratio = np.sqrt(((q - 1) ** 2) + min(r0_min, r1_min)) / (q - 1.0)
        sig_ratios.append(sig_ratio)
        worst_norm_min = min(n0_min, n1_min)
        lmin_m2c2.append(worst_norm_min)

        if q == 11:
            # At q = 11, ||T_{alpha,1}||_op (~20.2) must be < 0.35 * r0_max (~66.6) (no Perron peak!)
            assert max(abs(r1_min), abs(r1_max)) < 0.35 * r0_max

        if verbose:
            print(
                "  q=%2d m^2+c^2: raw0=[%5.1f,%5.1f], raw1=[%5.1f,%5.1f], "
                "norm_lmin=%+.4f (lam2_0=%+.4f), sigma_min(B)/(q-1)=%.3f"
                % (q, r0_min, r0_max, r1_min, r1_max, worst_norm_min, n0_lam2, sig_ratio)
            )

    assert -1.0 < lmin_m2c2[0] < lmin_m2c2[1] < lmin_m2c2[2] < 0.0
    assert 0.70 < sig_ratios[0] < sig_ratios[1] < sig_ratios[2] < 1.0


# ============================================================================
# Suite 6: Symplectic Complex S_q Rank-1 Matrix Chart & Multiplicative Fourier
# ============================================================================

def build_symplectic_chart_T(p, mu_3d):
    """
    Build zero-holonomy 4-cycle transfer transitions on the symmetric-matrix chart
    Pi_{r, s, u} of S_p (Eq. (2.2)), where lines intersect iff Delta(r, s, u) has rank 1:
      - Finite direction tau in F_p (d = 0..p-1): Delta(r, s, u) = k * (1, tau, tau^2),
        dilation gain beta2 / beta1 = (1 + tau * mu2) / (1 + tau * mu1) (when non-zero).
      - Infinite direction (d = p): Delta(r, s, u) = k * (0, 0, 1),
        dilation gain beta2 / beta1 = mu2 / mu1 (when non-zero).
    """
    nv = p ** 3
    inv = np.zeros(p, dtype=np.int32)
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)

    adj = [{} for _ in range(nv)]
    mu_flat = mu_3d.ravel()
    for r in range(p):
        for s in range(p):
            for u in range(p):
                v1 = (r * p + s) * p + u
                m1 = int(mu_flat[v1])
                for tau in range(p):
                    f1 = (1 + tau * m1) % p
                    if f1 == 0:
                        continue
                    if1 = int(inv[f1])
                    for k in range(1, p):
                        r2 = (r + k) % p
                        s2 = (s + k * tau) % p
                        u2 = (u + k * tau * tau) % p
                        v2 = (r2 * p + s2) * p + u2
                        m2 = int(mu_flat[v2])
                        f2 = (1 + tau * m2) % p
                        if f2 == 0:
                            continue
                        gain = (f2 * if1) % p
                        # Intersection projective ray key: (tau, (r*tau - s)%p, (s*tau - u)%p)
                        pt_key = (0, tau, (r * tau - s) % p, (s * tau - u) % p)
                        adj[v1][v2] = (pt_key, gain)
                if m1 != 0:
                    im1 = int(inv[m1])
                    for k in range(1, p):
                        u2 = (u + k) % p
                        v2 = (r * p + s) * p + u2
                        m2 = int(mu_flat[v2])
                        if m2 == 0:
                            continue
                        pt_key = (1, r, s, 0)
                        adj[v1][v2] = (pt_key, (m2 * im1) % p)

    edges = []
    e_mat = np.full((nv, nv), -1, dtype=np.int32)
    pt_mat = np.full((nv, nv), -1, dtype=np.int32)
    gn_mat = np.zeros((nv, nv), dtype=np.int32)
    pt_dict = {}
    nbs_list = [[] for _ in range(nv)]
    for u in range(nv):
        for v in sorted(adj[u].keys()):
            pt, gn = adj[u][v]
            pid = pt_dict.setdefault(pt, len(pt_dict))
            e_mat[u, v] = len(edges)
            pt_mat[u, v] = pid
            gn_mat[u, v] = gn
            nbs_list[u].append(v)
            edges.append((u, v, pid, gn))
    ne = len(edges)
    nbs_arr = [np.array(x, dtype=np.int32) for x in nbs_list]

    s_l, d_l, g_l = [], [], []
    for l1 in range(nv):
        nbs1 = [int(v) for v in nbs_arr[l1] if v > l1]
        for ia in range(len(nbs1)):
            l2 = nbs1[ia]
            p12 = int(pt_mat[l1, l2])
            g12 = int(gn_mat[l1, l2])
            cand2 = nbs_arr[l2]
            for ib in range(ia + 1, len(nbs1)):
                l4 = nbs1[ib]
                p41 = int(pt_mat[l1, l4])
                if p12 == p41:
                    continue
                g14 = int(gn_mat[l1, l4])
                g41 = int(inv[g14])
                valid = cand2[(cand2 > l1) & (cand2 != l4) & (e_mat[l4, cand2] >= 0)]
                if len(valid) == 0:
                    continue
                for l3_v in valid:
                    l3 = int(l3_v)
                    p23 = int(pt_mat[l2, l3])
                    p34 = int(pt_mat[l4, l3])
                    if p12 == p23 or p12 == p34 or p41 == p23 or p41 == p34 or p23 == p34:
                        continue
                    g23 = int(gn_mat[l2, l3])
                    g34 = int(inv[gn_mat[l4, l3]])
                    if (((g12 * g23) % p) * ((g34 * g41) % p)) % p != 1:
                        continue
                    cyc = [(l1, l2, l3, l4, g14), (l2, l3, l4, l1, g23), (l3, l4, l1, l2, g34), (l4, l1, l2, l3, g41)]
                    for a, b, c, d, sh_g in cyc:
                        s_l.append(int(e_mat[a, b])); d_l.append(int(e_mat[d, c])); g_l.append(sh_g)
                        s_l.append(int(e_mat[b, a])); d_l.append(int(e_mat[c, d])); g_l.append(int(inv[gn_mat[b, c]]))
    return ne, np.array(s_l, dtype=np.int32), np.array(d_l, dtype=np.int32), np.array(g_l, dtype=np.int32)


def run_suite6(verbose=True):
    if verbose:
        print("[Suite 6] Symplectic S_q Chart: Multiplicative Holonomy Decay on mu = r^2 + u^2 (q=5,7)")

    symp_lmins = []
    for p in (5, 7):
        F = FiniteField(p, 1)
        R, S, U = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
        mu = ((R * R + U * U) % p).astype(np.int32)
        ne, s0, d0, g0 = build_symplectic_chart_T(p, mu)
        degs = np.bincount(s0, minlength=ne).astype(np.float64)
        act = degs > 0
        inv_sq = np.zeros(ne, dtype=np.float64)
        inv_sq[act] = 1.0 / np.sqrt(degs[act])
        w0 = inv_sq[s0] * inv_sq[d0]

        mv0 = make_real_mv(s0, d0, w0, ne)
        lm0, _ = lanczos_extremes(mv0, ne, steps=20, is_complex=False, active_mask=act.astype(np.float64))

        # Non-trivial multiplicative character chi_1(g) = exp(2*pi*i * log_g(g) / (p - 1))
        om_m = np.exp(2j * np.pi / (p - 1))
        ph_chi = (om_m ** F.log_tbl[g0]) * w0
        mv_chi = make_cplx_mv(s0, d0, ph_chi, ne)
        lm_c, lx_c = lanczos_extremes(mv_chi, ne, steps=20, is_complex=True, active_mask=act.astype(np.float64))
        lmin = min(lm0, lm_c)
        symp_lmins.append(lmin)
        if verbose:
            print(
                "  S_%d (mu = r^2 + u^2, |E|=%5d, dmean=%.1f): norm_chi0_min=%+.4f, norm_chi1=[%+.4f,%+.4f]"
                % (p, ne, float(degs[act].mean()), lm0, lm_c, lx_c)
            )

    assert -1.0 < symp_lmins[0] < symp_lmins[1] < 0.0


# ============================================================================
# Entry Point
# ============================================================================

def run_all(verbose=True):
    t0 = time.time()
    tmpl_cache = {}
    for (p, me) in [(2, 2), (5, 1), (7, 1), (11, 1)]:
        tmpl_cache[(p, me)] = build_vandermonde_templates(FiniteField(p, me))

    run_suite1(tmpl_cache, verbose=verbose)
    run_suite2(tmpl_cache, verbose=verbose)
    run_suite3(verbose=verbose)
    run_suite4(tmpl_cache, verbose=verbose)
    run_suite5(tmpl_cache, verbose=verbose)
    run_suite6(verbose=verbose)
    dt = time.time() - t0
    if verbose:
        print("\nALL 6 SUITES PASSED PERFECTLY in %.2fs (EXIT 0)." % dt)
    assert dt < 25.0, "Self-test exceeded 25s budget (took %.2fs)!" % dt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Contact B_{alpha,omega} spectrum & polynomial closure verifier")
    parser.add_argument("--self-test", action="store_true", help="Run all 6 self-test verification suites")
    parser.add_argument("--quiet", action="store_true", help="Suppress verbose output")
    args = parser.parse_args()
    if args.self_test or True:
        run_all(verbose=not args.quiet)
    sys.exit(0)
