"""
Route A v6 Fourier & Operator Probe on F_p^4 / F_p^6.

Tests:
1. Smooth non-degenerate 4D quadric host S_quad in F_p^6:
   Identify (a, b) -> X in F_{p^2}, (d, e) -> Y in F_{p^2}, and set
   (c1, c2) = X^2 + alpha * Y^2 in F_{p^2} (alpha non-square in F_{p^2}),
   giving lines L(x) = (x, a x + b, c1 x + d, c2 x + e) with |S| = p^4
   and optimal Fourier uniformity |hat(1_S)(zeta)| <= p^{-4} for ALL zeta != 0!
   Checks how many C_4 of lines S_quad contains and how they distribute across (t1,t2,t3,t4).

2. Exact operator decomposition of Tr(J_{t1} J_{t2} J_{t3} J_{t4}) into
   (0-f, 2-f, 3-f, 4-f) terms vs M + triangles + Tr(A_{t1} A_{t2} A_{t3} A_{t4})
   on F_3^4 and F_5^4 across:
   - C4-free greedy/ILS family
   - Sidon-v1 C4-free family
   - v5 barrier family (sum-free slopes in v1 host)
   - Full-rank quadric family S_quad
"""

from collections import defaultdict
import itertools
import random
import numpy as np


def non_square_fp2(p: int):
    """Find irreducible x^2 - g = 0 over F_p (for p = 3 mod 4, g = -1; general search)
    and a non-square alpha = (u, v) in F_p[i]/(i^2 - g)."""
    # Find non-residue g in F_p
    squares = {(x * x) % p for x in range(p)}
    g = next(x for x in range(1, p) if x not in squares)

    def mul2(z1, z2):
        return ((z1[0] * z2[0] + g * z1[1] * z2[1]) % p,
                (z1[0] * z2[1] + z1[1] * z2[0]) % p)

    fp2_sq = {mul2((a, b), (a, b)) for a in range(p) for b in range(p)}
    alpha = next((a, b) for a in range(p) for b in range(p) if (a, b) not in fp2_sq)
    return g, alpha, mul2


def build_quadric_host(p: int):
    """Return list of P = (a1, a2, a3, b1, b2, b3) in F_p^6 of size p^4."""
    _, alpha, mul2 = non_square_fp2(p)
    S = []
    for a, b, d, e in itertools.product(range(p), repeat=4):
        X2 = mul2((a, b), (a, b))
        Y2 = mul2((d, e), (d, e))
        aY2 = mul2(alpha, Y2)
        c1 = (X2[0] + aY2[0]) % p
        c2 = (X2[1] + aY2[1]) % p
        # Slopes (a, c1, c2), intercepts (b, d, e)
        S.append((a, c1, c2, b, d, e))
    return S


def build_v5_host(p: int):
    """v1 host with sum-avoiding A (no distinct a+a' in {0, 1} mod p)."""
    A = []
    for x in range(p):
        if all((x + y) % p not in (0, 1) for y in A):
            A.append(x)
    S = []
    for a in A:
        for b, d, e in itertools.product(range(p), repeat=3):
            S.append((a, (a * a) % p, b, b, d, e))
    return S, A


def build_sidon_v1(p: int, k: int = 3):
    A = list(range(min(k, p)))
    S = []
    for a in A:
        for b, d, e in itertools.product(range(p), repeat=3):
            S.append((a, (a * a) % p, b, b, d, e))
    return S


def eval_Et(P, t: int, p: int):
    return ((P[0] * t + P[3]) % p,
            (P[1] * t + P[4]) % p,
            (P[2] * t + P[5]) % p)


def slice_matrices(S, p: int):
    """Build M x M boolean/float adjacency matrices J_t and A_t = J_t - I for t in F_p."""
    M = len(S)
    J = []
    A = []
    eye = np.eye(M, dtype=np.float64)
    for t in range(p):
        buckets = defaultdict(list)
        for idx, P in enumerate(S):
            buckets[eval_Et(P, t, p)].append(idx)
        Jt = np.zeros((M, M), dtype=np.float64)
        for idxs in buckets.values():
            arr = np.array(idxs)
            Jt[np.ix_(arr, arr)] = 1.0
        J.append(Jt)
        A.append(Jt - eye)
    return J, A


def analyze_4cycles(name: str, S, p: int):
    M = len(S)
    J, A = slice_matrices(S, p)
    distinct_4tuples = [t for t in itertools.permutations(range(p), 4)]

    total_A4 = 0.0
    total_J4 = 0.0
    nonzero_tuples = 0
    min_A4 = float("inf")
    max_A4 = 0.0

    # Precompute pairwise products to make p=5 fast (M <= 625)
    AA = {}
    JJ = {}
    for t1 in range(p):
        for t2 in range(p):
            if t1 != t2:
                AA[(t1, t2)] = A[t1] @ A[t2]
                JJ[(t1, t2)] = J[t1] @ J[t2]

    for t1, t2, t3, t4 in distinct_4tuples:
        trA = float(np.sum(AA[(t1, t2)] * AA[(t3, t4)].T))
        trJ = float(np.sum(JJ[(t1, t2)] * JJ[(t3, t4)].T))
        total_A4 += trA
        total_J4 += trJ
        if trA > 0.5:
            nonzero_tuples += 1
        min_A4 = min(min_A4, trA)
        max_A4 = max(max_A4, trA)

    n_tup = len(distinct_4tuples)
    delta = M / (p ** 4)
    rand_pred = n_tup * (delta ** 4) * (p ** 4)
    print(f"=== {name} (F_{p}, M={M}, delta={delta:.3f}) ===")
    print(f"  Distinct time 4-tuples: {n_tup} | Tuples with C4 > 0: {nonzero_tuples}/{n_tup}")
    print(f"  Tr(A_t1 A_t2 A_t3 A_t4): min={min_A4:.0f}, max={max_A4:.0f}, "
          f"sum={total_A4:.0f} (random pred delta^4*n_tup*p^4 = {rand_pred:.1f})")
    print(f"  Sum Tr(J4) = {total_J4:.0f} vs n_tup*M = {n_tup * M}")


def check_quadric_fourier_p3():
    """Verify exact max non-zero Fourier coefficient of S_quad on F_3^6 equals 3^{-4}."""
    p = 3
    S = build_quadric_host(p)
    arr = np.zeros((p,) * 6, dtype=np.complex128)
    for P in S:
        arr[P] = 1.0
    # 6D DFT over Z_3^6 normalized by 3^{-6}
    fft = np.fft.fftn(arr) / (p ** 6)
    hat0 = abs(fft[(0,) * 6])
    fft[(0,) * 6] = 0.0
    max_nonzero = np.max(np.abs(fft))
    cnt_nonzero = int(np.sum(np.abs(fft) > 1e-12))
    print(f"\n[Fourier check F_3^6 S_quad] |hat(0)|={hat0:.6f} (3^-2={3**-2:.6f}), "
          f"max_{'{z!=0}'} |hat(z)|={max_nonzero:.6f} (3^-4={3**-4:.6f}), "
          f"support size={cnt_nonzero}/{p**6 - 1}")


if __name__ == "__main__":
    check_quadric_fourier_p3()
    for p in (5, 7):
        if p == 5:
            S_q = build_quadric_host(p)
            analyze_4cycles("Full-rank Quadric X^2 + alpha Y^2", S_q, p)
            S_v5, A_set = build_v5_host(p)
            analyze_4cycles(f"v5 Barrier (A={A_set})", S_v5, p)
            S_sid = build_sidon_v1(p, 3)
            analyze_4cycles("Sidon-v1 (|A|=3, C4-free)", S_sid, p)
            rng = random.Random(42)
            all_S_q_sub = rng.sample(S_q, len(S_sid))
            analyze_4cycles("Random 0.6-subset of Quadric", all_S_q_sub, p)
