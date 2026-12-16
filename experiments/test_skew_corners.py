"""Test whether v4 barrier and 4D linear subspaces fail single-slice-pair (0,1) skew-corner disjointness."""
import itertools
import sys
sys.path.insert(0, "/mnt/raid0/Jirong/icml/erdos-girth-k4/experiments")
from v6_fourier_probe import slice_matrices, eval_Et
import numpy as np


def build_v4_example(p: int):
    # P = (a, ab+de, b; b, d, e) -> slopes (a, ab+de, b), intercepts (b, d, e)
    S = []
    for a, b, d, e in itertools.product(range(p), repeat=4):
        if b == 0 or d == 0 or (a + b + d - e + 1) % p == 0:
            continue
        S.append((a, (a * b + d * e) % p, b, b, d, e))
    return S


def build_4d_subspace(p: int):
    # Generic 4D subspace of F_p^6: e.g. a3 = a1 + b2, b3 = a2 + 2*b1
    S = []
    for a1, a2, b1, b2 in itertools.product(range(p), repeat=4):
        a3 = (a1 + b2) % p
        b3 = (a2 + 2 * b1) % p
        S.append((a1, a2, a3, b1, b2, b3))
    return S


def check_slice01(name: str, S, p: int):
    _, A = slice_matrices(S, p)
    # Fix t1 = 0, t3 = 1; sum Tr(A_0 A_{t2} A_1 A_{t4}) over distinct t2 != t4 in F_p \ {0, 1}
    others = [t for t in range(p) if t not in (0, 1)]
    A0_At = {t: A[0] @ A[t] for t in others}
    A1_At = {t: A[1] @ A[t] for t in others}
    tot_01 = 0.0
    for t2 in others:
        for t4 in others:
            if t2 == t4:
                continue
            # Tr(A_0 A_{t2} A_1 A_{t4}) = sum_{i,j} (A_0 A_{t2})_{i,j} (A_1 A_{t4})_{j,i}
            tot_01 += float(np.sum(A0_At[t2] * A1_At[t4].T))
    # Also check ALL distinct 4-tuples
    tot_all = 0.0
    for t1, t2, t3, t4 in itertools.permutations(range(p), 4):
        tot_all += float(np.sum((A[t1] @ A[t2]) * (A[t3] @ A[t4]).T))
    print(f"{name:28s} (p={p}, M={len(S):4d}) | slice-(0,1) distinct-time C4s = {tot_01:8.0f} | all distinct-time C4s = {tot_all:9.0f}")


if __name__ == "__main__":
    for p in (5, 7):
        check_slice01("v4 Barrier (ab+de)", build_v4_example(p), p)
        check_slice01("4D Linear Subspace", build_4d_subspace(p), p)
