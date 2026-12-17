# G_ls2: independent re-verification of the Frobenius LS2 counterexample
# (proofs/conlon_ls2_frobenius_and_turns.md §2), written from scratch.
# Field GF(p^2) = F_p[g]/(g^2 - n), n a non-square mod p; element a + b g encoded a + p*b.
# Local data at the origin: b0(s) = s^p, lambda(u,r,s) = R^p + c s^p, R = 1/(u r),
# B = b0(s) - r*lambda (height slope of the second line W(m, r, -r u), m = s - r/u).
# Check 1 (K^4, no use of the 10a matching formulas): every far point of every lifted second line,
#   (x, m x + r, b0(s) u + B (x - u), r x - r u), x != u, is distinct.
# Check 2: B agrees with the global alpha = (1 - c b)(a - b^2/e)^p + b/e^p on the second line.
# Check 3: exact affine agreement at the root star and at every fold point (s,u) (table over m,
#   value b0(s) at m = s).
import sys, itertools
import numpy as np


class GFp2:
    def __init__(self, p):
        self.p = p; q = p * p; self.q = q
        n = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
        self.n = n
        A = np.zeros((q, q), dtype=np.int64); M = np.zeros((q, q), dtype=np.int64)
        for x in range(q):
            a1, b1 = x % p, x // p
            for y in range(q):
                a2, b2 = y % p, y // p
                A[x, y] = (a1 + a2) % p + p * ((b1 + b2) % p)
                M[x, y] = (a1 * a2 + n * b1 * b2) % p + p * ((a1 * b2 + a2 * b1) % p)
        self.A, self.M = A, M
        self.neg = np.array([int(np.where(A[x] == 0)[0][0]) for x in range(q)])
        self.inv = np.zeros(q, dtype=np.int64)
        for x in range(1, q):
            self.inv[x] = int(np.where(M[x] == 1)[0][0])
        fr = np.zeros(q, dtype=np.int64)
        for x in range(q):
            y = 1
            for _ in range(p):
                y = M[y, x]
            fr[x] = y
        self.frob = fr

    def sub(self, a, b): return self.A[a, self.neg[b]]


def main(p):
    F = GFp2(p); q = F.q; A, M, neg, inv, fr = F.A, F.M, F.neg, F.inv, F.frob
    sub = F.sub
    img = set(int(sub(h, fr[M[h, h]])) for h in range(q))      # {h - h^{2p}}
    c = next(x for x in range(q) if x not in img)
    b0 = fr.copy()
    nz = range(1, q)
    # vertices
    rows = []
    for u in nz:
        for r in nz:
            R = inv[M[u, r]]
            for s in range(q):
                lam = A[fr[R], M[c, fr[s]]]
                B = sub(b0[s], M[r, lam])
                m = sub(s, M[r, inv[u]])
                rows.append((u, r, s, m, B, lam))
    rows = np.array(rows, dtype=np.int64)
    # Check 2: global alpha
    bad_alpha = 0
    for (u, r, s, m, B, lam) in rows[:: max(1, len(rows) // 20000)]:
        e = neg[M[r, u]]
        a_minus = sub(m, M[M[r, r], inv[e]])
        al = A[M[sub(1, M[c, r]), fr[a_minus]], M[r, inv[fr[e]]]]
        bad_alpha += int(al != B)
    # Check 1: far points
    xs = np.arange(q)
    pts = []
    for (u, r, s, m, B, lam) in rows:
        xx = xs[xs != u]
        y = A[M[m, xx], r]
        z = A[M[b0[s], u], M[B, sub(xx, u)]]
        w = sub(M[r, xx], M[r, u])
        pts.append(((xx * q + y) * q + z) * q + w)
    pts = np.concatenate(pts)
    ndist = len(np.unique(pts))
    # Check 3: affine agreement
    def max_aff(ms, vals):
        best = 0
        for beta in range(q):
            d = sub(np.array(vals), M[beta, np.array(ms)])
            best = max(best, np.bincount(d, minlength=q).max())
        return best
    root = max_aff(list(range(q)), [b0[s] for s in range(q)])
    worst = 0
    by_fold = {}
    for (u, r, s, m, B, lam) in rows:
        by_fold.setdefault((s, u), ([s], [b0[s]]))
        by_fold[(s, u)][0].append(m); by_fold[(s, u)][1].append(B)
    for key, (ms, vals) in by_fold.items():
        worst = max(worst, max_aff(ms, vals))
    print(f"q={q}=p^2 (p={p}, g^2={F.n}); c={c} not in {{h-h^(2p)}}; vertices={len(rows)}; "
          f"far points={len(pts)} distinct={ndist} collisions={len(pts)-ndist}; "
          f"alpha mismatches(sampled)={bad_alpha}; root affine agreement={root}; "
          f"max fold-point affine agreement={worst} over {len(by_fold)} fold points (|M_P|+1={q})")


if __name__ == "__main__":
    for p in map(int, sys.argv[1:]):
        main(p)
