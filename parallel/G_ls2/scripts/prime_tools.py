# G_ls2 tools for PRIME q.  Vertex v=(u,r,s), u,r in K^*, s in K.  Coordinates x=1/u, R=1/(u r).
# lam: array indexed [u,r,s] (u,r in 1..q-1), b0: array [s].
# (a) K^4 build: lifted second line of v passes through Ptilde=(u, s u, b0(s) u, 0) with
#     slope B = b0(s) - r*lam; far points x != u.  Two U-vertices with different s conflict iff
#     they share a far point.  (Independent of the 10a delta/gamma formulas.)
# (b) translation form: conflict iff s!=s' and with D=s'-s, X=x'-x:
#     D*(R'-R) = X^2  and  D*(lam'-lam) = X*(b0(s')-b0(s)),  plus r != r' when X != 0.
# (c) fold-point affine agreement A_P on {s} u M_P (m = s - r/u, value B; value b0(s) at m=s).
import itertools
import numpy as np


def inv_table(q):
    inv = np.zeros(q, dtype=np.int64)
    for a in range(1, q):
        inv[a] = pow(a, q - 2, q)
    return inv


def far_point_pairs(q, b0, lam, U):
    """return set of unordered conflicting vertex pairs (different s) found in K^4"""
    inv = inv_table(q)
    owner = {}
    bad = set()
    for (u, r, s) in U:
        m = (s - r * inv[u]) % q
        B = (b0[s] - r * lam[u, r, s]) % q
        for x in range(q):
            if x == u:
                continue
            pt = (x, (m * x + r) % q, (b0[s] * u + B * (x - u)) % q, (r * x - r * u) % q)
            if pt in owner:
                for w in owner[pt]:
                    if w[2] != s:
                        bad.add(frozenset([w, (u, r, s)]))
                owner[pt].append((u, r, s))
            else:
                owner[pt] = [(u, r, s)]
    return bad


def translation_pairs(q, b0, lam, U):
    inv = inv_table(q)
    Ul = list(U)
    bad = set()
    for i in range(len(Ul)):
        u, r, s = Ul[i]
        x, R = inv[u], inv[u * r % q]
        for j in range(i + 1, len(Ul)):
            u2, r2, s2 = Ul[j]
            if s2 == s:
                continue
            x2, R2 = inv[u2], inv[u2 * r2 % q]
            D, X = (s2 - s) % q, (x2 - x) % q
            if (D * (R2 - R) - X * X) % q:
                continue
            if (D * (lam[u2, r2, s2] - lam[u, r, s]) - X * (b0[s2] - b0[s])) % q:
                continue
            if X != 0 and r == r2:
                continue
            bad.add(frozenset([(u, r, s), (u2, r2, s2)]))
    return bad


def affine_agreement(q, pts):
    """max number of (m, val) pairs lying on a non-vertical line"""
    ms = np.array([p[0] for p in pts]); vs = np.array([p[1] for p in pts])
    best = 0
    for beta in range(q):
        d = (vs - beta * ms) % q
        best = max(best, int(np.bincount(d, minlength=q).max()))
    return best


def fold_agreements(q, b0, lam, U):
    inv = inv_table(q)
    folds = {}
    for (u, r, s) in U:
        m = (s - r * inv[u]) % q
        B = (b0[s] - r * lam[u, r, s]) % q
        folds.setdefault((s, u), [(s, int(b0[s]))]).append((int(m), int(B)))
    return {P: (affine_agreement(q, pts), len(pts) - 1) for P, pts in folds.items()}
