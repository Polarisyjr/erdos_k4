# Round 9b common helpers: slope fields F_alpha = {L(a,b,alpha(a,b,e),d,e)} in K^4.
# Line L(a,b,c,d,e) = {(x, a x + b, c x + d, b x + e)}.
# Indexing (same as round 8):  point (x,y,z,w) -> ((x q + y) q + z) q + w ;
#                              line  (a,b,d,e) -> ((a q + b) q + d) q + e,  c = alpha(a,b,e).
# Fields: q prime, or q = 9 (F_3[i], element u + 3 v <-> u + v i), via round8_common.GF.
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402


def frob_power(F, a, k):
    r = 1
    for _ in range(k):
        r = int(F.M[r, a])
    return r


def alpha_table(q, kind, seed=1):
    """alpha : K^3 -> K as a (q,q,q) table indexed [a,b,e]."""
    F = GF(q)
    M, A = F.M, F.A
    rng = np.random.default_rng(1000 + seed)
    T = np.zeros((q, q, q), dtype=np.int64)
    if kind == "const":
        return T
    if kind == "rand":
        return rng.integers(0, q, size=(q, q, q))
    if kind == "fa":                       # alpha = f(a), f a random function K -> K (W_f host)
        f = rng.integers(0, q, size=q)
        T[:] = f[:, None, None]
        return T
    if kind == "k2":                       # two-valued, K2 type: 1 if a in {0,1} else 0
        T[0] = 1
        T[1] = 1
        return T
    if kind == "twoval":                   # random two-valued alpha in {0,1}
        return rng.integers(0, 2, size=(q, q, q))
    for a, b, e in itertools.product(range(q), repeat=3):
        if kind == "a2":
            v = M[a, a]
        elif kind == "a3":
            v = M[M[a, a], a]
        elif kind == "ab":
            v = M[a, b]
        elif kind == "b2":
            v = M[b, b]
        elif kind == "e":                  # K-affine, separable on every block
            v = e
        elif kind == "a2e":                # a^2 + e (polynomial, three variables)
            v = A[M[a, a], e]
        elif kind == "norm":               # a^{p+1}: image in F_p (only meaningful for q = p^2)
            v = frob_power(F, a, F.p + 1)
        else:
            raise ValueError(kind)
        T[a, b, e] = v
    return T


def alpha_perturbed(q, frac=0.1, seed=1):
    """v5 alpha = a^2 with a random fraction of entries replaced by random values."""
    F = GF(q)
    rng = np.random.default_rng(2000 + seed)
    T = np.zeros((q, q, q), dtype=np.int64)
    for a in range(q):
        T[a] = F.M[a, a]
    mask = rng.random((q, q, q)) < frac
    T[mask] = rng.integers(0, q, size=int(mask.sum()))
    return T


def get_alpha(q, kind, seed=1):
    if kind == "a2p":
        return alpha_perturbed(q, 0.1, seed)
    return alpha_table(q, kind, seed)


def slopefield(q, T):
    """Return LP (q^4 x q array: point of line l at time x) and meta (q^4 x 5: a,b,c,d,e)."""
    F = GF(q)
    A, M = F.A, F.M
    a, b, d, e = [g.ravel() for g in np.meshgrid(*[np.arange(q)] * 4, indexing="ij")]
    c = T[a, b, e]
    LP = np.zeros((q ** 4, q), dtype=np.int64)
    for x in range(q):
        y = A[M[a, x], b]
        z = A[M[c, x], d]
        w = A[M[b, x], e]
        LP[:, x] = ((x * q + y) * q + z) * q + w
    meta = np.stack([a, b, c, d, e], axis=1)
    return LP, meta


def write_inc(path, q, LP):
    with open(path, "w") as f:
        f.write(f"{q ** 4} {q ** 4} {q}\n")
        np.savetxt(f, LP, fmt="%d")


def seed_colouring(q, meta, kind):
    a = meta[:, 0]
    col = np.zeros(len(meta), dtype=np.int64)
    if kind == "slope0":       # red {a=0}, blue the rest (the v5 extremal construction)
        col[:] = 2
        col[a == 0] = 1
    elif kind == "k2":         # blue {a=0}, red the rest (round 8 K2 restricted to F_{alpha_k2})
        col[:] = 1
        col[a == 0] = 2
    elif kind == "none":
        pass
    else:
        raise ValueError(kind)
    return col


def point_lines(q, LP):
    """PL[p] = the q lines through point p (each point lies on exactly q lines of F_alpha)."""
    NP = q ** 4
    order = np.argsort(LP.ravel(), kind="stable")
    PL = (order // q).reshape(NP, q)
    return PL
