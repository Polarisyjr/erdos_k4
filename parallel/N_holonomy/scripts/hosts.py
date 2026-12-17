"""Host constructions (all over K = F_q, q odd prime, ambient K^4).

Every host here except `kdir_lines` is a "hyperplane host": a list of directions v (normalised:
first nonzero coordinate 1), a normal covector n_v with n_v(v) = 0 and an offset k_v; the host is
all lines of direction v inside H_v = {n_v(X) = k_v}  (q^2 lines per direction).
"""
import itertools
import numpy as np
from host_tool import affine_lines


def all_points(q, dim=4):
    return np.array(list(itertools.product(range(q), repeat=dim)), dtype=np.int64)


def proj_points(q, dim=4):
    """normalised representatives (first nonzero coordinate = 1) of the projective points."""
    P = all_points(q, dim)
    nz = P != 0
    first = np.argmax(nz, axis=1)
    ok = nz.any(axis=1) & (P[np.arange(len(P)), first] == 1)
    return P[ok]


def nonresidue(q):
    sq = {(x * x) % q for x in range(q)}
    return next(x for x in range(2, q) if x not in sq)


def gram_hyperbolic(q):
    """B for Q = x0 x1 + x2 x3."""
    G = np.zeros((4, 4), dtype=np.int64)
    G[0, 1] = G[1, 0] = G[2, 3] = G[3, 2] = 1
    return G


def gram_elliptic(q):
    """B for Q = x0 x1 + x2^2 - n x3^2, n a non-residue (anisotropic binary form N)."""
    n = nonresidue(q)
    G = np.zeros((4, 4), dtype=np.int64)
    G[0, 1] = G[1, 0] = 1
    G[2, 2] = 2
    G[3, 3] = (-2 * n) % q
    return G


def quadric_directions(q, G):
    P = proj_points(q)
    twoQ = np.einsum('ni,ij,nj->n', P, G, P) % q          # B(a,a) = 2 Q(a)
    return P[twoQ == 0]


def symplectic_J(q):
    """omega(X,Y) = x0 y1 - x1 y0 + x2 y3 - x3 y2 = X^T J Y."""
    J = np.zeros((4, 4), dtype=np.int64)
    J[0, 1] = 1; J[1, 0] = q - 1; J[2, 3] = 1; J[3, 2] = q - 1
    return J


def hyperplane_host(q, dirs, normals, ks, drop_origin_lines=False):
    """all lines of direction dirs[i] inside {normals[i].X = ks[i]}.
    returns (lines (n,q) point ids, cls (n,) direction index, bases (n,4))."""
    dirs = np.asarray(dirs, dtype=np.int64) % q
    normals = np.asarray(normals, dtype=np.int64) % q
    ks = np.asarray(ks, dtype=np.int64) % q
    assert ((dirs * normals).sum(1) % q == 0).all(), 'need n_v(v) = 0'
    X = all_points(q)
    bases, dd, cls = [], [], []
    for i, (v, nv, k) in enumerate(zip(dirs, normals, ks)):
        p = int(np.argmax(v != 0))
        sel = X[(X[:, p] == 0) & ((X @ nv) % q == k)]
        if drop_origin_lines:
            sel = sel[(sel != 0).any(axis=1)]             # base with X[p]=0 is 0 iff the line passes through 0
        bases.append(sel); dd.append(np.repeat(v[None, :], len(sel), 0)); cls.append(np.full(len(sel), i))
    bases = np.concatenate(bases); dd = np.concatenate(dd); cls = np.concatenate(cls)
    return affine_lines(q, bases, dd), cls, bases


def quadric_host(q, kind, k_of, seed=0):
    """tangent-hyperplane host on the quadric.  k_of: 'random' | 'zero' | 'Bc' | '01'."""
    G = gram_hyperbolic(q) if kind == 'hyp' else gram_elliptic(q)
    D = quadric_directions(q, G)
    N = (D @ G) % q                                       # n_a = B(a, .)
    rng = np.random.default_rng(seed)
    if k_of == 'random':
        ks = rng.integers(0, q, len(D))
    elif k_of == 'zero':
        ks = np.zeros(len(D), dtype=np.int64)
    elif k_of == 'Bc':
        c = rng.integers(0, q, 4)
        while not c.any():
            c = rng.integers(0, q, 4)
        ks = (N @ c) % q
    elif k_of == '01':
        ks = rng.integers(0, 2, len(D))
    else:
        raise ValueError(k_of)
    return D, N, ks


def typeA_directions(q, kind, seed=0):
    """q^2 directions.  'random' subset of all projective points, or graph surface (1,a,b,g(a,b))."""
    rng = np.random.default_rng(seed)
    if kind == 'random':
        P = proj_points(q)
        return P[np.sort(rng.choice(len(P), q * q, replace=False))]
    a = np.repeat(np.arange(q), q); b = np.tile(np.arange(q), q)
    g = {
        'g_random': lambda: rng.integers(0, q, q * q),
        'a^2+b^2': lambda: (a * a + b * b) % q,
        'a*b': lambda: (a * b) % q,
        'a^2': lambda: (a * a) % q,
        'a^3+b^2': lambda: (a ** 3 + b * b) % q,
        'zero': lambda: np.zeros(q * q, dtype=np.int64),
    }[kind]()
    return np.stack([np.ones(q * q, dtype=np.int64), a, b, g], axis=1)


def typeA_host(q, kind, seed=0):
    D = typeA_directions(q, kind, seed)
    N = (D @ symplectic_J(q)) % q                         # n_v = omega(v, .)
    return D, N, np.zeros(len(D), dtype=np.int64)


def kdir_lines(q, alpha):
    """the host of kdir_collision_spectrum.py: L(a,b,d,e) = {(x, a x + b, alpha(a,b) x + d, b x + e)}."""
    alpha = np.asarray(alpha, dtype=np.int64).reshape(q, q)
    a, b, d, e = [z.ravel() for z in np.meshgrid(*[np.arange(q)] * 4, indexing='ij')]
    al = alpha[a, b]
    bases = np.stack([np.zeros_like(a), b, d, e], axis=1)
    dirs = np.stack([np.ones_like(a), a, al, b], axis=1)
    return affine_lines(q, bases, dirs)


def kdir_as_hyperplane_host(q, alpha):
    """same host as (dirs, normals, ks): direction (1,a,alpha,b), hyperplane y = a x + b."""
    alpha = np.asarray(alpha, dtype=np.int64).reshape(q * q)
    a = np.repeat(np.arange(q), q); b = np.tile(np.arange(q), q)
    D = np.stack([np.ones(q * q, dtype=np.int64), a, alpha, b], axis=1)
    N = np.stack([(-a) % q, np.ones(q * q, dtype=np.int64), np.zeros(q * q, dtype=np.int64), np.zeros(q * q, dtype=np.int64)], axis=1)
    return D, N, b.copy()
