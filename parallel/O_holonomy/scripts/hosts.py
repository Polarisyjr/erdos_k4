"""Surface hosts and the line-bundle connection T_ac : Lambda_a -> Lambda_c.

A host = list of directions a (vectors in F_p^4), normals N_a (N_a . a = 0), offsets k_a.
Lines of direction a live in H_a = {X : N_a . X = k_a}; Lambda_a = H_a / K a  (affine plane).
T_ac(l) = the c-line through l cap H_c  (defined when N_c . a != 0).
Affine maps on K^2 are stored as 3x3 integer matrices [[A, b],[0,0,1]] mod p.
"""
import numpy as np, itertools, random

def inv(x, p):
    return pow(int(x) % p, p - 2, p)

def nullspace_basis(n, p):
    """basis of {x : n.x = 0} (3 vectors) for nonzero n in F_p^4"""
    n = [int(t) % p for t in n]
    j = next(i for i in range(4) if n[i])
    basis = []
    for i in range(4):
        if i == j: continue
        v = [0]*4; v[i] = 1; v[j] = (-n[i] * inv(n[j], p)) % p
        basis.append(v)
    return np.array(basis, dtype=np.int64)

def solve_mod(M, rhs, p):
    """solve M x = rhs (M 4x4 invertible mod p) by Gauss"""
    M = [list(map(int, r)) + [int(rhs[i])] for i, r in enumerate(M)]
    n = 4
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] % p)
        M[c], M[piv] = M[piv], M[c]
        iv = inv(M[c][c], p)
        M[c] = [(x*iv) % p for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] % p:
                f = M[r][c]
                M[r] = [(x - f*y) % p for x, y in zip(M[r], M[c])]
    return np.array([M[r][n] for r in range(n)], dtype=np.int64)

def matinv4(M, p):
    cols = [solve_mod(M, np.eye(4, dtype=np.int64)[:, i], p) for i in range(4)]
    return np.array(cols, dtype=np.int64).T % p

class Host:
    def __init__(self, p, D, N, k, name=""):
        self.p, self.name = p, name
        self.D = np.array(D, dtype=np.int64) % p
        self.N = np.array(N, dtype=np.int64) % p
        self.k = np.array(k, dtype=np.int64) % p
        assert np.all((self.N * self.D).sum(1) % p == 0)
        self.m = len(self.D)
        self._frames()

    def _frames(self):
        p = self.p
        self.E = []   # (e1, e2) complement of a in W_a
        self.O = []   # base point in H_a
        self.Minv = []
        for a, n, k in zip(self.D, self.N, self.k):
            B = nullspace_basis(n, p)          # 3 vectors spanning W_a
            # pick e1,e2 among B so that {a,e1,e2} independent
            for i, j in itertools.combinations(range(3), 2):
                M = np.array([a, B[i], B[j]])
                if np.linalg.matrix_rank(M.astype(float)) == 3 and rank_mod(M, p) == 3:
                    e1, e2 = B[i], B[j]; break
            jn = next(i for i in range(4) if n[i] % p)
            O = np.zeros(4, dtype=np.int64); O[jn] = (k * inv(n[jn], p)) % p
            u = np.zeros(4, dtype=np.int64); u[jn] = 1      # N.u != 0
            M = np.array([e1, e2, a, u]).T % p
            self.E.append((e1, e2)); self.O.append(O); self.Minv.append(matinv4(M, p))

    def point(self, ai, y):
        e1, e2 = self.E[ai]
        return (self.O[ai] + y[0]*e1 + y[1]*e2) % self.p

    def coords(self, ci, X):
        z = self.Minv[ci] @ ((X - self.O[ci]) % self.p) % self.p
        assert z[3] == 0
        return z[:2]

    def T(self, ai, ci):
        """affine 3x3 matrix of T_ac, or None if a parallel to H_c"""
        p = self.p
        a = self.D[ai]; nc = self.N[ci]
        den = int(nc @ a) % p
        if den == 0 or ai == ci or int(self.N[ai] @ self.D[ci]) % p == 0: return None
        idn = inv(den, p)
        imgs = []
        for y in ((0, 0), (1, 0), (0, 1)):
            X0 = self.point(ai, y)
            t = ((self.k[ci] - nc @ X0) * idn) % p
            X = (X0 + t * a) % p
            imgs.append(self.coords(ci, X))
        b = imgs[0]; A = np.array([(imgs[1]-b) % p, (imgs[2]-b) % p]).T
        M = np.eye(3, dtype=np.int64); M[:2, :2] = A; M[:2, 2] = b
        return M % p

    def all_T(self):
        m, p = self.m, self.p
        T = np.zeros((m, m, 3, 3), dtype=np.int64); ok = np.zeros((m, m), bool)
        for i in range(m):
            for j in range(m):
                M = self.T(i, j)
                if M is not None: T[i, j] = M; ok[i, j] = True
        self.Tall, self.ok = T, ok
        return T, ok

def rank_mod(M, p):
    M = [list(map(int, r)) for r in M]; r = 0
    rows, cols = len(M), len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        iv = inv(M[r][c], p); M[r] = [(x*iv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f*y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r

def norm_dir(v, p):
    v = [int(t) % p for t in v]
    j = next(i for i in range(4) if v[i]); iv = inv(v[j], p)
    return tuple((t*iv) % p for t in v)

def proj_points(p):
    out = set()
    for v in itertools.product(range(p), repeat=4):
        if any(v): out.add(norm_dir(v, p))
    return sorted(out)

# ---------------- host constructors ----------------
def quadric_split(p, rng, koff="random", X0=None):
    Bm = np.array([[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]])  # Q = x1x4 - x2x3
    D = [v for v in proj_points(p) if (v[0]*v[3] - v[1]*v[2]) % p == 0]
    N = [(Bm @ np.array(v)) % p for v in D]
    if koff == "random": k = [rng.randrange(p) for _ in D]
    else: k = [int(n @ X0) % p for n in N]
    return Host(p, D, N, k, f"quadric_split_k{koff}")

def quadric_elliptic(p, rng):
    eps = next(e for e in range(2, p) if pow(e, (p-1)//2, p) == p-1)
    Bm = np.array([[0,0,0,1],[0,2,0,0],[0,0,-2*eps,0],[1,0,0,0]])  # Q = x1x4 + x2^2 - eps x3^2
    D = [v for v in proj_points(p) if (v[0]*v[3] + v[1]**2 - eps*v[2]**2) % p == 0]
    N = [(Bm @ np.array(v)) % p for v in D]
    k = [rng.randrange(p) for _ in D]
    return Host(p, D, N, k, "quadric_elliptic")

def graph_dirs(p, alpha):
    return [(1, a, alpha(a, b) % p, b) for a in range(p) for b in range(p)]

def Kq_falpha(p, alpha, name="Kq_Falpha"):
    D = graph_dirs(p, alpha)
    N = [(-d[1] % p, 1, 0, 0) for d in D]
    k = [d[3] for d in D]
    return Host(p, D, N, k, name)

J4 = np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])   # Omega(x,y)=x^T J y
def sympl(p, alpha, rng, koff="random", X0=None, name="sympl"):
    D = graph_dirs(p, alpha)
    N = [(-(J4 @ np.array(d))) % p for d in D]   # N_a . X = Omega(a, X) -> N_a = J^T a = -J a
    if koff == "random": k = [rng.randrange(p) for _ in D]
    else: k = [int(n @ X0) % p for n in N]
    return Host(p, D, N, k, name + f"_k{koff}")

def generic(p, alpha, rng, name="generic"):
    D = graph_dirs(p, alpha); N = []
    for d in D:
        B = nullspace_basis(d, p)    # vectors orthogonal (dot) to d
        while True:
            c = [rng.randrange(p) for _ in range(3)]
            n = (np.array(c) @ B) % p
            if n.any(): break
        N.append(n)
    k = [rng.randrange(p) for _ in D]
    return Host(p, D, N, k, name)

def pencil_host(p, alpha, rng, name="pencil_rank2"):
    """normals in a fixed pencil span(phi1, phi2) but NOT alternating: N_a = (x,y,0,0) with x a1+y a2=0,
       i.e. the K_q normal; offsets random (K_q with arbitrary offsets k)"""
    D = graph_dirs(p, alpha)
    N = [(-d[1] % p, 1, 0, 0) for d in D]
    k = [rng.randrange(p) for _ in D]
    return Host(p, D, N, k, name)
