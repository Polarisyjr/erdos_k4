# Round 11b common helpers (written from scratch; imports nothing from earlier rounds).
#   * GF(q) for any prime power q (incl. characteristic 2), lookup tables.
#   * Heisenberg base-point translations tau_{X0} acting on Wenger line parameters (a,b,e),
#     derived from T(x,y,w) = (x-x0, y-y0, w - y0*x + x0*y - w0) and checked on points.
#   * homogeneity test  alpha o tau - alpha in span{1,a,b}.
#   * local graph G_{X0}[alpha] built straight from the definition in K^4
#     (vertices (l, P, L): l through X0, P in l minus X0, L through P, L != l;
#      edge iff l != l' and the far-end sets L - P, L' - P' meet).
#   * exact maximum independent set by MILP (scipy/HiGHS), with clique constraints.
import itertools
import numpy as np


def _is_prime(n):
    return n >= 2 and all(n % d for d in range(2, int(n ** 0.5) + 1))


def _factor_pp(q):
    for p in range(2, q + 1):
        if q % p == 0:
            r, t = 0, q
            while t % p == 0:
                t //= p
                r += 1
            assert t == 1, "q must be a prime power"
            return p, r


class GF:
    """GF(q), elements 0..q-1 = coefficient vectors base p of polynomials mod an irreducible."""

    def __init__(self, q):
        p, r = _factor_pp(q)
        self.q, self.p, self.r = q, p, r
        if r == 1:
            A = (np.add.outer(np.arange(q), np.arange(q)) % q).astype(np.int64)
            M = (np.multiply.outer(np.arange(q), np.arange(q)) % q).astype(np.int64)
        else:
            # find monic irreducible of degree r over F_p (brute force: no roots in any extension
            # checked by testing that x^(p^r) = x mod f and gcd conditions -- simpler: test that
            # the multiplication table gives a field, i.e. every nonzero element is invertible)
            def digits(a):
                return [(a // p ** i) % p for i in range(r)]

            def num(d):
                return sum(int(c) * p ** i for i, c in enumerate(d))
            for tail in itertools.product(range(p), repeat=r):
                f = list(tail)  # x^r = -(f0 + f1 x + ...)
                if f[0] == 0:
                    continue

                def mulpoly(a, b, f=f):
                    da, db = digits(a), digits(b)
                    prod = [0] * (2 * r - 1)
                    for i in range(r):
                        for j in range(r):
                            prod[i + j] = (prod[i + j] + da[i] * db[j]) % p
                    for k in range(2 * r - 2, r - 1, -1):
                        c = prod[k]
                        if c:
                            prod[k] = 0
                            for i in range(r):
                                prod[k - r + i] = (prod[k - r + i] - c * f[i]) % p
                    return num(prod[:r])
                M = np.array([[mulpoly(a, b) for b in range(q)] for a in range(q)], dtype=np.int64)
                if all((M[a, 1:] == 1).any() for a in range(1, q)):
                    break
            A = np.array([[num([(x + y) % p for x, y in zip(digits(a), digits(b))]) for b in range(q)]
                          for a in range(q)], dtype=np.int64)
        self.A, self.M = A, M
        self.neg = np.array([int(np.where(A[a] == 0)[0][0]) for a in range(q)])
        self.inv = np.zeros(q, dtype=np.int64)
        for a in range(1, q):
            self.inv[a] = int(np.where(M[a] == 1)[0][0])
        self.S = A[:, self.neg]  # S[a,b] = a - b
        self.D = np.zeros((q, q), dtype=np.int64)  # D[a,b] = a / b (b != 0)
        for b in range(1, q):
            self.D[:, b] = M[:, self.inv[b]]
        self.two = int(A[1, 1])

    def pw(self, a, k):
        out = 1
        for _ in range(k):
            out = int(self.M[out, a])
        return out

    def fp_basis(self):
        """an F_p-basis of K (as ints): 1, w, w^2, ... where w = generator index p"""
        return [self.p ** i for i in range(self.r)]


# ---------------------------------------------------------------- Heisenberg translations
def tau_params(F, x0, y0, w0):
    """tau_{X0}: (a,b,e) -> (a, b + a x0 - y0, e + x0(2b + a x0 - y0) - w0) as index arrays."""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    a = np.arange(q)[:, None, None] * np.ones((1, q, q), dtype=np.int64)
    b = np.arange(q)[None, :, None] * np.ones((q, 1, q), dtype=np.int64)
    e = np.arange(q)[None, None, :] * np.ones((q, q, 1), dtype=np.int64)
    b2 = A[A[b, M[a, x0]], neg[y0]]
    t = A[A[A[b, b], M[a, x0]], neg[y0]]
    e2 = A[A[e, M[x0, t]], neg[w0]]
    return a, b2, e2


def tau_points_check(F, trials=50, seed=0):
    """check the (a,b,e) formula against T(x,y,w) = (x-x0, y-y0, w-y0 x+x0 y-w0) on points."""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    rng = np.random.default_rng(seed)
    bad = 0
    for _ in range(trials):
        x0, y0, w0 = (int(v) for v in rng.integers(0, q, 3))
        ta, tb, te = tau_params(F, x0, y0, w0)
        for (a, b, e) in rng.integers(0, q, (20, 3)):
            for x in range(q):
                y, w = A[M[a, x], b], A[M[b, x], e]
                X = A[x, neg[x0]]
                Y = A[y, neg[y0]]
                Wt = A[A[A[w, neg[M[y0, x]]], M[x0, y]], neg[w0]]
                a2, b2, e2 = ta[a, b, e], tb[a, b, e], te[a, b, e]
                if A[M[a2, X], b2] != Y or A[M[b2, X], e2] != Wt:
                    bad += 1
    return bad


def in_span_1ab(F, Dv):
    """is the function Dv on K^3 (indexed [a,b,e]) of the form c0 + c1 a + c2 b ?"""
    q, A, M = F.q, F.A, F.M
    c0 = Dv[0, 0, 0]
    c1 = F.S[Dv[1, 0, 0], c0]
    c2 = F.S[Dv[0, 1, 0], c0]
    a = np.arange(q)[:, None, None]
    b = np.arange(q)[None, :, None]
    pred = A[A[c0, M[c1, a]], M[c2, b]] * np.ones((1, 1, q), dtype=np.int64)
    return bool((pred == Dv).all())


def homogeneity_profile(F, T):
    """number of tau in Heis (all q^3) with T o tau - T in span{1,a,b}; and the mean Hamming
    distance (fraction of (a,b,e)) of T o tau - T to span{1,a,b} -- distance computed exactly by
    minimising over all q^3 candidates c0 + c1 a + c2 b."""
    q = F.q
    A, M = F.A, F.M
    a = np.arange(q)[:, None, None]
    b = np.arange(q)[None, :, None]
    cand = np.array([[[A[A[c0, M[c1, a]], M[c2, b]] for c2 in range(q)] for c1 in range(q)]
                     for c0 in range(q)])  # shape q,q,q, q,q,1
    cand = cand.reshape(q ** 3, q, q, 1)
    good, dists = 0, []
    for x0 in range(q):
        for y0 in range(q):
            for w0 in range(q):
                ta, tb, te = tau_params(F, x0, y0, w0)
                Dv = F.S[T[ta, tb, te], T]
                if in_span_1ab(F, Dv):
                    good += 1
                    dists.append(0.0)
                else:
                    agree = (cand == Dv[None]).reshape(q ** 3, -1).sum(1).max()
                    dists.append(1 - agree / q ** 3)
    return good, np.array(dists)


# ---------------------------------------------------------------- slope fields
def alpha_table(F, f=None, kQ=0, mu=0, nu=0, extra=None):
    """alpha(a,b,e) = f(a) + kQ (b^2 - a e) + mu e + nu b  (f an array of length q)."""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    a = np.arange(q)[:, None, None]
    b = np.arange(q)[None, :, None]
    e = np.arange(q)[None, None, :]
    if f is None:
        f = np.zeros(q, dtype=np.int64)
    T = np.asarray(f)[a] * np.ones((1, q, q), dtype=np.int64)
    Qf = A[M[b, b], neg[M[a, e]]]
    T = A[T, M[kQ, Qf]]
    T = A[T, M[mu, e] * np.ones((q, q, 1), dtype=np.int64)]
    T = A[T, M[nu, b] * np.ones((q, 1, q), dtype=np.int64)]
    if extra is not None:
        T = A[T, extra]
    return T


# ---------------------------------------------------------------- local graph from the definition
def local_graph(F, T, X0=(0, 0, 0, 0)):
    """Return (keys, edges, W) for G_{X0}[F_alpha], alpha = T[a,b,e].
    keys[v] = (s, u, m) with u = x(P) - x0 in K^x, m = slope of L (!= s): canonical identification
    of V_{X0} with V_O (Heisenberg translations preserve slopes and time differences).
    edges: int array (E,2) of vertex indices i<j; W: dict-free array of far-end multiplicities."""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    x0, y0, z0, w0 = X0
    keys, far = [], []
    for s in range(q):
        b = A[y0, neg[M[s, x0]]]
        e = A[w0, neg[M[b, x0]]]
        c = T[s, b, e]
        d = A[z0, neg[M[c, x0]]]
        for x in range(q):
            if x == x0:
                continue
            Py, Pz, Pw = A[M[s, x], b], A[M[c, x], d], A[M[b, x], e]
            u = A[x, neg[x0]]
            for m in range(q):
                if m == s:
                    continue
                b2 = A[Py, neg[M[m, x]]]
                e2 = A[Pw, neg[M[b2, x]]]
                c2 = T[m, b2, e2]
                d2 = A[Pz, neg[M[c2, x]]]
                xs = np.array([t for t in range(q) if t != x])
                pts = ((xs * q + A[M[m, xs], b2]) * q + A[M[c2, xs], d2]) * q + A[M[b2, xs], e2]
                keys.append((s, u, m))
                far.append(pts)
    keys = np.array(keys, dtype=np.int64)
    far = np.array(far, dtype=np.int64)
    n = len(keys)
    vid = np.repeat(np.arange(n), q - 1)
    pts = far.ravel()
    order = np.argsort(pts, kind="stable")
    pts_s, vid_s = pts[order], vid[order]
    bounds = np.flatnonzero(np.diff(pts_s)) + 1
    groups = np.split(vid_s, bounds)
    W = np.array([len(g) for g in groups])
    E = []
    sv = keys[:, 0]
    for g in groups:
        if len(g) > 1:
            for i, j in itertools.combinations(g.tolist(), 2):
                if sv[i] != sv[j]:
                    E.append((min(i, j), max(i, j)))
    E = np.array(sorted(set(E)), dtype=np.int64).reshape(-1, 2)
    return keys, E, W


def local_graph_fast(F, T, X0=(0, 0, 0, 0)):
    """Same graph as local_graph (definition in K^4), vectorised, any base point X0.
    keys[v] = (s, u, m), u = x(P) - x0."""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    x0, y0, z0, w0 = X0
    s, x, m = np.meshgrid(np.arange(q), np.arange(q), np.arange(q), indexing="ij")
    keep = (s != m) & (x != x0)
    s, x, m = s[keep], x[keep], m[keep]
    b = A[y0, neg[M[s, x0]]]
    e = A[w0, neg[M[b, x0]]]
    c = T[s, b, e]
    d = A[z0, neg[M[c, x0]]]
    Py, Pz, Pw = A[M[s, x], b], A[M[c, x], d], A[M[b, x], e]
    b2 = A[Py, neg[M[m, x]]]
    e2 = A[Pw, neg[M[b2, x]]]
    c2 = T[m, b2, e2]
    d2 = A[Pz, neg[M[c2, x]]]
    n = len(s)
    xs = np.arange(q)[None, :] * np.ones((n, 1), dtype=np.int64)
    pts = ((xs * q + A[M[m[:, None], xs], b2[:, None]]) * q + A[M[c2[:, None], xs], d2[:, None]]) * q \
        + A[M[b2[:, None], xs], e2[:, None]]
    mask = xs != x[:, None]
    vid = np.repeat(np.arange(n)[:, None], q, 1)[mask]
    p = pts[mask]
    order = np.lexsort((vid, p))
    p, vid = p[order], vid[order]
    bounds = np.flatnonzero(np.diff(p)) + 1
    starts = np.concatenate([[0], bounds])
    ends = np.concatenate([bounds, [len(p)]])
    I, J = [], []
    big = np.flatnonzero(ends - starts > 1)
    for t in big:
        g = vid[starts[t]:ends[t]]
        for i, j in itertools.combinations(g.tolist(), 2):
            if s[i] != s[j]:
                I.append(min(i, j))
                J.append(max(i, j))
    E = np.unique(np.array([I, J], dtype=np.int64).T.reshape(-1, 2), axis=0) if I else np.zeros((0, 2), np.int64)
    keys = np.stack([s, A[x, neg[x0]], m], 1)
    return keys, E


def edge_keyset(keys, E):
    """edges as a set of sorted key pairs (canonical identification via (s,u,m))."""
    q1 = keys.max() + 1
    code = (keys[:, 0] * q1 + keys[:, 1]) * q1 + keys[:, 2]
    a, b = code[E[:, 0]], code[E[:, 1]]
    return set(zip(np.minimum(a, b).tolist(), np.maximum(a, b).tolist()))


# ---------------------------------------------------------------- exact MIS
def mis(n, E, tl=120, cliques=None, want_ub=False):
    """exact maximum independent set via MILP; adds maximal cliques (size>=3) as constraints.
    returns (value, proven_optimal)."""
    import networkx as nx
    import scipy.sparse as sp
    from scipy.optimize import milp, LinearConstraint, Bounds
    if len(E) == 0:
        return (n, True, n) if want_ub else (n, True)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(map(tuple, E.tolist()))
    total, allopt, ubtot = 0, True, 0
    for comp in nx.connected_components(G):
        comp = sorted(comp)
        if len(comp) == 1:
            total += 1
            ubtot += 1
            continue
        H = G.subgraph(comp)
        pos = {v: i for i, v in enumerate(comp)}
        rows, cols, r = [], [], 0
        covered = set()
        if H.number_of_edges() == len(comp) * (len(comp) - 1) // 2:
            total += 1
            ubtot += 1
            continue
        for C in nx.find_cliques(H):
            if len(C) >= 3:
                for v in C:
                    rows.append(r)
                    cols.append(pos[v])
                r += 1
                for i, j in itertools.combinations(C, 2):
                    covered.add((min(i, j), max(i, j)))
        for i, j in H.edges():
            if (min(i, j), max(i, j)) not in covered:
                rows += [r, r]
                cols += [pos[i], pos[j]]
                r += 1
        k = len(comp)
        Am = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, k))
        res = milp(c=-np.ones(k), constraints=LinearConstraint(Am, -np.inf, 1),
                   integrality=np.ones(k), bounds=Bounds(0, 1),
                   options={"time_limit": tl, "disp": False})
        total += int(round(-res.fun)) if res.x is not None else 0
        ub = getattr(res, "mip_dual_bound", None)
        ubtot += (int(np.floor(-ub + 1e-6)) if (ub is not None and res.status != 0) else
                  (int(round(-res.fun)) if res.x is not None else k))
        allopt &= (res.status == 0)
    if want_ub:
        return total, allopt, ubtot
    return total, allopt
