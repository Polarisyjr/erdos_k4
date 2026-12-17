# Round 8 common helpers: finite fields GF(q) for q in {3,5,7,9,11,13,...},
# the 3D Wenger (Heisenberg) line geometry, and the 4D contact family.
# 3D Wenger: points (x,y,w) in K^3, lines W(a,b,e) = {(x, a x + b, b x + e)}.
# 4D contact family: lines L(a,b,c,d,e) = {(x, a x + b, c x + d, b x + e)}.
import itertools
import numpy as np


class GF:
    """Small finite field with lookup tables.  q prime, or q = 9 (F_3[i]/(i^2+1))."""

    def __init__(self, q):
        self.q = q
        if q == 9:
            # element = u + 3*v  <->  u + v*i, i^2 = -1
            def add(a, b):
                return ((a % 3 + b % 3) % 3) + 3 * ((a // 3 + b // 3) % 3)

            def mul(a, b):
                u1, v1, u2, v2 = a % 3, a // 3, b % 3, b // 3
                return ((u1 * u2 - v1 * v2) % 3) + 3 * ((u1 * v2 + v1 * u2) % 3)
            self.p = 3
        else:
            assert all(q % d for d in range(2, int(q ** 0.5) + 1)), "q must be prime or 9"

            def add(a, b):
                return (a + b) % q

            def mul(a, b):
                return (a * b) % q
            self.p = q
        A = np.zeros((q, q), dtype=np.int64)
        M = np.zeros((q, q), dtype=np.int64)
        for a in range(q):
            for b in range(q):
                A[a, b] = add(a, b)
                M[a, b] = mul(a, b)
        self.A, self.M = A, M
        self.neg = np.array([[b for b in range(q) if A[a, b] == 0][0] for a in range(q)])
        self.inv = np.zeros(q, dtype=np.int64)
        for a in range(1, q):
            self.inv[a] = [b for b in range(q) if M[a, b] == 1][0]
        sq = set(int(M[a, a]) for a in range(1, q))
        self.chi = np.array([0] + [1 if a in sq else -1 for a in range(1, q)])

    def add(self, a, b):
        return self.A[a, b]

    def sub(self, a, b):
        return self.A[a, self.neg[b]]

    def mul(self, a, b):
        return self.M[a, b]

    def div(self, a, b):
        return self.M[a, self.inv[b]]


class Wenger3D:
    """Points (x,y,w): index x*q*q + y*q + w.  Lines (a,b,e): index a*q*q + b*q + e."""

    def __init__(self, F):
        self.F = F
        q = F.q
        self.q = q
        self.N = q ** 3
        A, M, neg = F.A, F.M, F.neg
        # points of each line, ordered by x
        LP = np.zeros((q ** 3, q), dtype=np.int64)
        for a in range(q):
            for b in range(q):
                for e in range(q):
                    l = a * q * q + b * q + e
                    for x in range(q):
                        y = A[M[a, x], b]
                        w = A[M[b, x], e]
                        LP[l, x] = x * q * q + y * q + w
        self.LP = LP
        # lines through each point, ordered by slope a
        PL = np.zeros((q ** 3, q), dtype=np.int64)
        for x in range(q):
            for y in range(q):
                for w in range(q):
                    p = x * q * q + y * q + w
                    for a in range(q):
                        b = A[y, neg[M[a, x]]]
                        e = A[w, neg[M[b, x]]]
                        PL[p, a] = a * q * q + b * q + e
        self.PL = PL

    def pt(self, p):
        q = self.q
        return p // (q * q), (p // q) % q, p % q

    def ln(self, l):
        q = self.q
        return l // (q * q), (l // q) % q, l % q


def two_path_table(G, colour=None):
    """Enumerate all 2-paths X - Y - Z (X on line l1 through Y, Z on line l2 through Y, l1 != l2,
    X != Y != Z) with X < Z.  Returns arrays (key = X*N+Z, l1, l2, Y) where l1 is the line through X.
    If colour is given (array over lines, 0 none / 1 red / 2 blue), only coloured lines are used."""
    q, N = G.q, G.N
    keys, L1, L2, Ys = [], [], [], []
    for Y in range(N):
        lines = G.PL[Y]
        if colour is not None:
            lines = [l for l in lines if colour[l] != 0]
        for l1, l2 in itertools.permutations(lines, 2):
            P1 = [p for p in G.LP[l1] if p != Y]
            P2 = [p for p in G.LP[l2] if p != Y]
            P1 = np.array(P1)
            P2 = np.array(P2)
            X = np.repeat(P1, len(P2))
            Z = np.tile(P2, len(P1))
            m = X < Z
            keys.append(X[m] * N + Z[m])
            L1.append(np.full(m.sum(), l1))
            L2.append(np.full(m.sum(), l2))
            Ys.append(np.full(m.sum(), Y))
    if not keys:
        e = np.zeros(0, dtype=np.int64)
        return e, e, e, e
    return np.concatenate(keys), np.concatenate(L1), np.concatenate(L2), np.concatenate(Ys)


def check_22_free_wenger(G, colour):
    """Independent 2+2 check for a colouring of the 3D Wenger geometry, using the fact (verified
    separately) that the geometry is triangle-free, so two distinct 2-paths with the same endpoints
    always form a genuine quadrilateral.  Returns (#mixed-pair violations, #RR&BB violations,
    number of 2+2 quadrilaterals, I_RB, max point degree)."""
    q, N = G.q, G.N
    key, l1, l2, _ = two_path_table(G, colour)
    c1, c2 = colour[l1], colour[l2]
    mix = (c1 != c2)
    rr = (c1 == 1) & (c2 == 1)
    bb = (c1 == 2) & (c2 == 2)
    uk, inv = np.unique(key, return_inverse=True)
    nmix = np.bincount(inv, weights=mix, minlength=len(uk))
    nrr = np.bincount(inv, weights=rr, minlength=len(uk))
    nbb = np.bincount(inv, weights=bb, minlength=len(uk))
    quads22 = int((nmix * (nmix - 1) / 2 + nrr * nbb).sum())
    vm = int((nmix >= 2).sum())
    vrb = int(((nrr > 0) & (nbb > 0)).sum())
    dR = np.zeros(N, dtype=np.int64)
    dB = np.zeros(N, dtype=np.int64)
    for l in range(N):
        if colour[l] == 1:
            dR[G.LP[l]] += 1
        elif colour[l] == 2:
            dB[G.LP[l]] += 1
    I = int((dR * dB).sum())
    return vm, vrb, quads22, I, int((dR + dB).max())


def brute_quads_22(G, colour):
    """Direct enumeration of 2+2 quadrilaterals (independent of the 2-path method).
    Cyclic quadruple of distinct coloured lines L1..L4, consecutive ones meet, four distinct
    meeting points.  Returns the number of unordered 2+2 quadrilaterals."""
    q, N = G.q, G.N
    col = [l for l in range(N) if colour[l] != 0]
    ptset = {l: set(G.LP[l].tolist()) for l in col}
    meet = {}
    nbr = {l: [] for l in col}
    for i, l in enumerate(col):
        for m in col[i + 1:]:
            s = ptset[l] & ptset[m]
            if s:
                assert len(s) == 1
                P = next(iter(s))
                meet[(l, m)] = P
                meet[(m, l)] = P
                nbr[l].append(m)
                nbr[m].append(l)
    cnt = 0
    for l1 in col:
        for l2 in nbr[l1]:
            for l3 in nbr[l2]:
                if l3 == l1:
                    continue
                for l4 in nbr[l3]:
                    if l4 in (l1, l2) or (l4, l1) not in meet:
                        continue
                    pts = {meet[(l1, l2)], meet[(l2, l3)], meet[(l3, l4)], meet[(l4, l1)]}
                    if len(pts) < 4:
                        continue
                    r = sum(colour[l] == 1 for l in (l1, l2, l3, l4))
                    if r == 2:
                        cnt += 1
    return cnt // 8
