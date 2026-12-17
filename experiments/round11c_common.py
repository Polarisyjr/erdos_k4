"""round11c: independent referee code (written from scratch, imports nothing from the authors).

Finite fields GF(q) for q in {2,3,4,5,7,8,9,11,13}, the contact family
K_q = {L(a,b,c,d,e) = {(x, ax+b, cx+d, bx+e)}}, and a definition-based
quadrilateral test: four distinct lines l1..l4, l_i meets l_{i+1} in a single
point P_i, the four P_i pairwise distinct.  Triangles, parallel and
concurrent lines are allowed.
"""
import itertools

IRRED = {4: (2, [1, 1, 1]), 8: (2, [1, 1, 0, 1]), 9: (3, [1, 0, 1])}  # low->high coeffs


class GF:
    def __init__(self, q):
        self.q = q
        if q in IRRED:
            p, poly = IRRED[q]
            k = len(poly) - 1
            elems = [tuple((i // p ** j) % p for j in range(k)) for i in range(q)]  # low->high digits of index
            idx = {e: i for i, e in enumerate(elems)}

            def mulpoly(u, v):
                r = [0] * (2 * k - 1)
                for i, ui in enumerate(u):
                    for j, vj in enumerate(v):
                        r[i + j] = (r[i + j] + ui * vj) % p
                for t in range(2 * k - 2, k - 1, -1):  # reduce x^t
                    c = r[t]
                    if c:
                        r[t] = 0
                        for s in range(k):
                            r[t - k + s] = (r[t - k + s] - c * poly[s]) % p
                return tuple(r[:k])
            self.add = [[idx[tuple((a + b) % p for a, b in zip(u, v))] for v in elems] for u in elems]
            self.mul = [[idx[mulpoly(u, v)] for v in elems] for u in elems]
            self.p = p
        else:
            p = q
            self.add = [[(a + b) % p for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % p for b in range(q)] for a in range(q)]
            self.p = p
        self.zero, self.one = 0, 1
        assert all(self.add[0][a] == a for a in range(q)) and all(self.mul[1][a] == a for a in range(q))
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]
        self.inv = [None] + [next(b for b in range(q) if self.mul[a][b] == 1) for a in range(1, q)]
        # sanity: field axioms on a sample
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    assert self.mul[a][self.add[b][c]] == self.add[self.mul[a][b]][self.mul[a][c]]

    def sub(self, a, b):
        return self.add[a][self.neg[b]]

    def div(self, a, b):
        return self.mul[a][self.inv[b]]


class Contact:
    """K_q with points of K^4 encoded as integers."""

    def __init__(self, q):
        self.F = F = GF(q)
        self.q = q
        A, M = F.add, F.mul
        self.params = list(itertools.product(range(q), repeat=5))  # (a,b,c,d,e)
        self.pid = {p: i for i, p in enumerate(self.params)}
        self.pts = []  # list of tuples of point codes, indexed by x
        for (a, b, c, d, e) in self.params:
            self.pts.append(tuple(self.enc(x, A[M[a][x]][b], A[M[c][x]][d], A[M[b][x]][e]) for x in range(q)))
        self.ptset = [frozenset(p) for p in self.pts]
        self.lines_through = [[] for _ in range(q ** 4)]
        for li, P in enumerate(self.pts):
            for pt in P:
                self.lines_through[pt].append(li)

    def enc(self, x, y, z, w):
        q = self.q
        return ((x * q + y) * q + z) * q + w

    def dec(self, c):
        q = self.q
        w = c % q; c //= q
        z = c % q; c //= q
        y = c % q; x = c // q
        return (x, y, z, w)

    def tag(self, li):
        a, b, c, d, e = self.params[li]
        return (a, b, e)

    def line_through(self, P, Q):
        """K_q line through two points, or None."""
        F = self.F
        x1, y1, z1, w1 = self.dec(P)
        x2, y2, z2, w2 = self.dec(Q)
        if x1 == x2:
            return None
        dx = F.sub(x2, x1)
        a = F.div(F.sub(y2, y1), dx)
        b = F.sub(y1, F.mul[a][x1])
        c = F.div(F.sub(z2, z1), dx)
        d = F.sub(z1, F.mul[c][x1])
        # w-slope must equal b
        if F.div(F.sub(w2, w1), dx) != b:
            return None
        e = F.sub(w1, F.mul[b][x1])
        return self.pid[(a, b, c, d, e)]


# ---------------------------------------------------------------------------
# generic, definition-based quadrilateral machinery on abstract families
# (lines given as frozensets of point ids; two distinct lines share <= 1 point)

def meet(S, T):
    I = S & T
    if len(I) == 1:
        return next(iter(I))
    assert len(I) == 0 or S == T
    return None


def find_c4_full(lines):
    """lines: list of frozensets. Returns one quadrilateral (indices) or None.
    Brute force by the definition over pairs (l1,l3) and common neighbours."""
    n = len(lines)
    by_pt = {}
    for i, S in enumerate(lines):
        for p in S:
            by_pt.setdefault(p, []).append(i)
    nbr = [dict() for _ in range(n)]  # nbr[i][j] = meeting point
    for p, L in by_pt.items():
        for i in L:
            for j in L:
                if i != j:
                    assert j not in nbr[i]  # two distinct lines meet at most once
                    nbr[i][j] = p
    for i in range(n):
        for k in range(i + 1, n):
            pik = nbr[i].get(k)
            cands = []
            for j, pij in nbr[i].items():
                if j == k:
                    continue
                pjk = nbr[j].get(k)
                if pjk is None or pjk == pij:
                    continue
                cands.append((j, pij, pjk))
            for (j, a1, b1), (m, a2, b2) in itertools.combinations(cands, 2):
                if a1 != a2 and b1 != b2:
                    pts = {a1, b1, a2, b2}
                    assert len(pts) == 4
                    return (i, j, k, m), (a1, b1, b2, a2)
    return None


def count_c4_full(lines):
    """number of (unordered) quadrilaterals by definition: enumerate cyclic sequences."""
    n = len(lines)
    nbr = [dict() for _ in range(n)]
    by_pt = {}
    for i, S in enumerate(lines):
        for p in S:
            by_pt.setdefault(p, []).append(i)
    for p, L in by_pt.items():
        for i in L:
            for j in L:
                if i != j:
                    nbr[i][j] = p
    cnt = 0
    for l1 in range(n):
        for l2, p1 in nbr[l1].items():
            for l3, p2 in nbr[l2].items():
                if l3 in (l1, l2) or p2 == p1:
                    continue
                for l4, p3 in nbr[l3].items():
                    if l4 in (l1, l2, l3) or p3 in (p1, p2):
                        continue
                    p4 = nbr[l4].get(l1)
                    if p4 is None or p4 in (p1, p2, p3):
                        continue
                    cnt += 1
    assert cnt % 8 == 0
    return cnt // 8


class IncFamily:
    """incrementally grown quadrilateral-free family (lines = frozensets)."""

    def __init__(self):
        self.lines = []
        self.by_pt = {}
        self.pair = {}  # frozenset{P,Q} -> line index

    def creates_c4(self, S):
        A = []  # (P1, M1, P2): P1 in S, M1 through P1, P2 on M1 other than P1
        for P1 in S:
            for M1 in self.by_pt.get(P1, ()):
                for P2 in self.lines[M1]:
                    if P2 != P1:
                        A.append((P1, M1, P2))
        if not A:
            return False
        for (P1, M1, P2) in A:
            for (P4, M3, P3) in A:
                if P4 == P1 or M3 == M1 or P3 == P2:
                    continue
                M2 = self.pair.get(frozenset((P2, P3)))
                if M2 is None or M2 == M1 or M2 == M3:
                    continue
                # four distinct lines S,M1,M2,M3 ; points P1,P2,P3,P4
                if len({P1, P2, P3, P4}) == 4:
                    return True
        return False

    def add(self, S):
        i = len(self.lines)
        self.lines.append(S)
        for p in S:
            self.by_pt.setdefault(p, []).append(i)
        L = list(S)
        for u, v in itertools.combinations(L, 2):
            k = frozenset((u, v))
            assert k not in self.pair
            self.pair[k] = i
        return i


def reiman(m, n):
    """Reiman upper bound for C4-free bipartite graphs with |A|=m (left), |B|=n:
    e <= (n/2) * (1 + sqrt(1 + 4 m (m-1) / n))  ... we use symmetric form for m<=n=q."""
    import math
    return n / 2.0 * (1 + math.sqrt(1 + 4.0 * m * (m - 1) / n))
