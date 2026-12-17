"""round10c referee: shared utilities, written from scratch (no import of authors' scripts).

Finite fields: prime q via ints mod p; q = 9, 25, 27 via explicit tables.
Generic incidence utilities for an abstract family of lines given as point-index tuples.
"""
import itertools
import cmath
import math
import random
from collections import defaultdict


class GF:
    """Small finite field with addition/multiplication tables; elements are ints 0..q-1."""

    def __init__(self, q):
        self.q = q
        p, r = None, None
        for pp in range(2, q + 1):
            if q % pp == 0:
                p = pp
                break
        r = 0
        t = q
        while t > 1:
            assert t % p == 0
            t //= p
            r += 1
        self.p, self.r = p, r
        if r == 1:
            self.add = [[(a + b) % p for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % p for b in range(q)] for a in range(q)]
            self.tr = list(range(q))
        else:
            # irreducible polynomials (monic, coefficients low->high, without leading 1)
            irr = {9: [1, 0], 25: [-2 % 5, 0], 27: [-1 % 3, -1 % 3, 0]}[q]
            # x^2 = -irr[0] - irr[1] x  etc.
            def to_vec(a):
                v = []
                for _ in range(r):
                    v.append(a % p)
                    a //= p
                return v

            def to_int(v):
                a = 0
                for c in reversed(v):
                    a = a * p + c
                return a

            def pmul(u, v):
                prod = [0] * (2 * r - 1)
                for i in range(r):
                    for j in range(r):
                        prod[i + j] = (prod[i + j] + u[i] * v[j]) % p
                # reduce: x^r = -(irr[0] + irr[1] x + ... )
                for k in range(2 * r - 2, r - 1, -1):
                    c = prod[k]
                    if c:
                        prod[k] = 0
                        for i in range(r):
                            prod[k - r + i] = (prod[k - r + i] - c * irr[i]) % p
                return prod[:r]

            vecs = [to_vec(a) for a in range(q)]
            self.add = [[to_int([(x + y) % p for x, y in zip(vecs[a], vecs[b])]) for b in range(q)] for a in range(q)]
            self.mul = [[to_int(pmul(vecs[a], vecs[b])) for b in range(q)] for a in range(q)]
            # trace: sum of Frobenius conjugates
            def power(a, e):
                res = 1
                for _ in range(e):
                    res = self.mul[res][a]
                return res
            self.tr = []
            for a in range(q):
                s = 0
                for i in range(r):
                    s = self.add[s][power(a, p ** i)]
                assert s < p
                self.tr.append(s)
        self.neg = [next(b for b in range(q) if self.add[a][b] == 0) for a in range(q)]
        self.inv = [None] + [next(b for b in range(q) if self.mul[a][b] == 1) for a in range(1, q)]
        # sanity: field axioms partially
        for a in range(1, q):
            assert self.mul[a][self.inv[a]] == 1
        # primitive root
        for g in range(2 if q > 2 else 1, q):
            seen = set()
            x = 1
            for _ in range(q - 1):
                seen.add(x)
                x = self.mul[x][g]
            if len(seen) == q - 1:
                self.g = g
                break
        self.log = {}
        x = 1
        for k in range(q - 1):
            self.log[x] = k
            x = self.mul[x][self.g]
        self.sq = set(self.mul[a][a] for a in range(1, q))

    def sub(self, a, b):
        return self.add[a][self.neg[b]]

    def div(self, a, b):
        return self.mul[a][self.inv[b]]

    def eta(self, a):
        if a == 0:
            return 0
        return 1 if a in self.sq else -1

    def psi(self, a):
        return cmath.exp(2j * math.pi * self.tr[a] / self.p)

    def elem(self, n):
        """integer n -> field element n*1"""
        x = 0
        for _ in range(n % self.p):
            x = self.add[x][1]
        return x


class Family:
    """Abstract family of lines; each line is a tuple of point ids."""

    def __init__(self, lines, npoints):
        self.lines = [tuple(l) for l in lines]
        self.npoints = npoints
        self.pt_lines = defaultdict(list)
        for i, l in enumerate(self.lines):
            for P in l:
                self.pt_lines[P].append(i)
        self.pair_line = {}
        for i, l in enumerate(self.lines):
            for P, R in itertools.combinations(l, 2):
                key = (P, R) if P < R else (R, P)
                assert key not in self.pair_line, "two lines share two points"
                self.pair_line[key] = i

    def meet(self, i, j):
        s = set(self.lines[i]) & set(self.lines[j])
        assert len(s) <= 1
        return next(iter(s)) if s else None

    def count_triangles(self, limit=None):
        cnt = 0
        for X, ls in self.pt_lines.items():
            for i, j in itertools.combinations(ls, 2):
                for Y in self.lines[i]:
                    if Y == X:
                        continue
                    for Z in self.lines[j]:
                        if Z == X:
                            continue
                        key = (Y, Z) if Y < Z else (Z, Y)
                        k = self.pair_line.get(key)
                        if k is not None and k != i and k != j:
                            cnt += 1
                            if limit and cnt >= limit:
                                return cnt
        return cnt // 3

    def is_quadrilateral(self, L, P):
        """L = (l1,l2,l3,l4) line ids, P=(P1..P4) with P_i = l_i cap l_{i+1}. Check definition directly."""
        if len(set(L)) != 4 or len(set(P)) != 4:
            return False
        for i in range(4):
            if P[i] not in self.lines[L[i]] or P[i] not in self.lines[L[(i + 1) % 4]]:
                return False
        return True

    def all_quadrilaterals(self):
        """Enumerate quadrilaterals as frozensets of 4 line ids, directly from the definition:
        four distinct lines l1..l4 with l_i cap l_{i+1} = P_i, the P_i distinct."""
        quads = set()
        for X, ls in self.pt_lines.items():
            # X = P4 = l4 cap l1; walk l1 to P1, l2 to P2, l3 to P3, l4 back to X
            for l1 in ls:
                for P1 in self.lines[l1]:
                    if P1 == X:
                        continue
                    for l2 in self.pt_lines[P1]:
                        if l2 == l1:
                            continue
                        for P2 in self.lines[l2]:
                            if P2 == P1 or P2 == X:
                                continue
                            for l3 in self.pt_lines[P2]:
                                if l3 == l2 or l3 == l1:
                                    continue
                                for P3 in self.lines[l3]:
                                    if P3 in (P2, P1, X):
                                        continue
                                    key = (P3, X) if P3 < X else (X, P3)
                                    l4 = self.pair_line.get(key)
                                    if l4 is None or l4 in (l1, l2, l3):
                                        continue
                                    if self.is_quadrilateral((l1, l2, l3, l4), (P1, P2, P3, X)):
                                        quads.add(frozenset((l1, l2, l3, l4)))
        return quads


def wenger_family(F):
    """3D Wenger: points (x,y,w), lines W(a,b,e) = {(x, ax+b, bx+e)}; returns Family and line params."""
    q = F.q
    A, M = F.add, F.mul
    pid = lambda x, y, w: (x * q + y) * q + w
    lines, params = [], []
    for a in range(q):
        for b in range(q):
            for e in range(q):
                pts = tuple(pid(x, A[M[a][x]][b], A[M[b][x]][e]) for x in range(q))
                lines.append(pts)
                params.append((a, b, e))
    return Family(lines, q ** 3), params


def falpha_family(F, alpha):
    """F_alpha in K^4: lines L(a,b,alpha(a,b,e),d,e) = {(x, ax+b, cx+d, bx+e)}; points (x,y,z,w)."""
    q = F.q
    A, M = F.add, F.mul
    pid = lambda x, y, z, w: ((x * q + y) * q + z) * q + w
    lines, params = [], []
    for a in range(q):
        for b in range(q):
            for e in range(q):
                c = alpha[(a, b, e)]
                for d in range(q):
                    pts = tuple(pid(x, A[M[a][x]][b], A[M[c][x]][d], A[M[b][x]][e]) for x in range(q))
                    lines.append(pts)
                    params.append((a, b, c, d, e))
    return Family(lines, q ** 4), params


def mixed_path_counts(fam, red, blue):
    """For unordered point pairs, count mixed 2-paths X-Y-Z (one red one blue line through Y)."""
    cnt = defaultdict(int)
    for Y, ls in fam.pt_lines.items():
        rs = [l for l in ls if l in red]
        bs = [l for l in ls if l in blue]
        for r in rs:
            for b in bs:
                for X in fam.lines[r]:
                    if X == Y:
                        continue
                    for Z in fam.lines[b]:
                        if Z == Y:
                            continue
                        key = (X, Z) if X < Z else (Z, X)
                        cnt[key] += 1
    return cnt


def greedy_22free(fam, quads_by_line, rng, order=None, p_red=0.5, preset=None):
    """Greedy random 2+2-free colouring using a precomputed quadrilateral list (direct definition)."""
    colour = dict(preset or {})
    lines = list(range(len(fam.lines))) if order is None else list(order)
    rng.shuffle(lines)
    for l in lines:
        if l in colour:
            continue
        c = 'R' if rng.random() < p_red else 'B'
        ok = True
        for Qd in quads_by_line.get(l, ()):
            others = [colour.get(m) for m in Qd if m != l]
            if None in others:
                continue
            cols = others + [c]
            if cols.count('R') == 2:
                ok = False
                break
        if ok:
            colour[l] = c
    red = {l for l, c in colour.items() if c == 'R'}
    blue = {l for l, c in colour.items() if c == 'B'}
    return red, blue


def count_22(quads, red, blue):
    n = 0
    for Qd in quads:
        r = sum(1 for l in Qd if l in red)
        b = sum(1 for l in Qd if l in blue)
        if r == 2 and b == 2:
            n += 1
    return n
