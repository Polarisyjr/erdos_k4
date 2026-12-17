"""Local finite checks for proofs/routeA_v10_general_plane_concentration.md
and proofs/conlon_plane_review.md (audit of 2026-12-16, notes/v10_audit.md).

Only local algebraic / combinatorial steps are tested on small fields.
Nothing here tests the asymptotic flag-graph bound.  Run without -O.
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb, log2
from random import Random
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

RNG = Random(20261216)


# ---------------------------------------------------------------- GF(p^k)
class GF:
    def __init__(self, p, k=1):
        self.p, self.k, self.q = p, k, p ** k
        q = self.q
        self.mod = self._irreducible() if k > 1 else None
        self.addt = [[self._add(a, b) for b in range(q)] for a in range(q)]
        self.mult = [[self._mul(a, b) for b in range(q)] for a in range(q)]
        self.negt = [self._neg(a) for a in range(q)]
        self.invt = [0] * q
        for a in range(1, q):
            for b in range(1, q):
                if self.mult[a][b] == 1:
                    self.invt[a] = b
        assert all(self.invt[a] for a in range(1, q))

    def _digits(self, a):
        d = []
        for _ in range(self.k):
            d.append(a % self.p)
            a //= self.p
        return d

    def _num(self, d):
        return sum(c * self.p ** i for i, c in enumerate(d))

    def _add(self, a, b):
        return self._num([(x + y) % self.p for x, y in zip(self._digits(a), self._digits(b))])

    def _neg(self, a):
        return self._num([(-x) % self.p for x in self._digits(a)])

    def _polymulmod(self, x, y, mod):
        p, k = self.p, self.k
        prod_ = [0] * (2 * k - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                prod_[i + j] = (prod_[i + j] + a * b) % p
        for deg in range(2 * k - 2, k - 1, -1):
            c = prod_[deg]
            if c:
                for i in range(k + 1):
                    prod_[deg - k + i] = (prod_[deg - k + i] - c * mod[i]) % p
        return prod_[:k]

    def _irreducible(self):
        p, k = self.p, self.k
        for tail in product(range(p), repeat=k):
            mod = list(tail) + [1]
            # irreducible iff no root-free factorisation: test by brute force on
            # polynomials of degree <= k/2 dividing it
            if self._is_irred(mod):
                return mod
        raise ValueError

    def _is_irred(self, mod):
        p, k = self.p, self.k

        def divides(f, g):  # f monic divides g ?
            g = g[:]
            df = len(f) - 1
            for deg in range(len(g) - 1, df - 1, -1):
                c = g[deg]
                if c:
                    for i in range(df + 1):
                        g[deg - df + i] = (g[deg - df + i] - c * f[i]) % p
            return not any(g[:df])

        for d in range(1, k // 2 + 1):
            for tail in product(range(p), repeat=d):
                if divides(list(tail) + [1], mod):
                    return False
        return True

    def _mul(self, a, b):
        if self.k == 1:
            return a * b % self.p
        return self._num(self._polymulmod(self._digits(a), self._digits(b), self.mod))

    # convenience
    def add(self, a, b): return self.addt[a][b]
    def sub(self, a, b): return self.addt[a][self.negt[b]]
    def mul(self, a, b): return self.mult[a][b]
    def inv(self, a): return self.invt[a]
    def neg(self, a): return self.negt[a]

    def pow(self, a, e):
        r = 1
        while e:
            if e & 1:
                r = self.mult[r][a]
            a = self.mult[a][a]
            e >>= 1
        return r

    def dot(self, u, v):
        s = 0
        for a, b in zip(u, v):
            s = self.addt[s][self.mult[a][b]]
        return s


def rref(F, rows):
    """Reduced row echelon form; returns tuple of nonzero rows (canonical)."""
    M = [list(r) for r in rows]
    n = len(M[0]) if M else 0
    piv_row = 0
    for col in range(n):
        piv = None
        for r in range(piv_row, len(M)):
            if M[r][col]:
                piv = r
                break
        if piv is None:
            continue
        M[piv_row], M[piv] = M[piv], M[piv_row]
        iv = F.inv(M[piv_row][col])
        M[piv_row] = [F.mul(iv, x) for x in M[piv_row]]
        for r in range(len(M)):
            if r != piv_row and M[r][col]:
                c = M[r][col]
                M[r] = [F.sub(x, F.mul(c, y)) for x, y in zip(M[r], M[piv_row])]
        piv_row += 1
    return tuple(tuple(r) for r in M[:piv_row])


def nullspace(F, rows, n):
    """Basis of {x : r.x = 0 for all rows}."""
    R = rref(F, rows) if rows else ()
    pivots = []
    for r in R:
        pivots.append(next(i for i, x in enumerate(r) if x))
    free = [i for i in range(n) if i not in pivots]
    basis = []
    for f in free:
        x = [0] * n
        x[f] = 1
        for r, pc in zip(R, pivots):
            x[pc] = F.neg(r[f])
        basis.append(tuple(x))
    return basis


def span_contains(F, rows, v):
    return len(rref(F, list(rows) + [v])) == len(rref(F, rows))


def projective_points(F, n):
    pts = []
    for v in product(range(F.q), repeat=n):
        if any(v):
            lead = next(x for x in v if x)
            if lead == 1:
                pts.append(v)
    return pts


def normalize(F, v):
    lead = next(x for x in v if x)
    il = F.inv(lead)
    return tuple(F.mul(il, x) for x in v)


def matvec(F, M, v):
    return tuple(F.dot(row, v) for row in M)


def rand_invertible(F, n, rng):
    while True:
        M = [[rng.randrange(F.q) for _ in range(n)] for _ in range(n)]
        if len(rref(F, M)) == n:
            return M


def transpose(M):
    return [list(c) for c in zip(*M)]


def mat_inverse(F, M):
    n = len(M)
    aug = [list(M[i]) + [1 if j == i else 0 for j in range(n)] for i in range(n)]
    R = rref(F, aug)
    assert len(R) == n and all(R[i][i] == 1 for i in range(n))
    return [list(r[n:]) for r in R]


OUT = []


def log(msg):
    print(msg)
    OUT.append(msg)
    sys.stdout.flush()


# ------------------------------------------------- A. planar lemma (v8 §1)
def affine_plane_lines(F):
    q = F.q
    pts = [(x, y) for x in range(q) for y in range(q)]
    lines = {}
    for d in [(0, 1)] + [(1, m) for m in range(q)]:
        for P in pts:
            S = frozenset((F.add(P[0], F.mul(t, d[0])), F.add(P[1], F.mul(t, d[1])))
                          for t in range(q))
            lines[S] = d
    return [(S, d) for S, d in lines.items()]


def has_quadrilateral_4(ls):
    """ls: four lines (set, dir).  Cyclic order with 4 distinct finite meets."""
    a, b, c, d = ls
    for order in ((a, b, c, d), (a, b, d, c), (a, c, b, d)):
        meets = []
        ok = True
        for i in range(4):
            com = order[i][0] & order[(i + 1) % 4][0]
            if len(com) != 1:
                ok = False
                break
            meets.append(next(iter(com)))
        if ok and len(set(meets)) == 4:
            return True
    return False


def concurrent3(l1, l2, l3):
    com = l1[0] & l2[0] & l3[0]
    if com:
        return True
    return l1[1] == l2[1] == l3[1]


def all_but_one_concurrent(ls):
    if len(ls) <= 2:
        return True
    # candidate centres: finite points and directions
    for drop in [None] + list(range(len(ls))):
        rest = [l for i, l in enumerate(ls) if i != drop]
        if len(rest) <= 1:
            return True
        com = frozenset.intersection(*[l[0] for l in rest])
        if com or len({l[1] for l in rest}) == 1:
            return True
    return False


def test_planar_lemma():
    for (p, k), mode in [((2, 1), "all"), ((3, 1), "all"), ((2, 2), "all"), ((5, 1), "all"),
                         ((7, 1), "sample")]:
        F = GF(p, k)
        L = affine_plane_lines(F)
        n_gp = 0
        if mode == "all":
            it = combinations(L, 4)
        else:
            it = (RNG.sample(L, 4) for _ in range(30000))
        for four in it:
            if any(concurrent3(*t) for t in combinations(four, 3)):
                continue
            n_gp += 1
            assert has_quadrilateral_4(four), four
        log(f"A1 q={F.q}: {n_gp} four-line sets with no three projectively concurrent, "
            f"all contain a quadrilateral ({mode})")
    # A2: quadrilateral-free => all but at most one concurrent
    F = GF(3)
    L = affine_plane_lines(F)
    cnt = 0
    for mask in range(1 << len(L)):
        ls = [L[i] for i in range(len(L)) if mask >> i & 1]
        if any(has_quadrilateral_4(f) for f in combinations(ls, 4)):
            continue
        cnt += 1
        assert all_but_one_concurrent(ls)
    log(f"A2 q=3: all {cnt} quadrilateral-free subsets of AG(2,3) lines are "
        f"'all but one projectively concurrent' (exhaustive)")
    for (p, k) in [(2, 2), (5, 1)]:
        F = GF(p, k)
        L = affine_plane_lines(F)
        trials = 0
        for _ in range(400):
            order = L[:]
            RNG.shuffle(order)
            fam = []
            for l in order:
                if not any(has_quadrilateral_4((l,) + t) for t in combinations(fam, 3)):
                    fam.append(l)
            assert all_but_one_concurrent(fam)
            # also random sub-families
            for _ in range(5):
                sub = [l for l in fam if RNG.random() < 0.7]
                assert all_but_one_concurrent(sub)
            trials += 1
        log(f"A2 q={F.q}: {trials} greedy maximal quadrilateral-free families (+5 subfamilies each) "
            f"satisfy the planar lemma")


# --------------------------------- B. path / collision identities (v8 §1)
def affine_lines(F, n):
    q = F.q
    pts = list(product(range(q), repeat=n))
    dirs = projective_points(F, n)
    seen = set()
    out = []
    for d in dirs:
        for P in pts:
            S = frozenset(tuple(F.add(P[i], F.mul(t, d[i])) for i in range(n)) for t in range(q))
            if S not in seen:
                seen.add(S)
                out.append((S, d))
    return out


def greedy_quad_free(F, n, rng, cap=None):
    L = affine_lines(F, n)
    rng.shuffle(L)
    chosen = []
    by_point = {}
    for S, d in L:
        # does adding S create a quadrilateral S-A-B-C ?
        nbr = {}
        for x in S:
            for j in by_point.get(x, ()):
                nbr[j] = x
        bad = False
        nb = list(nbr)
        for a, c in combinations(nb, 2):
            pa, pc = nbr[a], nbr[c]
            if pa == pc:
                continue
            # B meets a at x != pa, meets c at y != pc, x != y, B not in {a,c}
            for x in chosen[a][0]:
                if x == pa or x == pc:
                    continue
                for b in by_point.get(x, ()):
                    if b in (a, c):
                        continue
                    com = chosen[b][0] & chosen[c][0]
                    if len(com) == 1:
                        y = next(iter(com))
                        if y not in (pc, pa, x):
                            bad = True
                            break
                if bad:
                    break
            if bad:
                break
        if not bad:
            idx = len(chosen)
            chosen.append((S, d))
            for x in S:
                by_point.setdefault(x, []).append(idx)
            if cap and len(chosen) >= cap:
                break
    return chosen


def check_quad_free(lines):
    meet = {}
    for i, j in combinations(range(len(lines)), 2):
        c = lines[i][0] & lines[j][0]
        if c:
            meet[i, j] = meet[j, i] = next(iter(c))
    adj = {i: [j for j in range(len(lines)) if (i, j) in meet] for i in range(len(lines))}
    for a in range(len(lines)):
        for b, d in combinations(adj[a], 2):
            for c in adj[b]:
                if c in (a, d) or (c, d) not in meet:
                    continue
                pts = {meet[a, b], meet[b, c], meet[c, d], meet[d, a]}
                if len(pts) == 4:
                    return False
    return True


def test_path_identities():
    for (p, k, n) in [(3, 1, 3), (2, 2, 3), (5, 1, 3), (3, 1, 4)]:
        F = GF(p, k)
        q = F.q
        for rep in range(2):
            lines = greedy_quad_free(F, n, RNG)
            assert check_quad_free(lines)
            m = len(lines)
            meet = {}
            for i, j in combinations(range(m), 2):
                c = lines[i][0] & lines[j][0]
                if c:
                    meet[i, j] = meet[j, i] = next(iter(c))
            I = len(meet) // 2
            T = 0
            for i, j, l in combinations(range(m), 3):
                if (i, j) in meet and (i, l) in meet and (j, l) in meet:
                    if len({meet[i, j], meet[i, l], meet[j, l]}) == 3:
                        T += 1
            paths = {}
            npaths = 0
            for (i, j), B in meet.items():
                for A in lines[i][0]:
                    if A == B:
                        continue
                    for C in lines[j][0]:
                        if C == B:
                            continue
                        paths.setdefault((A, C), []).append((i, j))
                        npaths += 1
            coll = sum(comb(len(v), 2) for v in paths.values())
            assert npaths == 2 * (q - 1) ** 2 * I
            assert coll == 6 * (q - 2) * T, (coll, T)
            assert T <= I
            deg = {}
            for S, _ in lines:
                for x in S:
                    deg[x] = deg.get(x, 0) + 1
            assert sum(d * d for d in deg.values()) == q * m + 2 * I
        log(f"B q={q} n={n}: greedy quadrilateral-free families (M={m}, I={I}, T={T}) satisfy "
            f"#paths=2(q-1)^2 I, collisions=6(q-2)T, T<=I, sum d^2=qM+2I")


# ----------------------------------------- C. extraction identities (v10 §6)
def affine_hyperplanes(F, n):
    out = []
    for nv in projective_points(F, n):
        for c in range(F.q):
            out.append((nv, c))
    return out


def test_extraction_identities():
    F = GF(3)
    q, n = 3, 4
    L = affine_lines(F, n)
    Hs = affine_hyperplanes(F, n)
    pts_in = {}
    for h in Hs:
        nv, c = h
        pts_in[h] = None

    def in_H(S, h):
        nv, c = h
        return all(F.dot(nv, x) == c for x in S)

    for rep in range(3):
        fam = RNG.sample(L, 150)
        M = len(fam)
        nH = [sum(1 for S, _ in fam if in_H(S, h)) for h in Hs]
        lhs = sum(x * x for x in nH)
        C = 0
        for (S1, d1), (S2, d2) in combinations(fam, 2):
            if S1 & S2 or d1 == d2:
                C += 1
        rhs = M * (q * q + q + 1) + M * (M - 1) + 2 * q * C
        assert lhs == rhs, (lhs, rhs)
    log("C1 q=3: sum_H n_H^2 = M(q^2+q+1)+M(M-1)+2qC on 3 random families of 150 lines in AG(4,3)")
    # C2: sum_H binom(s_LH,2) = binom(d_L,2) for distinct planes through L
    cnt = 0
    for rep in range(30):
        S, d = RNG.choice(L)
        pts = sorted(S)
        P0 = pts[0]
        # planes through L : direction pairs {d, e}
        planes = {}
        for e in projective_points(F, n):
            if len(rref(F, [d, e])) < 2:
                continue
            key = rref(F, [d, e])
            planes[key] = key
        plist = list(planes)
        marked = RNG.sample(pts, RNG.randint(2, q))
        chosen = RNG.sample(plist, len(marked))
        tot = 0
        for h in Hs:
            nv, c = h
            if F.dot(nv, P0) != c:
                continue
            s = sum(1 for pl in chosen if all(F.dot(nv, v) == 0 for v in pl))
            # need L in H too: nv.d = 0 is implied by plane in H
            tot += comb(s, 2)
        assert tot == comb(len(marked), 2)
        cnt += 1
    log(f"C2 q=3: sum_H binom(s_LH,2)=binom(d_L,2) for {cnt} random lines with distinct planes")


# ------------------------------- D. chart / pencil parametrisation (v10 §2)
def graph_plane(F, B):
    """rows spanning {(z, Bz)} in K^5, B 2x3."""
    rows = []
    for i in range(3):
        z = [1 if j == i else 0 for j in range(3)]
        rows.append(tuple(z) + matvec(F, B, z))
    return rref(F, rows)


def test_pencil_param():
    for (p, k) in [(3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2)]:
        F = GF(p, k)
        q = F.q
        for rep in range(25):
            B = [[RNG.randrange(q) for _ in range(3)] for _ in range(2)]
            x = (RNG.randrange(q), RNG.randrange(q))
            z = (1,) + x
            while True:
                v = (RNG.randrange(q), RNG.randrange(q))
                if any(v):
                    break
            while True:
                h = (RNG.randrange(q), RNG.randrange(q))
                if any(h):
                    break
            w = (F.neg(v[1]), v[0])
            ell = (F.neg(F.dot(w, x)),) + w
            assert F.dot(ell, z) == 0 and F.dot(ell, (0,) + v) == 0
            Lrows = rref(F, [z + matvec(F, B, z), (0,) + v + matvec(F, B, (0,) + v)])
            Pi = graph_plane(F, B)
            H = rref(F, list(Pi) + [(0, 0, 0) + h])
            assert len(H) == 4
            # all 3-dim subspaces of H containing L: L + <alpha c1 + beta c2>
            comp = []
            for r in H:
                if not span_contains(F, list(Lrows) + comp, r):
                    comp.append(r)
            assert len(comp) == 2
            found = set()
            for al, be in projective_points(F, 2):
                u = tuple(F.add(F.mul(al, comp[0][i]), F.mul(be, comp[1][i])) for i in range(5))
                found.add(rref(F, list(Lrows) + [u]))
            assert len(found) == q + 1
            param = set()
            for s in range(q):
                Bs = [[F.add(B[i][j], F.mul(s, F.mul(h[i], ell[j]))) for j in range(3)]
                      for i in range(2)]
                pl = graph_plane(F, Bs)
                assert all(span_contains(F, pl, r) for r in Lrows)
                param.add(pl)
            param.add(rref(F, list(Lrows) + [(0, 0, 0) + h]))
            assert param == found
        log(f"D q={q}: 25 random (B,x,v,h): planes in H through L are exactly "
            f"graph(B+s h l(w)) (s in K) plus the vertical one; l(w) kills z and (0,v)")


# ------------------------- E. Frobenius-type invariance and dual exponent side
def mobius_fit(F, pairs):
    """pairs: list of (src, dst) projective points of P^1 (normalized tuples).
    Return True iff some PGL2 map sends every src to dst."""
    if len(pairs) < 3:
        return True
    q = F.q
    (s0, d0), (s1, d1), (s2, d2) = pairs[:3]
    # brute force over PGL2 up to scalar: matrices [[a,b],[c,d]]
    for a, b, c, d in product(range(q), repeat=4):
        lead = next((x for x in (a, b, c, d) if x), 0)
        if lead != 1 or F.sub(F.mul(a, d), F.mul(b, c)) == 0:
            continue
        M = ((a, b), (c, d))
        ok = True
        for s, t in pairs:
            img = matvec(F, M, s)
            if normalize(F, img) != t:
                ok = False
                break
        if ok:
            return True
    return False


def pw(F, v, e):
    return normalize(F, tuple(F.pow(x, e) for x in v))


def left_local_data(F, G, point, plane_rows, nbrs):
    """G: chart change (5x5) applied to all vectors.  point: vector, plane: rows,
    nbrs: list of (line rows, hyperplane rows).  Returns list of ([h],[w]) or None if
    chart is bad."""
    def tr(v):
        return matvec(F, G, v)
    P = tr(point)
    if P[0] == 0:
        return None
    P = tuple(F.mul(F.inv(P[0]), c) for c in P)
    Pi = [tr(r) for r in plane_rows]
    Z = [r[:3] for r in Pi]
    if len(rref(F, Z)) < 3:
        return None
    out = []
    for line_rows, hyp_rows in nbrs:
        Lr = [tr(r) for r in line_rows]
        # projection to K^3 is span(z, (0,v))
        proj = rref(F, [r[:3] for r in Lr])
        assert len(proj) == 2
        vv = None
        for c1, c2 in product(range(F.q), repeat=2):
            u = tuple(F.add(F.mul(c1, proj[0][i]), F.mul(c2, proj[1][i])) for i in range(3))
            if any(u) and u[0] == 0:
                vv = (u[1], u[2])
                break
        w = normalize(F, (F.neg(vv[1]), vv[0]))
        Hr = [tr(r) for r in hyp_rows]
        hh = None
        for y in projective_points(F, 2):
            if span_contains(F, Hr, (0, 0, 0) + y):
                hh = y
                break
        if hh is None:
            return None
        out.append((normalize(F, hh), w))
    return out


def annihilator(F, rows):
    return nullspace(F, list(rows), 5)


def test_frobenius_types():
    for (p, k) in [(2, 3), (3, 2), (2, 4)]:
        F = GF(p, k)
        q = F.q
        exps = [p ** i for i in range(1, k)]
        tested = 0
        for b in exps:
            for rep in range(4):
                # random right vertex (L,H) in K^5
                while True:
                    basis = rand_invertible(F, 5, RNG)
                    break
                p0, p1, q0, q1, extra = [tuple(r) for r in basis]
                Lrows = [p0, p1]
                Hrows = [p0, p1, q0, q1]
                # pairing t -> s with t^b = N(s) on affine parts, N(0)=0
                while True:
                    a_, b_, c_, d_ = (RNG.randrange(q) for _ in range(4))
                    if F.sub(F.mul(a_, d_), F.mul(b_, c_)):
                        break
                pairs = []  # (point vec, plane rows)
                for s in range(q):
                    den = F.add(F.mul(c_, s), d_)
                    if den == 0:
                        continue
                    Ns = F.mul(F.add(F.mul(a_, s), b_), F.inv(den))
                    # t = Ns^(q/b)
                    t = F.pow(Ns, q // b)
                    assert F.pow(t, b) == Ns
                    X = tuple(F.add(p0[i], F.mul(t, p1[i])) for i in range(5))
                    plane = Lrows + [tuple(F.add(q0[i], F.mul(s, q1[i])) for i in range(5))]
                    pairs.append((X, plane))
                # dual left vertex: point H^perp, plane L^perp, nbrs (Pi^perp, X^perp)
                Hp = annihilator(F, Hrows)
                Lp = annihilator(F, Lrows)
                assert len(Hp) == 1 and len(Lp) == 3
                nbrs = [(annihilator(F, pl), annihilator(F, [X])) for X, pl in pairs]
                for _ in range(20):
                    G = rand_invertible(F, 5, RNG)
                    data = left_local_data(F, G, Hp[0], Lp, nbrs)
                    if data is not None:
                        break
                assert data is not None
                good_b = mobius_fit(F, [(w, pw(F, hh, b)) for hh, w in data])
                good_qb = mobius_fit(F, [(w, pw(F, hh, q // b)) for hh, w in data])
                assert good_b, "dual left relation [h']^b = M[w'] failed"
                if b != q // b:
                    assert not good_qb, "exponent landed on the wrong side"
                # invariance of type under an independent chart change
                for _ in range(20):
                    G2 = rand_invertible(F, 5, RNG)
                    data2 = left_local_data(F, G2, Hp[0], Lp, nbrs)
                    if data2 is not None:
                        break
                assert mobius_fit(F, [(w, pw(F, hh, b)) for hh, w in data2])
                # Section 5 inversion t = N~(s^(q/b))
                n_ = q // b
                Nt = [F.pow(a_, n_), F.pow(b_, n_), F.pow(c_, n_), F.pow(d_, n_)]
                for s in range(q):
                    den = F.add(F.mul(c_, s), d_)
                    if den == 0:
                        continue
                    t = F.pow(F.mul(F.add(F.mul(a_, s), b_), F.inv(den)), q // b)
                    S = F.pow(s, n_)
                    t2 = F.mul(F.add(F.mul(Nt[0], S), Nt[1]), F.inv(F.add(F.mul(Nt[2], S), Nt[3])))
                    assert t == t2
                tested += 1
        log(f"E q={q}: {tested} right vertices with t^b=N(s), b in {exps}: dual left pairing "
            f"satisfies [h']^b=M[w'] (and NOT [h']^(q/b)=M[w'] when b!=q/b), type stable under "
            f"chart change, and t=N~(s^(q/b)) holds")


# --------------------------------------------- F. polynomial kernel identities
def poly_kernel_dim(p, R, shift_mono):
    """dimension of {(P1,P2) homogeneous deg R : P1*m1 + P2*m2 = 0} over GF(p)
    where (m1,m2) = shift_mono = (v1^e, v2^e)."""
    e = shift_mono
    # unknowns: coefficients of P1 (R+1) and P2 (R+1); P_i = sum c_j v1^j v2^(R-j)
    # product degree R+e, monomial v1^a v2^(R+e-a)
    nun = 2 * (R + 1)
    rows = []
    for a in range(R + e + 1):
        row = [0] * nun
        # P1*v1^e : v1^(j+e)
        j = a - e
        if 0 <= j <= R:
            row[j] = 1
        # P2*v2^e : v1^j v2^(R-j+e) -> a=j
        j = a
        if 0 <= j <= R:
            row[R + 1 + j] = 1
        rows.append(row)
    F = GF(p)
    return len(nullspace(F, rows, nun))


def test_kernels():
    for p in (2, 3, 5):
        for i in range(0, 4):
            R = p ** i
            if R > 30:
                continue
            assert poly_kernel_dim(p, R, R) == 1  # only (-v2^R, v1^R)
        for b in range(1, 12):
            assert poly_kernel_dim(p, b, 1) == b  # P = D(v) w, deg D = b-1
    log("F1 p=2,3,5: {P homog deg R: P v^[R]=0} is 1-dim (R p-power <=27); "
        "{P deg b: P v=0} = D(v) w has dim b (b<=11)")
    # Lemma core: kappa (T-alpha)^e - 1 = kappa (T-beta)^e forces e to be a p-power
    for (p, k) in [(2, 2), (2, 3), (3, 2), (2, 4), (5, 2), (3, 3)]:
        F = GF(p, k)
        q = F.q
        found = set()
        bad = 0
        for e in range(1, q + 1):
            table = {tuple(poly_pow_lin(F, beta, e)): beta for beta in range(q)}
            for kappa in range(1, q):
                ik = F.inv(kappa)
                for alpha in range(q):
                    c = poly_pow_lin(F, alpha, e)
                    c[0] = F.sub(c[0], ik)
                    if tuple(c) in table:
                        found.add(e)
                        m = e
                        while m % p == 0:
                            m //= p
                        if m != 1:
                            bad += 1
        assert bad == 0
        log(f"F2 q={q}: kappa(T-a)^e - 1 = kappa(T-b)^e solvable (e<=q) only for e in "
            f"{sorted(found)}: all p-powers (core step of the pairing lemma)")


def poly_pow_lin(F, alpha, e):
    """coefficients (low->high) of (T - alpha)^e."""
    c = [1]
    for _ in range(e):
        new = [0] * (len(c) + 1)
        for i, x in enumerate(c):
            new[i + 1] = F.add(new[i + 1], x)
            new[i] = F.sub(new[i], F.mul(alpha, x))
        c = new
    return c


# ---------------------- G. agreement bound in the a,b>1, ab<=q bad component
def test_cross_product_agreement():
    for (p, k, a, b) in [(2, 3, 2, 2), (2, 3, 4, 2), (3, 2, 3, 2), (3, 2, 3, 3),
                         (2, 4, 2, 2), (2, 4, 4, 2), (2, 4, 8, 2)]:
        F = GF(p, k)
        q = F.q
        assert a * b <= q
        pts = projective_points(F, 2)
        # J = M w(v), random invertible M
        M = rand_invertible(F, 2, RNG)
        target = {}
        for v in pts:
            w = (F.neg(v[1]), v[0])
            J = matvec(F, M, w)
            target[v] = pw(F, J, q // a)  # [h] = [J^{q/a}]
        best = 0
        deg = b - 1
        mons = [(j, deg - j) for j in range(deg + 1)]
        monval = {v: [F.mul(F.pow(v[0], i), F.pow(v[1], j)) for i, j in mons] for v in pts}
        evals = [[F.dot(cf, monval[v]) for v in pts]
                 for cf in product(range(q), repeat=len(mons))]
        tg = [target[v] for v in pts]
        for e1 in evals:
            for e2 in evals:
                agree = 0
                for x, y, (h1, h2) in zip(e1, e2, tg):
                    if (x or y) and F.mul(x, h2) == F.mul(y, h1):
                        agree += 1
                if agree > best:
                    best = agree
        bound = min(a * (b - 1) + 1, b - 1 + q // a)
        assert best <= bound, (q, a, b, best, bound)
        log(f"G q={q} a={a} b={b}: max #directions where a degree-(b-1) column D_* has "
            f"[D_*]=[h] (with [h]^a=M[w]) is {best} <= min(a(b-1)+1, b-1+q/a)={bound}")


# ---------------- H. Frobenius-additive Taylor coefficient used in (4) / §4
def test_taylor_coefficient():
    for (p, k) in [(2, 2), (3, 1), (2, 3), (3, 2)]:
        F = GF(p, k)
        q = F.q
        for r in [p ** i for i in range(0, 3)]:
            for rep in range(20):
                # random G(U1,U2,U3,S1,S2) with up to 8 monomials, degree <= 2r+2
                mons = []
                for _ in range(8):
                    e = tuple(RNG.randrange(0, 3) for _ in range(3)) + \
                        tuple(RNG.randrange(0, 3) for _ in range(2))
                    mons.append((e, RNG.randrange(1, q)))
                U = [RNG.randrange(q) for _ in range(3)]
                S = [RNG.randrange(q) for _ in range(2)]
                ell = [RNG.randrange(q) for _ in range(3)]
                eta = [RNG.randrange(q) for _ in range(2)]
                N = 6 * r + 10

                def series_eval(with_eta):
                    tot = [0] * N
                    for e, c in mons:
                        term = [0] * N
                        term[0] = c
                        for i in range(3):
                            base = [0] * N
                            base[0] = U[i]
                            base[1] = ell[i]
                            for _ in range(e[i]):
                                term = mulser(F, term, base, N)
                        for i in range(2):
                            base = [0] * N
                            base[0] = S[i]
                            if with_eta and r < N:
                                base[r] = F.add(base[r], eta[i])
                            for _ in range(e[3 + i]):
                                term = mulser(F, term, base, N)
                        tot = [F.add(x, y) for x, y in zip(tot, term)]
                    return tot

                full = series_eval(True)
                plain = series_eval(False)
                grad = [0, 0]
                for e, c in mons:
                    for i in range(2):
                        if e[3 + i] == 0:
                            continue
                        val = F.mul(c, e[3 + i] % p)
                        for j in range(3):
                            val = F.mul(val, F.pow(U[j], e[j]))
                        for j in range(2):
                            val = F.mul(val, F.pow(S[j], e[3 + j] - (1 if j == i else 0)))
                        grad[i] = F.add(grad[i], val)
                # with S-exponents arbitrary, [s^r] full = [s^r] plain + grad.eta only when r=1
                assert full[r] == F.add(plain[r], F.dot(grad, eta))
                # for a G in variables S that will be fed V^[r]: test the actual claim with
                # S := V^[r], eta := y^r w^[r] (Frobenius additivity)
        # direct check of (V + s y w)^[r] = V^[r] + s^r y^r w^[r]
        for r in [p ** i for i in range(0, 3)]:
            for _ in range(50):
                V = RNG.randrange(q); y = RNG.randrange(q); w = RNG.randrange(q)
                ser = [0] * (r + 2)
                ser[0] = V
                ser[1] = F.mul(y, w)
                pw_ = [1] + [0] * (r + 1)
                for _ in range(r):
                    pw_ = mulser(F, pw_, ser, r + 2)
                expect = [0] * (r + 2)
                expect[0] = F.pow(V, r)
                expect[r] = F.add(expect[r], F.pow(F.mul(y, w), r)) if r > 0 else expect[r]
                if r == 1:
                    expect = [V, F.mul(y, w), 0]
                assert pw_ == expect
        log(f"H q={q}: [s^r]G(U+sl,S+s^r eta)=[s^r]G(U+sl,S)+grad_S G.eta and (V+s y w)^r = V^r + s^r (y w)^r "
            f"for r in p-powers <= p^2 (random)")


def mulser(F, a, b, N):
    out = [0] * N
    for i, x in enumerate(a):
        if not x:
            continue
        for j in range(N - i):
            y = b[j]
            if y:
                out[i + j] = F.add(out[i + j], F.mul(x, y))
    return out


# --------------------------------------------------- I. exponent arithmetic
def test_exponents():
    fr = Fraction
    # v10 §6
    e = fr(1, 1600)
    assert 1 - 25 * e > 0           # delta^25 q -> infinity
    assert 3 - 3 * e > fr(5, 2)     # delta^3 q^3 >> q^{5/2}
    assert 5 - 16 * e == fr(499, 100)
    # v9 §5
    assert 5 - 16 * fr(1, 80) == fr(24, 5)
    # plane_review §1
    e2 = fr(1, 10)
    assert 1 - 10 * e2 >= 0 and fr(1, 2) - 5 * e2 >= 0  # T^2/q = delta^10 q ; T/sqrt q
    assert 3 * e2 <= fr(3, 10)
    log("I1 exponent identities: v10 delta=q^-1/1600 gives delta^16 q^5 = q^4.99, "
        "delta^25 q->inf, delta^3q^3>>q^5/2; v9 1/80 <-> 24/5; plane_review thresholds "
        "need delta q^(1/10) -> inf (boundary cases tight, rely on omega(1) slack)")
    # plane_review Sum_{a,b} W(a,b) / q^{9/10}
    worst = 0
    for p in [2, 3, 5, 7, 11, 13, 101, 1009]:
        for k in range(1, 61):
            q = p ** k
            if q > 10 ** 60:
                break
            d = 10 * q ** 0.8
            ps = [p ** i for i in range(0, k + 1) if p ** i <= d]
            S = 0.0
            for a in ps:
                for b in ps:
                    if a * b <= q:
                        S += q ** 0.8 * min(a, b) ** 0.2
                    else:
                        S += q ** 0.8
            worst = max(worst, S / (q ** 0.9 * (1 + 0 * k)))
    log(f"I2 plane_review: max over tested q=p^k of sum_(a,b) W(a,b)/q^0.9 = {worst:.1f} "
        f"(bounded; includes the (log q)^2 q^0.8 part)")
    # plane_review §3 degree bookkeeping
    viol = 0
    for p in [2, 3, 5, 7]:
        for k in range(2, 80):
            q = p ** k
            for j in range(0, k // 2 + 1):
                b = p ** j
                DX = 10 * q ** 0.8 * b ** 0.2
                D = 10 * q ** 0.8 * b ** -0.8
                m = 1000 * q ** 0.8 * b ** 0.2
                monos = int(DX) ** 4 / 24 * (int(D) + 1)  # <= binom(DX+4,4)(D+1)
                if not (monos > 2 * q ** 4):
                    viol += 1
                if not (DX + b * (D + 1) + 1 < 0.9 * m):
                    viol += 1
                if b > 1 and not (1 + b + (q * b) ** 0.5 < 0.4 * m):
                    viol += 1
    log(f"I3 plane_review §3 bookkeeping (monomials>2q^4, D_X+b(D+1)<m, cross-product "
        f"degree < m/2) over p in 2,3,5,7, k<80, b=p^j<=sqrt q: {viol} violations")
    # v10 thresholds: how large must q be for D_X q^3 < q^3.99/(1+log2 q)^2 ?
    x = 1.0
    while 0.01 * x < 2 * log2(1 + x):
        x *= 1.01
    log(f"I4 v10 needs q^0.01 > (1+log2 q)^2, i.e. log2 q > {x:.0f}; "
        f"finite q absorbed into the implied constant (purely asymptotic statement)")


def main():
    test_planar_lemma()
    test_path_identities()
    test_extraction_identities()
    test_pencil_param()
    test_frobenius_types()
    test_kernels()
    test_cross_product_agreement()
    test_taylor_coefficient()
    test_exponents()
    log("ALL LOCAL CHECKS PASSED (no asymptotic statement is tested)")


if __name__ == "__main__":
    main()
