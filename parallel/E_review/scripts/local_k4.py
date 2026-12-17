"""Referee E: local graph G_X of F_alpha built directly from K^4 point intersections.
Lines of F_alpha: (x, a x + b, alpha(a,b,e) x + d, b x + e).  Vertex at base point X:
(star line l_s through X, point P on l_s at time x0+u (u!=0), second line L through P with
Wenger slope m != s); coordinates (u, r, s), r = (s-m) u.  Two vertices are adjacent iff
their second lines share a point other than P, P' (the 'far point')."""
from collections import defaultdict
from itertools import combinations
import numpy as np
from gf import GF

class Poly:
    """polynomial in (a,b,e) over GF: dict {(i,j,k): coef}"""
    def __init__(self, K, terms=None):
        self.K = K; self.t = {}
        for mon, c in (terms or {}).items():
            c = int(c)
            if c: self.t[mon] = c
    def __add__(self, o):
        out = dict(self.t)
        for mon, c in o.t.items():
            out[mon] = self.K.a(out.get(mon, 0), c)
        return Poly(self.K, out)
    def __mul__(self, o):
        out = {}
        for m1, c1 in self.t.items():
            for m2, c2 in o.t.items():
                mon = tuple(x + y for x, y in zip(m1, m2))
                out[mon] = self.K.a(out.get(mon, 0), self.K.m(c1, c2))
        return Poly(self.K, out)
    def pw(self, n):
        out = Poly(self.K, {(0, 0, 0): 1})
        for _ in range(n): out = out * self
        return out
    def ev(self, a, b, e):
        K = self.K; z = 0
        for (i, j, k), c in self.t.items():
            z = K.add[z, K.m(c, pw(K, a, i), pw(K, b, j), pw(K, e, k))]
        return int(z)
    def compose(self, A, B, E):
        out = Poly(self.K, {})
        for (i, j, k), c in self.t.items():
            out = out + Poly(self.K, {(0, 0, 0): c}) * A.pw(i) * B.pw(j) * E.pw(k)
        return out
    def coef(self, mon): return self.t.get(mon, 0)

def pw(K, x, n):
    z = 1
    for _ in range(n): z = K.mul[z, x]
    return z

def lin(K, ca, cb, ce, c0):
    return Poly(K, {(1, 0, 0): ca, (0, 1, 0): cb, (0, 0, 1): ce, (0, 0, 0): c0})

def local_poly(al, x0, y0, w0):
    """alpha_loc(a,b,e) = alpha(a, b - x0 a + y0, e - 2 x0 b + x0^2 a + w0 - x0 y0)"""
    K = al.K
    Aa = lin(K, 1, 0, 0, 0)
    Bb = lin(K, K.neg[x0], 1, 0, y0)
    Ee = lin(K, K.m(x0, x0), K.neg[K.a(x0, x0)], 1, K.s(w0, K.m(x0, y0)))
    return al.compose(Aa, Bb, Ee)

def local_coeffs(al_loc):
    g = al_loc.coef
    return dict(A=g((2, 0, 0)), B=g((1, 1, 0)), C=g((0, 2, 0)), D=g((1, 0, 1)),
                E=g((0, 1, 1)), F=g((0, 0, 2)), H=g((0, 0, 1)))

def Psi(K, c, x):
    # A - B x + (C+D) x^2 - E x^3 + F x^4
    x2 = K.m(x, x); x3 = K.m(x2, x); x4 = K.m(x3, x)
    return K.a(c['A'], K.neg[K.m(c['B'], x)], K.m(K.a(c['C'], c['D']), x2),
               K.neg[K.m(c['E'], x3)], K.m(c['F'], x4))

def build_local(al, X, check_quads=True):
    """returns vertices list [(u,r,s)], index dict, edge list [(i,j,two_time)], stats"""
    K = al.K; q = K.q
    x0, y0, z0, w0 = X
    verts, idx = [], {}
    far = defaultdict(list)
    second = {}
    for s in range(q):
        bs = K.s(y0, K.m(s, x0)); es = K.s(w0, K.m(bs, x0)); cs = al.ev(s, bs, es)
        for u in range(1, q):
            xP = K.a(x0, u)
            P = (xP, K.a(y0, K.m(s, u)), K.a(z0, K.m(cs, u)), K.a(w0, K.m(bs, u)))
            for m in range(q):
                if m == s: continue
                r = K.m(K.s(s, m), u)
                b1 = K.s(P[1], K.m(m, xP)); e1 = K.s(P[3], K.m(b1, xP))
                c1 = al.ev(m, b1, e1); d1 = K.s(P[2], K.m(c1, xP))
                key = (u, r, s)
                i = len(verts); verts.append(key); idx[key] = i
                second[i] = (m, b1, c1, d1, e1, P)
                for x in range(q):
                    if x == xP: continue
                    Q = (x, K.a(K.m(m, x), b1), K.a(K.m(c1, x), d1), K.a(K.m(b1, x), e1))
                    far[Q].append(i)
    edges = set()
    bad = 0
    for Q, grp in far.items():
        for i, j in combinations(grp, 2):
            ui, ri, si = verts[i]; uj, rj, sj = verts[j]
            if check_quads:
                Li, Lj = second[i], second[j]
                pts = {(x0, y0, z0, w0), Li[5], Lj[5], Q}
                if si == sj or Li[:5] == Lj[:5] or len(pts) < 4:
                    bad += 1
            edges.add((min(i, j), max(i, j), ui == uj))
    return verts, idx, sorted(edges), bad

def formula_edges(K, c, verts, idx):
    """paper's rule: u!=v, r!=t, ru!=tv, s'=s+delta, R=0 (four-time edges only)"""
    q = K.q
    out = set()
    A_, B_, D_, H_ = c['A'], c['B'], c['D'], c['H']
    for u in range(1, q):
        for v in range(1, q):
            if u == v: continue
            for r in range(1, q):
                for t in range(1, q):
                    if r == t: continue
                    den = K.s(K.m(r, u), K.m(t, v))
                    if den == 0: continue
                    uv = K.m(u, v)
                    delta = K.d(K.m(r, t, K.s(u, v), K.s(u, v)), K.m(uv, den))
                    br = K.a(K.d(A_, u), K.d(A_, v), K.neg[B_], K.m(D_, v))
                    rest = K.a(K.neg[K.m(delta, br)], K.neg[K.d(K.m(r, Psi(K, c, u)), K.m(u, u))],
                               K.d(K.m(t, Psi(K, c, v)), K.m(v, v)))
                    for s in range(q):
                        Rv = K.a(K.m(K.a(K.m(D_, s), H_), K.s(u, v)), rest)
                        if Rv == 0:
                            i = idx[(u, r, s)]; j = idx[(v, t, K.a(s, delta))]
                            out.add((min(i, j), max(i, j)))
    return out
