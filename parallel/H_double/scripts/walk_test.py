"""Numerical proxy for the hypotheses of the general endpoint-counting lemma on the slice-0 local graph
of a polynomial double slope field F_{alpha,phi} over F_p (p prime, moderate size).
 * |N(v)|/p for random vertices v  (generic neighbourhood = curve; ~k*p if k K-rational components)
 * #4-walks(x,y)/p for random endpoint pairs (dominant endpoint map with geometrically irreducible
   generic fibre of dim 1 predicts ~1; 0 for many pairs = non-dominant; ~k = k components).
Heuristic evidence only (数值)."""
import sys, time, random
import numpy as np

FAMS = {
    'P1 contact (b^2-ae+3a^2, b)': (lambda a,b,d,e: b*b - a*e + 3*a*a, lambda a,b,d,e: b),
    'translation (a^2, a^3)':      (lambda a,b,d,e: a*a, lambda a,b,d,e: a*a*a),
    'new (a^2, ad)':               (lambda a,b,d,e: a*a, lambda a,b,d,e: a*d),
    'new (ae+b^2, ad+e^2)':        (lambda a,b,d,e: a*e + b*b, lambda a,b,d,e: a*d + e*e),
    'new (a^2+bd, b^2+ae)':        (lambda a,b,d,e: a*a + b*d, lambda a,b,d,e: b*b + a*e),
}

class Local:
    def __init__(self, p, al, ph, X):
        self.p, self.al, self.ph, self.X = p, al, ph, X
        T, A, U = np.meshgrid(np.arange(p), np.arange(p), np.arange(1, p), indexing='ij')
        self.T, self.A, self.U = T.ravel(), A.ravel(), U.ravel()
        _, bX, dX, eX = X
        Av = np.arange(p)
        self.sc = (al(Av, bX, dX, eX) + 0 * Av) % p; self.sf = (ph(Av, bX, dX, eX) + 0 * Av) % p
        self.inv = np.array([0] + [pow(i, p - 2, p) for i in range(1, p)])
    def line(self, a2, b2, d2, e2):
        p = self.p
        return (a2, b2, int(self.al(a2, b2, d2, e2) % p), d2, int(self.ph(a2, b2, d2, e2) % p), e2)
    def neighbours(self, v):
        p = self.p; a, u, (a2, b2, d2, e2) = v
        _, bX, dX, eX = self.X
        _, _, c2, _, f2, _ = self.line(a2, b2, d2, e2)
        T, A, U = self.T, self.A, self.U
        m = (A != a) & (T != u) & (T != U)
        T, A, U = T[m], A[m], U[m]
        Zy = (b2 + a2 * T) % p; Zz = (d2 + c2 * T) % p; Zw = (e2 + f2 * T) % p
        Py = (bX + A * U) % p; Pz = (dX + self.sc[A] * U) % p; Pw = (eX + self.sf[A] * U) % p
        iv = self.inv[(U - T) % p]
        a3 = (Py - Zy) * iv % p; c3 = (Pz - Zz) * iv % p; f3 = (Pw - Zw) * iv % p
        b3 = (Zy - T * a3) % p; d3 = (Zz - T * c3) % p; e3 = (Zw - T * f3) % p
        ok = (self.al(a3, b3, d3, e3) % p == c3) & (self.ph(a3, b3, d3, e3) % p == f3)
        ok &= ~((a3 == a2) & (b3 == b2) & (d3 == d2) & (e3 == e2))          # L3 != L
        ok &= ~((a3 == A) & (b3 == bX) & (d3 == dX) & (e3 == eX))           # L3 not a star line
        idx = np.nonzero(ok)[0]
        return [(int(A[i]), int(U[i]), (int(a3[i]), int(b3[i]), int(d3[i]), int(e3[i]))) for i in idx]
    def random_vertex(self, rng):
        p = self.p; _, bX, dX, eX = self.X
        while True:
            a = rng.randrange(p); u = rng.randrange(1, p); a2 = rng.randrange(p)
            P = (u, (bX + a * u) % p, (dX + int(self.sc[a]) * u) % p, (eX + int(self.sf[a]) * u) % p)
            b2 = (P[1] - a2 * u) % p
            # host lines through P with slope a2: solve for (d2,e2) by brute force
            D, E = np.meshgrid(np.arange(p), np.arange(p), indexing='ij'); D = D.ravel(); E = E.ravel()
            ok = ((D + self.al(a2, b2, D, E) * u - P[2]) % p == 0) & ((E + self.ph(a2, b2, D, E) * u - P[3]) % p == 0)
            sols = [(int(D[i]), int(E[i])) for i in np.nonzero(ok)[0]]
            sols = [s for s in sols if not (a2 == a and b2 == bX and s == (dX, eX))]
            if sols:
                d2, e2 = rng.choice(sols)
                return (a, u, (a2, b2, d2, e2))

def second(loc, v):
    from collections import Counter
    c = Counter()
    for w in loc.neighbours(v):
        for z in loc.neighbours(w): c[z] += 1
    return c

def main(p, npairs=4, seed=1):
    rng = random.Random(seed)
    for name, (fa, fp) in FAMS.items():
        t0 = time.time()
        X = (0, rng.randrange(p), rng.randrange(p), rng.randrange(p))
        loc = Local(p, fa, fp, X)
        vs = [loc.random_vertex(rng) for _ in range(2 * npairs)]
        nb = [len(loc.neighbours(v)) / p for v in vs]
        s2 = [second(loc, v) for v in vs]
        walks = []
        for i in range(npairs):
            A, B = s2[2 * i], s2[2 * i + 1]
            nA, nB = sum(A.values()), sum(B.values())
            walks.append(sum(A[z] * B[z] for z in A if z in B) * p * (p - 1) ** 2 / max(nA * nB, 1))
        print(f"p={p} {name:30s} X={X}  |N(v)|/p: {' '.join(f'{x:.2f}' for x in nb)}  "
              f"| R=#4walks*|V|/(|N2x||N2y|): {' '.join(f'{x:.2f}' for x in walks)}  [{time.time()-t0:.0f}s]", flush=True)

if __name__ == '__main__':
    for p in [int(s) for s in sys.argv[1:]] or [17]:
        main(p)
