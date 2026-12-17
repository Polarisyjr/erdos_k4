"""Numerical check of the slice-injectivity reduction (Theorem A).
For a quadrilateral-free family L (point-id format), sample random affine coordinates
(x = random nonzero functional, slice H={x=c}, y = random functional independent of x),
and measure: |L'| (non-vertical), C = ordered colliding pairs (same slice point, same y-slope),
kept = #distinct (slice point, y-slope) classes. Compare with
  E C <= S2/q^2 (S2 = sum_P d(d-1)),   kept_bound = (E|L'|)^2/(E|L'| + E C).
"""
import sys, random, itertools
import numpy as np

def decode(p, i):
    return tuple((i // p ** k) % p for k in range(4))

def read(path):
    with open(path) as f:
        np_, n, q = map(int, f.readline().split())
        L = [list(map(int, f.readline().split())) for _ in range(n)]
    return q, L

def main(path, samples=20000, seed=0):
    q, raw = read(path); p = q
    rng = random.Random(seed)
    lines = []
    deg = {}
    for pts in raw:
        P = [decode(p, i) for i in pts]
        A, B = np.array(P[0]), np.array(P[1])
        D = (B - A) % p
        lines.append((A, D))
        for i in pts: deg[i] = deg.get(i, 0) + 1
    M = len(lines)
    S2 = sum(d * (d - 1) for d in deg.values())
    Ls = np.array([l[0] for l in lines]); Ds = np.array([l[1] for l in lines])
    keptS = CS = LpS = 0; kmin = M
    for _ in range(samples):
        while True:
            x = np.array([rng.randrange(p) for _ in range(4)])
            if x.any(): break
        while True:
            y = np.array([rng.randrange(p) for _ in range(4)])
            # y not in span(x)
            if not any(((y - lam * x) % p == 0).all() for lam in range(p)): break
        c = rng.randrange(p)
        xd = Ds @ x % p
        nv = xd != 0
        inv = np.array([pow(int(v), p - 2, p) if v else 0 for v in xd])
        # slice point: A + s D with x(A)+s x(D) = c
        s = ((c - Ls @ x) * inv) % p
        Pts = (Ls + s[:, None] * Ds) % p
        slope = ((Ds @ y) * inv) % p   # y-slope of direction normalised to x=1
        keys = {}
        for i in np.nonzero(nv)[0]:
            k = (tuple(Pts[i]), int(slope[i]))
            keys[k] = keys.get(k, 0) + 1
        Lp = int(nv.sum()); kept = len(keys); C = sum(n * (n - 1) for n in keys.values())
        keptS += kept; CS += C; LpS += Lp; kmin = min(kmin, kept)
    EL, EC, EK = LpS / samples, CS / samples, keptS / samples
    print(f"{path.split('/')[-1]}: q={q} M={M} delta=M/q^4={M/q**4:.4f} S2=sum d(d-1)={S2} (S2/q^6={S2/q**6:.3f})")
    print(f"   E|L'|={EL:.1f} (>= M(1-1/q)={M*(1-1/q):.1f})   E C={EC:.2f}  bound S2/q^2={S2/q**2:.2f}")
    print(f"   E kept={EK:.1f}  Jensen bound (E|L'|)^2/(E|L'|+S2/q^2)={EL**2/(EL+S2/q**2):.1f}  "
          f"worst-case Thm A bound={(M*(1-1/q))**2/(M*(1-1/q)+q**2*(q**4-1)/(q*q-5*q+7)):.1f}  min kept over samples={kmin}")

if __name__ == '__main__':
    for pth in sys.argv[1:]:
        main(pth, samples=4000)
