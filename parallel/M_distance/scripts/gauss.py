# Route M: Gaussian-conjugation counterexample to LDC.
# p = 1 mod 4, iota^2 = -1 mod p. X subset of Z[i] injecting into Z[i]/(pi) = F_p (pi | p, pi -> 0 under a+bi -> a+b*iota).
# Graph: x = a + b*iota, phi(x) = a - b*iota.  Then (phi(x')-phi(x))(x'-x) = (da)^2 + (db)^2 mod p.
# shapes: 'disk' (a^2+b^2 < p/4, no wrap), 'full' (fundamental square of the ideal lattice (pi): D = F_p).
import numpy as np, sys, math
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
def two_sq(p):
    for a in range(1, int(math.isqrt(p)) + 1):
        b2 = p - a * a; b = math.isqrt(b2)
        if b * b == b2: return a, b
def build(p, shape):
    a0, b0 = two_sq(p)
    iota = (-a0 * pow(b0, p - 2, p)) % p  # a0 + b0*iota = 0
    assert (iota * iota + 1) % p == 0
    r = math.isqrt(p) + 2
    A, B = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing='ij'); A = A.ravel(); B = B.ravel()
    if shape == 'disk':
        keep = 4 * (A * A + B * B) < p
    else:  # z = u*pi + v*(i*pi), pi=(a0,b0), i*pi=(-b0,a0); solve: a = u a0 - v b0, b = u b0 + v a0
        u = (A * a0 + B * b0) / p; v = (-A * b0 + B * a0) / p
        keep = (u >= -0.5) & (u < 0.5) & (v >= -0.5) & (v < 0.5)
    A = A[keep]; B = B[keep]
    x = (A + B * iota) % p; y = (A - B * iota) % p
    assert len(set(x.tolist())) == len(x), "not injective"
    return A, B, x, y
def V_from_norms(A, B, p):
    # V\0 = {(da^2+db^2) mod p} over difference set, nonzero
    pts = set(zip(A.tolist(), B.tolist()))
    da = A[:, None] - A[None, :]; db = B[:, None] - B[None, :]
    # difference set can be big; use unique of (da,db)
    key = np.unique((da.astype(np.int64) * 100003 + db).ravel())
    da = key // 100003; db = key - da * 100003
    fix = db > 50000; db[fix] -= 100003; da[fix] += 1
    fix = db < -50000; db[fix] += 100003; da[fix] -= 1
    v = (da * da + db * db) % p
    return set(v[v != 0].tolist())
def V_brute(x, y, p):
    vals = set()
    for i in range(0, len(x), 400):
        v = ((y[None, :] - y[i:i+400, None]) * (x[None, :] - x[i:i+400, None])) % p
        vals |= set(np.unique(v).tolist())
    vals.discard(0); return vals
if __name__ == "__main__":
    mode = sys.argv[1]; ps = [int(a) for a in sys.argv[2:]]
    for p in ps:
        if not (isprime(p) and p % 4 == 1): continue
        for shape in ('disk', 'full'):
            A, B, x, y = build(p, shape)
            n = len(x)
            if mode == 'brute':
                Vb = V_brute(x, y, p); Vn = V_from_norms(A, B, p); assert Vb == Vn
                V = Vb
            else:
                V = V_from_norms(A, B, p)
            f = np.bincount(y, minlength=p).max()
            print(f"p={p} {shape}: |D|={n} (|D|/p={n/p:.3f}) |V\\0|={len(V)} |V|/p={len(V)/p:.4f} |V|/|D|={len(V)/n:.4f} "
                  f"|V|*sqrt(ln p)/p={len(V)*math.sqrt(math.log(p))/p:.3f} maxfibre={f} {'(brute-verified)' if mode=='brute' else ''}", flush=True)
