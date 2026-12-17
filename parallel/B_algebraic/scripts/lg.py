"""Route B core: local graphs G_{X0}[alpha] for slope fields F_alpha over prime fields.

Two independent constructions:
  brute(...)   -- directly in K^4: vertices (star line, point P, second line L), edge iff
                  far sets (L minus P) intersect (round 11a Lemma 1.1, set-packing form).
  formula(...) -- Wenger clique/matching structure (round 10a Lemma 1.1) + retention rule
                  (round 10a Lemma 1.2), labels read off alpha on the actual lines through X0.
Vertex coordinates (u, r, s): s = star slope, u = time offset of P, r = (s - m) u.
Index = ((u-1)(p-1) + (r-1)) p + s.
alpha: python function alpha(a, b, e, p) on int64 numpy arrays, returning values mod p
(may return -1 for 'undefined' -> treated via fallback value 0 by caller).
"""
import numpy as np

def inv_table(p):
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)
    return inv

def vidx(p, u, r, s):
    return ((u - 1) * (p - 1) + (r - 1)) * p + s

def labels(alpha, p, X0):
    """b0[s] and B[u,r,s] for base point X0 = (x0, y0, w0)."""
    x0, y0, w0 = X0
    inv = inv_table(p)
    s = np.arange(p, dtype=np.int64)
    bst = (y0 - s * x0) % p
    est = (w0 - bst * x0) % p
    b0 = alpha(s, bst, est, p) % p
    U, R, S = np.meshgrid(np.arange(1, p), np.arange(1, p), np.arange(p), indexing='ij')
    U = U.astype(np.int64); R = R.astype(np.int64); S = S.astype(np.int64)
    m = (S - R * inv[U]) % p
    xP = (x0 + U) % p
    yP = (y0 + S * U) % p
    wP = (w0 + bst[S] * U) % p
    b2 = (yP - m * xP) % p
    e2 = (wP - b2 * xP) % p
    B = alpha(m, b2, e2, p) % p
    return b0, B  # B shape (p-1, p-1, p)

def formula_edges(alpha, p, X0):
    inv = inv_table(p)
    b0, B = labels(alpha, p, X0)
    us = np.arange(1, p)
    lam = ((b0[None, None, :] - B) * inv[us][None, :, None]) % p  # index [u-1, r-1, s]
    E = []
    s = np.arange(p, dtype=np.int64)
    # clique edges
    for u in range(1, p):
        for r in range(1, p):
            L = lam[u - 1, r - 1]
            for s1 in range(p):
                for s2 in range(s1 + 1, p):
                    if L[s1] == L[s2]:
                        E.append((vidx(p, u, r, s1), vidx(p, u, r, s2)))
    # four-time edges
    for u in range(1, p):
        for r in range(1, p):
            for u2 in range(1, p):
                if u2 == u:
                    continue
                for r2 in range(1, p):
                    if r2 == r:
                        continue
                    D0 = (r * u - r2 * u2) % p
                    if D0 == 0:
                        continue
                    if (u, r) > (u2, r2):
                        continue
                    delta = (r2 * inv[u2] - r * inv[u] + (r - r2) ** 2 * inv[D0]) % p
                    gam = ((u * inv[r2] - u2 * inv[r]) * inv[(u2 - u) % p]) % p
                    s2 = (s + delta) % p
                    lhs = (lam[u - 1, r - 1, s] - lam[u2 - 1, r2 - 1, s2]) % p
                    rhs = (gam * (b0[s2] - b0[s])) % p
                    ok = np.nonzero(lhs == rhs)[0]
                    for s1 in ok:
                        E.append((vidx(p, u, r, s1), vidx(p, u2, r2, int(s2[s1]))))
    return E

def formula_edges_fast(alpha, p, X0):
    """Vectorised version of formula_edges; returns int64 arrays (i, j) with i<j."""
    inv = inv_table(p)
    b0, B = labels(alpha, p, X0)
    us = np.arange(1, p)
    lam = ((b0[None, None, :] - B) * inv[us][None, :, None]) % p
    n = p * (p - 1) ** 2
    lamf = lam.reshape(-1)
    I = []; J = []
    s = np.arange(p, dtype=np.int64)
    # clique edges: group equal lambda within clique
    for c in range((p - 1) ** 2):
        L = lamf[c * p:(c + 1) * p]
        order = np.argsort(L, kind='stable')
        Ls = L[order]
        # pairs with equal values
        start = 0
        while start < p:
            end = start
            while end + 1 < p and Ls[end + 1] == Ls[start]:
                end += 1
            if end > start:
                grp = order[start:end + 1]
                for a in range(len(grp)):
                    for b in range(a + 1, len(grp)):
                        I.append(c * p + grp[a]); J.append(c * p + grp[b])
            start = end + 1
    # four-time edges: vectorise over (u2, r2) for each (u, r)
    U2, R2 = np.meshgrid(np.arange(1, p), np.arange(1, p), indexing='ij')
    U2 = U2.reshape(-1).astype(np.int64); R2 = R2.reshape(-1).astype(np.int64)
    for u in range(1, p):
        for r in range(1, p):
            ci = (u - 1) * (p - 1) + (r - 1)
            cj = (U2 - 1) * (p - 1) + (R2 - 1)
            D0 = (r * u - R2 * U2) % p
            mask = (U2 != u) & (R2 != r) & (D0 != 0) & (cj > ci)
            u2 = U2[mask]; r2 = R2[mask]; D0m = D0[mask]; cjm = cj[mask]
            if len(u2) == 0:
                continue
            delta = (r2 * inv[u2] - r * inv[u] + (r - r2) ** 2 % p * inv[D0m]) % p
            gam = ((u * inv[r2] - u2 * inv[r]) % p * inv[(u2 - u) % p]) % p
            S2 = (s[None, :] + delta[:, None]) % p           # (k, p)
            lam1 = lamf[ci * p + s][None, :]
            lam2 = lamf[cjm[:, None] * p + S2]
            lhs = (lam1 - lam2) % p
            rhs = (gam[:, None] * (b0[S2] - b0[s][None, :])) % p
            kk, ss = np.nonzero(lhs == rhs)
            I.extend((ci * p + ss).tolist()); J.extend((cjm[kk] * p + S2[kk, ss]).tolist())
    return np.array(I, dtype=np.int64), np.array(J, dtype=np.int64), n

def brute_edges(alpha, p, X0, z0=0):
    """Direct K^4 construction."""
    x0, y0, w0 = X0
    inv = inv_table(p)
    far = {}
    for s in range(p):
        bst = (y0 - s * x0) % p; est = (w0 - bst * x0) % p
        cst = int(alpha(np.array([s]), np.array([bst]), np.array([est]), p)[0]) % p
        for u in range(1, p):
            xP = (x0 + u) % p; yP = (y0 + s * u) % p; wP = (bst * xP + est) % p
            zP = (z0 + cst * u) % p
            for m in range(p):
                if m == s:
                    continue
                r = ((s - m) * u) % p
                b2 = (yP - m * xP) % p; e2 = (wP - b2 * xP) % p
                c2 = int(alpha(np.array([m]), np.array([b2]), np.array([e2]), p)[0]) % p
                v = vidx(p, u, r, s)
                for x in range(p):
                    if x == xP:
                        continue
                    pt = (x, (m * x + b2) % p, (c2 * (x - xP) + zP) % p, (b2 * x + e2) % p)
                    far.setdefault(pt, []).append(v)
    E = set()
    for pt, vs in far.items():
        for a in range(len(vs)):
            for b in range(a + 1, len(vs)):
                i, j = vs[a], vs[b]
                E.add((min(i, j), max(i, j)))
    return E

# ---------- test fields ----------
def poly(coeffs):
    """coeffs: dict {(i,j,k): c} meaning c a^i b^j e^k."""
    def f(a, b, e, p):
        a = np.asarray(a, dtype=np.int64) % p; b = np.asarray(b, dtype=np.int64) % p; e = np.asarray(e, dtype=np.int64) % p
        out = np.zeros(np.broadcast(a, b, e).shape, dtype=np.int64)
        for (i, j, k), c in coeffs.items():
            out = (out + c * (pow_arr(a, i, p) * pow_arr(b, j, p) % p) % p * pow_arr(e, k, p)) % p
        return out
    return f

def pow_arr(x, k, p):
    out = np.ones_like(x)
    for _ in range(k):
        out = out * x % p
    return out

def alpha0(a, b, e, p):
    """-ab + b^3/e, value 0 where e = 0."""
    a = np.asarray(a, dtype=np.int64) % p; b = np.asarray(b, dtype=np.int64) % p; e = np.asarray(e, dtype=np.int64) % p
    inv = inv_table(p)
    out = (-a * b + b * b % p * b % p * inv[e]) % p
    return np.where(e == 0, 0, out)
