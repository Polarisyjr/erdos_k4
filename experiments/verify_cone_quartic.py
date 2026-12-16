"""Finite-field checks for conlon_cone_quartic.md. Run with python3."""
from itertools import product
from random import Random
from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q):
    _, mul = field(q)
    K = range(q)
    rng = Random(q + 70)
    random_element = lambda: rng.randrange(q)
    sq = [mul(a, a) for a in K]
    root = [sq.index(a) for a in K]
    inv = [0] + [next(b for b in K if mul(a, b) == 1) for a in range(1, q)]
    cube = [mul(sq[a], a) for a in K]
    fourth = [sq[sq[a]] for a in K]

    def character(x):
        tr = 0
        for _ in range(q.bit_length() - 1):
            tr ^= x
            x = sq[x]
        assert tr in (0, 1)
        return 1 - 2 * tr

    psi = [[character(mul(a, b)) for b in K] for a in K]
    checks = edges = 0
    for trial in range(2400):
        D = rng.randrange(1, q)
        V, C, U0, U1, U2, U4, lam = [random_element() for _ in range(7)]
        L = mul(V, sq[lam]) ^ mul(D, lam) ^ U4
        if not L:
            continue
        r = mul(L, inv[D])
        W = mul(mul(V, sq[r]), inv[L])
        v, kap, s, i, z, zp, c = [random_element() for _ in range(7)]
        t = rng.randrange(1, q)
        group = kap ^ sq[s] ^ mul(t, s)
        P = group ^ mul(W, sq[t])
        B = mul(mul(C, r), mul(t, inv[L]))

        def plus(x, y):
            a, d = x
            b, f = y
            return a ^ b, d ^ f ^ mul(t, mul(a, b))

        def line(a, height, right):
            k_star = group ^ mul(t, a)
            kappa = k_star ^ sq[a]
            w = sq[height] ^ mul(W, fourth[a]) ^ mul(kappa, sq[a])
            d = mul(w, inv[t]) ^ mul(t, sq[a]) ^ mul(P, a) ^ (B if right else 0)
            # Invert all changes back to the original line.
            u1 = mul(r, v ^ (t if right else 0))
            k1 = mul(r, k_star)
            k = k1 ^ mul(lam, sq[a])
            u = u1 ^ mul(lam, a)
            slope = (mul(V, sq[k]) ^ mul(C ^ mul(D, sq[a]), k)
                     ^ U0 ^ mul(U1, a) ^ mul(U2, sq[a]) ^ mul(U4, fourth[a]))
            e = (mul(mul(r, L), w) ^ mul(lam, slope) ^ mul(U1, u1)
                 ^ mul(U2 ^ mul(C, lam), k1))
            pts = {(x, mul(a, x) ^ u, mul(sq[a], x) ^ k, mul(slope, x) ^ e)
                   for x in K}
            return (a, d), pts

        y1, pts1 = line(s, z, False)
        x1, pts2 = line(c, zp, True)
        b, f = plus(y1, x1)
        assert bool(pts1 & pts2) == (b != 0 and f == cube[b])
        edges += bool(pts1 & pts2)
        y2, _ = line(s ^ t, z ^ mul(i, t), False)
        x, _ = line(i, zp, True)
        assert plus(plus(x, x), plus(y1, y2)) == (t, cube[t])
        assert plus((i, cube[i]), (i ^ t, cube[i ^ t])) == (t, cube[t])
        checks += 1

    # h0 uses integer weights. All Fourier identities below clear denominators.
    h0 = {(u, k, a): rng.randrange(q + 1) for u, k, a in product(K, repeat=3)}
    # Sparse Fourier test of the change of origin, including B=0.
    for lam in K:
        r = rng.randrange(1, q)
        for _ in range(8):
            A, B = random_element(), random_element()
            C = mul(A, lam) ^ root[mul(B, lam)]
            left = sum(h0[mul(r, p) ^ mul(lam, i), mul(r, k) ^ mul(lam, sq[i]), i]
                       * psi[mul(A, r)][p] * psi[mul(B, r)][k]
                       for p, k, i in product(K, repeat=3))
            right = sum(h0[u, k, a] * psi[A][u] * psi[B][k] * psi[C][a]
                        for u, k, a in product(K, repeat=3))
            assert left == right

    for _ in range(80):
        v, s, k0, t = [random_element() for _ in range(4)]
        p = v ^ t
        base = k0 ^ mul(s, t)
        f, g = [[rng.randrange(2) for z in K] for _ in range(2)]
        actual = sum(f[z] * g[z ^ mul(t, i)] * h0[p, base ^ mul(t, i), i]
                     for z, i in product(K, repeat=2))
        expanded = 0
        for beta in K:
            H = sum(h0[p, base ^ mul(t, i), i] * psi[mul(beta, t)][i] for i in K)
            spectral = sum(h0[p, k, i] * psi[alpha][k ^ base]
                           * psi[mul(alpha ^ beta, t)][i]
                           for alpha, k, i in product(K, repeat=3))
            assert q * H == spectral
            expanded += (H * sum(f[z] * psi[beta][z] for z in K)
                         * sum(g[z] * psi[beta][z] for z in K))
        assert q * actual == expanded

    print(f"q={q:2d}  group and line checks={checks}, intersections={edges}, "
          f"origin frequencies={8*q}, Fourier expansions=80")


if __name__ == "__main__":
    for size in (4, 8, 16):
        check(size)
