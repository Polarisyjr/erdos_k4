"""Check coordinate identities from Route A v1. Run with Python 3.8+ without -O."""
from itertools import product
from random import Random

rng = Random(28)
if not __debug__:
    raise RuntimeError("Enable assertions")

for p in [5, 7, 11, 13, 17, 19]:
    H = pow(2, -1, p)
    count = 0
    for m, d, k, t in product(range(p), range(1, p), range(1, p), range(1, p)):
        if (k * k - 4 * d * d) % p == 0:
            continue
        u, y, z, w = [rng.randrange(p) for _ in range(4)]
        v, n = u + t, m + k
        Y, Z = y + t * H * m, z + t * H * (m * m - d * d)
        W = w + t * Y - t * (u + v) * H * H * (m + n) + t * t * d * d * pow(k, -1, p)
        for e in (-d, d):
            a, b = m + e, n + e
            l = t * (H + e * pow(k, -1, p))
            B = y - u * a
            C = B - k * (u + l)
            assert all(
                j % p == 0
                for j in [
                    y + l * a + (t - l) * b - Y - t * H * n,
                    z + l * a * a + (t - l) * b * b - Z - t * H * (n * n - d * d),
                    w + l * B + (t - l) * C - W,
                ]
            )
            assert l % p and (t - l) % p
        count += 1
    print(p, count, "odd transfer OK")

for q, P in [(4, 7), (8, 11), (16, 19)]:
    def mul(x, y):
        r = 0
        while y:
            if y & 1:
                r ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= P
        return r

    count = 0
    for k, x in product(range(1, q), repeat=2):
        h = mul(k, x)
        for a in range(q):
            assert mul(a, x) == h ^ mul(a ^ k, x)
            assert mul(mul(a, a), x) == mul(k, h) ^ mul(mul(a ^ k, a ^ k), x)
            assert mul(h, x) == mul(k, mul(x, x))
            count += 1
    print(q, count, "even intersection OK")
