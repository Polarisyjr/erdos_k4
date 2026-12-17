"""Minimal finite field GF(p^k) with table arithmetic, written for the A_review referee.
Elements are ints 0..q-1 encoding base-p digit vectors (low digit = constant term)."""
import numpy as np

IRRED = {  # monic irreducible polys, coefficients low->high (without leading 1)
    (3, 2): [1, 0],      # x^2 + 1
    (5, 2): [2, 0],      # x^2 + 2   (2 nonsquare mod 5)
    (2, 2): [1, 1],
    (3, 3): [1, 2, 0],   # x^3 + 2x + 1
}

def factor_q(q):
    for p in range(2, q + 1):
        if q % p == 0:
            k, m = 0, q
            while m % p == 0:
                m //= p; k += 1
            assert m == 1, "not a prime power"
            return p, k

class GF:
    def __init__(self, q):
        self.q = q
        self.p, self.k = factor_q(q)
        p, k = self.p, self.k
        def vec(x):
            return [(x // p**i) % p for i in range(k)]
        def enc(v):
            return sum(c * p**i for i, c in enumerate(v))
        add = np.zeros((q, q), dtype=np.int64)
        mul = np.zeros((q, q), dtype=np.int64)
        for x in range(q):
            vx = vec(x)
            for y in range(q):
                vy = vec(y)
                add[x, y] = enc([(a + b) % p for a, b in zip(vx, vy)])
                if k == 1:
                    mul[x, y] = (x * y) % p
                else:
                    prod = [0] * (2 * k - 1)
                    for i, a in enumerate(vx):
                        for j, b in enumerate(vy):
                            prod[i + j] = (prod[i + j] + a * b) % p
                    red = IRRED[(p, k)]
                    for deg in range(2 * k - 2, k - 1, -1):
                        c = prod[deg]
                        if c:
                            prod[deg] = 0
                            for i, rc in enumerate(red):
                                prod[deg - k + i] = (prod[deg - k + i] - c * rc) % p
                    mul[x, y] = enc(prod[:k])
        self.add, self.mul = add, mul
        self.neg = np.array([int(np.where(add[x] == 0)[0][0]) for x in range(q)])
        self.inv = np.zeros(q, dtype=np.int64)
        for x in range(1, q):
            self.inv[x] = int(np.where(mul[x] == 1)[0][0])
        # sanity: field axioms (associativity spot check, distributivity, no zero divisors)
        for x in range(1, q):
            assert all(mul[x, y] != 0 for y in range(1, q))
        rng = np.random.default_rng(0)
        for _ in range(200):
            x, y, z = rng.integers(0, q, 3)
            assert mul[x, add[y, z]] == add[mul[x, y], mul[x, z]]
            assert mul[mul[x, y], z] == mul[x, mul[y, z]]
        # absolute trace to F_p
        tr = np.zeros(q, dtype=np.int64)
        for x in range(q):
            s, y = 0, x
            for _ in range(k):
                s = add[s, y]
                yy = y
                for _ in range(p - 1):
                    yy = mul[yy, y]
                y = yy  # y^p
            assert s < p  # lies in prime field: encoded as constant digit
            tr[x] = s
        self.tr = tr
        self.squares = set(int(mul[x, x]) for x in range(1, q))
    def sub(self, x, y):
        return self.add[x, self.neg[y]]
    def div(self, x, y):
        return self.mul[x, self.inv[y]]
    def psi(self, x):
        return np.exp(2j * np.pi * self.tr[x] / self.p)
