"""Referee E: minimal GF(q) with full tables (q = p^k, k small).  Elements are ints 0..q-1
(base-p digits = polynomial coefficients, low digit = constant term)."""
import numpy as np

IRRED = {32: [1, 0, 1, 0, 0, 1], 64: [1, 1, 0, 0, 0, 0, 1], 4: [1, 1, 1], 8: [1, 1, 0, 1], 16: [1, 1, 0, 0, 1], 9: [1, 0, 1], 27: [1, 2, 0, 1], 25: [2, 0, 1], 49: [3, 0, 1]}
# coefficient lists low->high, monic.  9: x^2+1 ; 25: x^2+2 ; 49: x^2+3 (check irreducible below)

def factor_q(q):
    for p in range(2, q + 1):
        if q % p == 0:
            k, qq = 0, q
            while qq % p == 0:
                qq //= p; k += 1
            assert qq == 1, 'not a prime power'
            return p, k

class GF:
    def __init__(self, q):
        self.q = q
        p, k = factor_q(q)
        self.p, self.k = p, k
        digits = lambda x: [(x // p**i) % p for i in range(k)]
        undig = lambda d: sum(c * p**i for i, c in enumerate(d))
        add = np.zeros((q, q), dtype=np.int64)
        mul = np.zeros((q, q), dtype=np.int64)
        for x in range(q):
            dx = digits(x)
            for y in range(q):
                dy = digits(y)
                add[x, y] = undig([(a + b) % p for a, b in zip(dx, dy)])
                if k == 1:
                    mul[x, y] = (x * y) % p
                else:
                    prod = [0] * (2 * k - 1)
                    for i, a in enumerate(dx):
                        for j, b in enumerate(dy):
                            prod[i + j] = (prod[i + j] + a * b) % p
                    mod = IRRED[q]
                    for deg in range(2 * k - 2, k - 1, -1):
                        c = prod[deg]
                        if c:
                            for i in range(k + 1):
                                prod[deg - k + i] = (prod[deg - k + i] - c * mod[i]) % p
                    mul[x, y] = undig(prod[:k])
        self.add, self.mul = add, mul
        self.neg = np.array([int(np.where(add[x] == 0)[0][0]) for x in range(q)])
        self.sub = add[:, self.neg]
        inv = np.zeros(q, dtype=np.int64)
        for x in range(1, q):
            ys = np.where(mul[x] == 1)[0]
            assert len(ys) == 1, f'GF({q}) table not a field'
            inv[x] = ys[0]
        self.inv = inv
        # sanity: multiplicative group cyclic of order q-1 => field
        self.squares = set(int(mul[x, x]) for x in range(1, q))
        self.one = 1
    def a(self, *xs):
        z = 0
        for x in xs: z = self.add[z, x]
        return int(z)
    def m(self, *xs):
        z = 1
        for x in xs: z = self.mul[z, x]
        return int(z)
    def s(self, x, y): return int(self.sub[x, y])
    def d(self, x, y): return int(self.mul[x, self.inv[y]])
    def from_int(self, n):
        """image of integer n in the prime field"""
        return int(n % self.p)
