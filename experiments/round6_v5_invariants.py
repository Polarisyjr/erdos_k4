"""Round 6: polynomial invariants of quadrilaterals in the v5 host.

Host: lines L(a,b,d,e) = {(x, a x + b, a^2 x + d, b x + e)} over F_q, q odd prime.
Every quadrilateral (L1,L2,L3,L4) is generated from slopes s1,s2,S (s3=S-s1, s4=S-s2),
vertex times x1, sigma (x3 = sigma - x1), and x2 determined by k1*(x1-x3) = -k2*(x2-x4), x2+x4 = sigma.
We (i) generate quadrilaterals this way and check closure and point distinctness by direct
geometry, (ii) search for polynomials Phi(a,b,d,e) of total degree <= D with
   alternating relation   Phi(L1)-Phi(L2)+Phi(L3)-Phi(L4) = 0, or
   opposite relation      Phi(L1) = Phi(L3)
on all generated quadrilaterals (null space of a matrix mod q).
"""
import itertools
import random
import sys


def step(L, x, s_new, q):
    a, b, d, e = L
    k = (s_new - a) % q
    return (s_new % q, (b - k * x) % q, (d - k * (a + s_new) * x) % q, (e + k * x * x) % q)


def point(L, x, q):
    a, b, d, e = L
    return (x % q, (a * x + b) % q, (a * a * x + d) % q, (b * x + e) % q)


def random_quad(q, rng):
    while True:
        s1, s2, S = (rng.randrange(q) for _ in range(3))
        s3, s4 = (S - s1) % q, (S - s2) % q
        if len({s1, s2, s3, s4}) < 4:
            continue
        x1, sigma = rng.randrange(q), rng.randrange(q)
        x3 = (sigma - x1) % q
        k1, k2 = (s2 - s1) % q, (s3 - s2) % q
        d1 = (x1 - x3) % q
        if d1 == 0:
            continue
        d2 = (-k1 * d1 * pow(k2, q - 2, q)) % q
        inv2 = pow(2, q - 2, q)
        x2 = ((sigma + d2) * inv2) % q
        x4 = ((sigma - d2) * inv2) % q
        if len({x1, x2, x3, x4}) < 4:
            continue
        L1 = tuple(rng.randrange(q) for _ in range(4))
        L1 = (s1,) + L1[1:]
        L2 = step(L1, x1, s2, q)
        L3 = step(L2, x2, s3, q)
        L4 = step(L3, x3, s4, q)
        back = step(L4, x4, s1, q)
        assert back == L1, "closure failed"
        P = [point(L1, x1, q), point(L2, x2, q), point(L3, x3, q), point(L4, x4, q)]
        assert point(L2, x1, q) == P[0] and point(L3, x2, q) == P[1]
        assert point(L4, x3, q) == P[2] and point(L1, x4, q) == P[3]
        assert len(set(P)) == 4 and len({L1, L2, L3, L4}) == 4
        return (L1, L2, L3, L4)


def monomials(D):
    return [m for m in itertools.product(range(D + 1), repeat=4) if 0 < sum(m) <= D]


def ev(L, m, q):
    r = 1
    for v, k in zip(L, m):
        r = r * pow(v, k, q) % q
    return r


def nullspace_mod(rows, ncols, q):
    rows = [r[:] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(rows)) if rows[i][c] % q), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = pow(rows[r][c], q - 2, q)
        rows[r] = [v * inv % q for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(vi - f * vr) % q for vi, vr in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-rows[i][f]) % q
        basis.append(v)
    return basis


def main():
    rng = random.Random(6)
    out = []
    for q in (11, 13):
        D = 3
        mons = monomials(D)
        quads = [random_quad(q, rng) for _ in range(3 * len(mons) + 40)]
        out.append(f"q={q}: generated {len(quads)} quadrilaterals, closure and distinctness asserted")
        for kind in ("alternating", "opposite"):
            rows = []
            for (L1, L2, L3, L4) in quads:
                if kind == "alternating":
                    rows.append([(ev(L1, m, q) - ev(L2, m, q) + ev(L3, m, q) - ev(L4, m, q)) % q for m in mons])
                else:
                    rows.append([(ev(L1, m, q) - ev(L3, m, q)) % q for m in mons])
            ns = nullspace_mod(rows, len(mons), q)
            desc = []
            for v in ns:
                terms = [f"{c}*a^{m[0]}b^{m[1]}d^{m[2]}e^{m[3]}" for c, m in zip(v, mons) if c]
                desc.append(" + ".join(terms))
            out.append(f"  {kind} invariants of degree <= {D}: dimension {len(ns)}" + ("" if not ns else ": " + " | ".join(desc)))
    print("\n".join(out))


if __name__ == "__main__":
    main()
