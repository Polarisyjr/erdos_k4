"""Round 6, Theorem A (alternating-free real colorings): direct checks in the v5 host.

Host: L(a,b,d,e) = {(x, a x + b, a^2 x + d, b x + e)}, q odd prime.
Coloring: red iff a in T_R = [0,m), blue iff a in T_B = [m,2m), m = floor((q+1)/4),
so that (T_R+T_R) and (T_B+T_B) are disjoint in F_q.
Checks, for several red lines L0 = {X_1..X_q}:
  * F_X and G_X disjoint at every X_i (alternating-free, main path (2));
  * round3 Thm 4 Part 1: m_{L0}(Z) <= 1 on U_B(L0);
  * size of U_B(L0), mean of m_{L0}, and the fourth central moment of m_{L0} over V (in units of q^7);
  * number of Z with two distinct red-then-blue paths from X (paired collisions), showing C1^pair fails.
The global quadrilateral pattern counts are produced by round6_c4tool.cpp (stats mode).
"""
import random


def run(q, nlines=6, seed=1):
    m = (q + 1) // 4
    TR, TB = set(range(m)), set(range(m, 2 * m))
    sR = {x + y for x in TR for y in TR}
    sB = {(x + y) % q for x in TB for y in TB}
    assert not ({s % q for s in sR} & sB)

    def line_through(P, a):
        x, y, z, w = P
        b = (y - a * x) % q
        d = (z - a * a * x) % q
        e = (w - b * x) % q
        return (a, b, d, e)

    def pts(L):
        a, b, d, e = L
        return [(x, (a * x + b) % q, (a * a * x + d) % q, (b * x + e) % q) for x in range(q)]

    def reach(X, first, second):
        out = {}
        for a1 in first:
            L1 = line_through(X, a1)
            for Y in pts(L1):
                if Y == X:
                    continue
                for a2 in second:
                    if a2 == a1:
                        continue
                    L2 = line_through(Y, a2)
                    for Z in pts(L2):
                        if Z != Y:
                            out[Z] = out.get(Z, 0) + 1
        return out

    rng = random.Random(seed)
    lines_out = []
    for _ in range(nlines):
        L0 = line_through(tuple(rng.randrange(q) for _ in range(4)), rng.choice(sorted(TR)))
        X = pts(L0)
        mvec = {}
        UB = set()
        bad_disjoint = 0
        paired_hits = 0
        for i, Xi in enumerate(X):
            F = reach(Xi, TR, TB)   # red then blue
            G = reach(Xi, TB, TR)   # blue then red (= points Z with F(Z,Xi)>0)
            bad_disjoint += len(set(F) & set(G))
            paired_hits += sum(1 for v in F.values() if v >= 2)
            for Z in G:
                mvec[Z] = mvec.get(Z, 0) + 1
            for a in TB:
                for Z in pts(line_through(Xi, a)):
                    if Z != Xi:
                        UB.add(Z)
        maxUB = max((mvec.get(Z, 0) for Z in UB), default=0)
        N = q ** 4
        mean = sum(mvec.values()) / N
        fourth = sum((v - mean) ** 4 for v in mvec.values()) + (N - len(mvec)) * mean ** 4
        lines_out.append(
            f"q={q} m={m} L0 slope={L0[0]}: |F cap G| total={bad_disjoint}, max m on U_B={maxUB}, "
            f"|U_B|/q^3={len(UB)/q**3:.3f}, mean m/q={mean/q:.3f}, 4th central moment/q^7={fourth/q**7:.4f}, "
            f"paired endpoint collisions (F(X,Z)>=2) summed over X in L0: {paired_hits}")
    return lines_out


if __name__ == "__main__":
    for q in (11, 13, 17):
        for s in run(q, nlines=3 if q < 17 else 2):
            print(s)
