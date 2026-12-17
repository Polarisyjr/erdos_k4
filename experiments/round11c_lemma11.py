"""round11c: exhaustive check of Lemma 1.1 (every triangle of K_q lies in one plane Pi_{a,b,e})
and of the plane-geometry facts used by the reduction.  Independent code.

For every point P, every pair of K_q lines through P, every Y1 on L1, Y2 on L2 (both != P):
if the line Y1Y2 belongs to K_q we have a triangle.  Each triangle is seen 3 times.
"""
import sys, itertools, time
from round11c_common import Contact


def run(q):
    t0 = time.time()
    C = Contact(q)
    F = C.F
    ntri = 0
    bad = 0
    for P in range(q ** 4):
        Ls = C.lines_through[P]
        for L1, L2 in itertools.combinations(Ls, 2):
            Y1s = [y for y in C.pts[L1] if y != P]
            Y2s = [y for y in C.pts[L2] if y != P]
            for Y1 in Y1s:
                for Y2 in Y2s:
                    L3 = C.line_through(Y1, Y2)
                    if L3 is None:
                        continue
                    ntri += 1
                    if not (C.tag(L1) == C.tag(L2) == C.tag(L3)):
                        bad += 1
    assert ntri % 3 == 0
    ntri //= 3
    from math import comb
    formula = q ** 3 * comb(q, 3) * (q ** 3 - q ** 2)
    # plane facts: each line in exactly one Pi (its tag); two distinct Pi meet in <= one z-fibre
    fib_viol = 0
    tags = list(itertools.product(range(q), repeat=3))
    fibres_of = {}
    for (a, b, e) in tags:
        fs = set()
        for x in range(q):
            y = F.add[F.mul[a][x]][b]
            w = F.add[F.mul[b][x]][e]
            fs.add((x, y, w))
        fibres_of[(a, b, e)] = fs
    for t1, t2 in itertools.combinations(tags, 2):
        if len(fibres_of[t1] & fibres_of[t2]) > 1:
            fib_viol += 1
    # each fibre meets exactly q planes
    cnt = {}
    for t, fs in fibres_of.items():
        for f in fs:
            cnt[f] = cnt.get(f, 0) + 1
    fibre_deg = set(cnt.values())
    print(f"[L1.1] q={q}: triangles={ntri}, formula q^3*C(q,3)*(q^3-q^2)={formula}, "
          f"cross-plane triangles={bad}; plane pairs sharing >1 fibre={fib_viol}; "
          f"#planes per fibre={sorted(fibre_deg)} ({time.time()-t0:.1f}s)")
    return ntri == formula and bad == 0 and fib_viol == 0 and fibre_deg == {q}


def run_sample(q, samples, seed=1):
    """q too big for exhaustive: random points, all pairs through them."""
    import random
    rnd = random.Random(seed)
    C = Contact(q)
    ntri = bad = 0
    for _ in range(samples):
        P = rnd.randrange(q ** 4)
        Ls = C.lines_through[P]
        for L1, L2 in itertools.combinations(Ls, 2):
            for Y1 in C.pts[L1]:
                if Y1 == P:
                    continue
                for Y2 in C.pts[L2]:
                    if Y2 == P:
                        continue
                    L3 = C.line_through(Y1, Y2)
                    if L3 is None:
                        continue
                    ntri += 1
                    if not (C.tag(L1) == C.tag(L2) == C.tag(L3)):
                        bad += 1
    print(f"[L1.1-sample] q={q}: {samples} random vertices, triangle incidences={ntri}, cross-plane={bad}")
    return bad == 0


if __name__ == "__main__":
    ok = True
    for q in (2, 3, 4, 5):
        ok &= run(q)
    for q, s in ((7, 40), (8, 25), (9, 15)):
        ok &= run_sample(q, s)
    print("[L1.1] ALL OK" if ok else "[L1.1] FAILURE")
    sys.exit(0 if ok else 1)
