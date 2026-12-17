"""round11c: exhaustive audit of the in-plane case analysis of Theorem 1 (round8).

Plane Pi_{a,b,e} ~ K^2_{(x,z)}; its K_q-lines are exactly the q^2 non-vertical lines z = c x + d.
We enumerate ALL quadrilateral-free subsets S (hereditary property -> backtracking) and check:
 (G)  u1 >= 2  =>  u2 <= 1                               (2x2 grid is a quadrilateral)
 (I)  u1 >= 3  =>  at most one line outside the top class  (Case I)
 (II) u1 <= 2, for EVERY admissible choice of alpha (any class of size u1):
       S' = S minus alpha-class is pairwise non-parallel, and some finite point O
       carries all but <= 1 lines of S'  (review's patch; paper claims <= 2 resp. <= 3)
       and every point of maximal multiplicity works when |S'| >= 4
 (P)  projective form: all but <= 1 lines of S pass through one projective point
 (D)  the paper's literal Case II inference: "l_a, l_b meet at O, l_c misses O;
       any fourth l_d missing O closes a quadrilateral" -- counted counterexamples.
 (4)  4 pairwise non-parallel lines with no 3 concurrent always contain a quadrilateral.
"""
import sys, itertools, time
from round11c_common import GF


def setup(q):
    F = GF(q)
    lines = [(c, d) for c in range(q) for d in range(q)]
    pts = []
    for (c, d) in lines:
        pts.append(frozenset(x * q + F.add[F.mul[c][x]][d] for x in range(q)))
    n = len(lines)
    meet = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                I = pts[i] & pts[j]
                assert len(I) <= 1
                meet[i][j] = next(iter(I)) if I else None
    return F, lines, pts, meet


def creates_c4(S, l, meet):
    for M1 in S:
        P1 = meet[l][M1]
        if P1 is None:
            continue
        for M3 in S:
            if M3 == M1:
                continue
            P4 = meet[l][M3]
            if P4 is None or P4 == P1:
                continue
            for M2 in S:
                if M2 == M1 or M2 == M3:
                    continue
                P2 = meet[M1][M2]
                P3 = meet[M2][M3]
                if P2 is None or P3 is None:
                    continue
                if len({P1, P2, P3, P4}) == 4:
                    return True
    return False


def has_c4(S, meet):
    S = list(S)
    for i, l in enumerate(S):
        if creates_c4(S[:i] + S[i + 1:], l, meet):
            return True
    return False


def run(q, out):
    t0 = time.time()
    F, lines, pts, meet = setup(q)
    n = len(lines)
    stats = dict(sets=0, viol_G=0, viol_I=0, viol_II=0, viol_II_maxpt=0, viol_P=0,
                 max_nonstar=0, paper_D_counterex=0, maxsize=0)
    example_D = None

    def analyse(S):
        stats['sets'] += 1
        stats['maxsize'] = max(stats['maxsize'], len(S))
        cls = {}
        for l in S:
            cls.setdefault(lines[l][0], []).append(l)
        sizes = sorted((len(v) for v in cls.values()), reverse=True) + [0, 0]
        u1, u2 = sizes[0], sizes[1]
        if u1 >= 2 and u2 >= 2:
            stats['viol_G'] += 1
        if u1 >= 3 and len(S) - u1 > 1:
            stats['viol_I'] += 1
        # projective lemma: finite points and directions
        best = 0
        mult = {}
        for l in S:
            for p in pts[l]:
                mult[p] = mult.get(p, 0) + 1
        best = max([u1] + list(mult.values()) + [0])
        if len(S) - best > 1:
            stats['viol_P'] += 1
        if u1 <= 2 and S:
            for c, cl in cls.items():
                if len(cl) != u1:
                    continue
                Sp = [l for l in S if lines[l][0] != c]
                slopes = [lines[l][0] for l in Sp]
                assert len(set(slopes)) == len(slopes)
                m = {}
                for l in Sp:
                    for p in pts[l]:
                        m[p] = m.get(p, 0) + 1
                mx = max(m.values()) if m else 0
                nonstar = len(Sp) - mx
                stats['max_nonstar'] = max(stats['max_nonstar'], nonstar)
                if nonstar > 1:
                    stats['viol_II'] += 1
                if len(Sp) >= 4:
                    if mx < 3:
                        stats['viol_II_maxpt'] += 1
                    for p, v in m.items():
                        if v == mx and len(Sp) - v > 1:
                            stats['viol_II_maxpt'] += 1
        # (D): paper's literal inference inside pairwise non-parallel C4-free sets
        if len(S) >= 4 and u1 <= 1:
            for la, lb in itertools.permutations(S, 2):
                O = meet[la][lb]
                miss = [l for l in S if O not in pts[l]]
                if len(miss) >= 2:
                    stats['paper_D_counterex'] += 1
                    nonlocal_example(S, la, lb, O, miss)
                    break

    def nonlocal_example(S, la, lb, O, miss):
        nonlocal example_D
        if example_D is None:
            example_D = (S[:], la, lb, O, miss[:2])

    def rec(S, start):
        analyse(S)
        for l in range(start, n):
            if not creates_c4(S, l, meet):
                S.append(l)
                rec(S, l + 1)
                S.pop()

    rec([], 0)
    # (4): every 4 pairwise non-parallel lines with no three concurrent contain a C4
    v4 = 0
    n4 = 0
    reps = [[c * q + d for d in range(q)] for c in range(q)]
    for cs in itertools.combinations(range(q), 4):
        for ds in itertools.product(range(q), repeat=4):
            L4 = [cs[i] * q + ds[i] for i in range(4)]
            conc = any(len(pts[a] & pts[b] & pts[c]) for a, b, c in itertools.combinations(L4, 3))
            if conc:
                continue
            n4 += 1
            if not has_c4(L4, meet):
                v4 += 1
    msg = (f"[planar] q={q}: C4-free subsets={stats['sets']} (max size {stats['maxsize']}); "
           f"viol grid={stats['viol_G']} caseI={stats['viol_I']} caseII(<=1 nonstar)={stats['viol_II']} "
           f"caseII(max-mult pt)={stats['viol_II_maxpt']} projective={stats['viol_P']}; "
           f"max nonstar in Case II={stats['max_nonstar']}; "
           f"sets refuting paper's literal inference={stats['paper_D_counterex']}; "
           f"4-general-sets={n4}, without C4={v4} ({time.time()-t0:.1f}s)")
    print(msg)
    out.append(msg)
    if example_D is not None:
        S, la, lb, O, miss = example_D
        fmt = lambda l: f"z={lines[l][0]}x+{lines[l][1]}"
        ex = (f"[planar] q={q} example vs paper's Case II sentence: S'={{{', '.join(fmt(l) for l in S)}}} is C4-free "
              f"(rechecked: {not has_c4(S, meet)}); l_a={fmt(la)}, l_b={fmt(lb)} meet at O=(x,z)={divmod(O, q)}, "
              f"but {fmt(miss[0])} and {fmt(miss[1])} both miss O")
        print(ex)
        out.append(ex)
    ok = all(stats[k] == 0 for k in ('viol_G', 'viol_I', 'viol_II', 'viol_II_maxpt', 'viol_P')) and v4 == 0
    return ok


if __name__ == "__main__":
    qs = [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 7]
    out = []
    ok = True
    for q in qs:
        ok &= run(q, out)
    print("[planar] ALL OK" if ok else "[planar] FAILURE")
    sys.exit(0 if ok else 1)
