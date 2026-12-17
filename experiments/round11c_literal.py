"""round11c: how badly can the paper's LITERAL Case II centre fail?
Paper: "if two lines l_a, l_b meet at O and ... any fourth line missing O closes a C4", i.e. it
uses the meeting point O of an arbitrary pair as centre.  Over all C4-free planar S with u1 <= 2
and every admissible alpha, S' = S minus alpha-class; report the max over pairs (l_a,l_b) in S' of
#{lines of S' missing O = l_a cap l_b}, versus the patched centre (max multiplicity point).
"""
import sys, itertools
from round11c_planar import setup, creates_c4

for q in [int(a) for a in sys.argv[1:]] or [3, 4, 5, 7]:
    F, lines, pts, meet = setup(q)
    n = len(lines)
    worst_lit = 0
    worst_fix = 0
    ex = None

    def analyse(S):
        global worst_lit, worst_fix, ex
        cls = {}
        for l in S:
            cls.setdefault(lines[l][0], []).append(l)
        if not S:
            return
        u1 = max(len(v) for v in cls.values())
        if u1 > 2:
            return
        for c, cl in cls.items():
            if len(cl) != u1:
                continue
            Sp = [l for l in S if lines[l][0] != c]
            m = {}
            for l in Sp:
                for p in pts[l]:
                    m[p] = m.get(p, 0) + 1
            if m:
                worst_fix = max(worst_fix, len(Sp) - max(m.values()))
            for la, lb in itertools.combinations(Sp, 2):
                O = meet[la][lb]
                miss = sum(1 for l in Sp if O not in pts[l])
                if miss > worst_lit or ex is None:
                    worst_lit = miss
                    ex = ([f"z={lines[l][0]}x+{lines[l][1]}" for l in Sp], lines[la], lines[lb])

    def rec(S, start):
        analyse(S)
        for l in range(start, n):
            if not creates_c4(S, l, meet):
                S.append(l)
                rec(S, l + 1)
                S.pop()
    rec([], 0)
    print(f"[literal] q={q}: Case II, worst #lines of S' off the paper's literal centre = {worst_lit} "
          f"(paper asserts <= 2); off the patched centre = {worst_fix}; example S'={ex[0]}, pair {ex[1]},{ex[2]}")
