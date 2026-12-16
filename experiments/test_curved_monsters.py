"""
Fast sparse C_4-of-lines counter (O(M * q * avg_deg^2)) on F_p^4!
Tests quadratic, bilinear, nilpotent, and cubic deformations of Monster A:
  a3 = a1 + b2 + F(a1, a2, b1, b2)
  b3 = 2*b1 + a2 + G(a1, a2, b1, b2)
to check whether ANY curved deformation can simultaneously kill repeated-time C_4s
(like Monster B) AND 4-distinct-time C_4s (like Monster A), or if curvature ALWAYS
forces Theta(p^8) 4-distinct-time C_4s!
"""

from collections import defaultdict
import itertools


def count_c4_by_time_type(S, p: int):
    """Exact count of ordered C_4 of lines (P1, P2, P3, P4) in S^4 (non-vertical lines)
    split into:
      - rep2: t1 == t3 and t2 == t4 (parallelogram-time)
      - rep1: exactly one opposite pair equal (t1 == t3 != t2, t4 or t2 == t4 != t1, t3)
      - dist4: all 4 times (t1, t2, t3, t4) pairwise distinct.
    Uses sparse point adjacency -> runs in < 0.2s for M = 625 (p=5) and < 2s for M = 2401 (p=7).
    """
    M = len(S)
    # Build point buckets for each slice t in 0..p-1
    # line_neighbors[P] = list of (t, Q) with Q != P and E_t(P) == E_t(Q)
    adj = [[] for _ in range(M)]
    for t in range(p):
        buckets = defaultdict(list)
        for idx, P in enumerate(S):
            y = ((P[0] * t + P[3]) % p,
                 (P[1] * t + P[4]) % p,
                 (P[2] * t + P[5]) % p)
            buckets[y].append(idx)
        for idxs in buckets.values():
            if len(idxs) > 1:
                for u in idxs:
                    for v in idxs:
                        if u != v:
                            adj[u].append((t, v))

    rep2 = 0
    rep1 = 0
    dist4 = 0
    # For each start line P1, count 2-step walks P1 -(t1)-> P2 -(t2)-> P3 (t1 != t2, P3 != P1)
    # Group by P3 -> list of t1 or (t1, t2)
    for p1 in range(M):
        # hits[p3] = list of (t1, t2)
        hits = defaultdict(list)
        for t1, p2 in adj[p1]:
            for t2, p3 in adj[p2]:
                if t2 != t1 and p3 != p1:
                    hits[p3].append((t1, t2))
        # Pair two 2-walks (t1, t2) and (t4, t3) from p1 to p3:
        # Cycle is p1 -(t1)-> p2 -(t2)-> p3 -(t3)-> p4 -(t4)-> p1
        # Condition from Theorem 1 (v6): t1 != t2 (already), t4 != t3 (already),
        # plus t2 != t3 and t4 != t1! (Zero degeneracy guaranteed by v6 Theorem 1!)
        for p3, walk_list in hits.items():
            if len(walk_list) < 2:
                continue
            for t1, t2 in walk_list:
                for t4, t3 in walk_list:
                    if t2 == t3 or t4 == t1:
                        continue
                    if t1 == t3 and t2 == t4:
                        rep2 += 1
                    elif t1 == t3 or t2 == t4:
                        rep1 += 1
                    else:
                        dist4 += 1
    return rep2, rep1, dist4


def make_deformed_monster_A(p: int, F_fn, G_fn):
    S = []
    for a1, b1, a2, b2 in itertools.product(range(p), repeat=4):
        a3 = (a1 + b2 + F_fn(a1, a2, b1, b2)) % p
        b3 = (2 * b1 + a2 + G_fn(a1, a2, b1, b2)) % p
        S.append((a1, a2, a3, b1, b2, b3))
    return S


if __name__ == "__main__":
    deformations = [
        ("Pure Monster A (F=0, G=0)",
         lambda a1, a2, b1, b2: 0,
         lambda a1, a2, b1, b2: 0),
        ("Quad F=a1^2, G=0",
         lambda a1, a2, b1, b2: a1 * a1,
         lambda a1, a2, b1, b2: 0),
        ("Quad F=a1^2, G=b1^2",
         lambda a1, a2, b1, b2: a1 * a1,
         lambda a1, a2, b1, b2: b1 * b1),
        ("Quad F=a1^2+a2^2, G=b1^2+b2^2",
         lambda a1, a2, b1, b2: a1 * a1 + a2 * a2,
         lambda a1, a2, b1, b2: b1 * b1 + b2 * b2),
        ("Symplectic F=a1*b1+a2*b2, G=0",
         lambda a1, a2, b1, b2: a1 * b1 + a2 * b2,
         lambda a1, a2, b1, b2: 0),
        ("Bilinear F=a1*a2, G=b1*b2",
         lambda a1, a2, b1, b2: a1 * a2,
         lambda a1, a2, b1, b2: b1 * b2),
        ("Cross-Bilinear F=a1*b2-a2*b1, G=a1*b1",
         lambda a1, a2, b1, b2: a1 * b2 - a2 * b1,
         lambda a1, a2, b1, b2: a1 * b1),
        ("Cubic F=a1^3, G=b2^3",
         lambda a1, a2, b1, b2: a1 ** 3,
         lambda a1, a2, b1, b2: b2 ** 3),
        ("Heisenberg-like F=a1^2, G=2*a1*b1",
         lambda a1, a2, b1, b2: a1 * a1,
         lambda a1, a2, b1, b2: 2 * a1 * b1),
    ]

    for p in (5, 7):
        print(f"================ F_{p} (p^8 = {p**8}) ================")
        for name, F_fn, G_fn in deformations:
            if p == 7 and "Cubic" in name:
                continue
            S = make_deformed_monster_A(p, F_fn, G_fn)
            r2, r1, d4 = count_c4_by_time_type(S, p)
            tot = r2 + r1 + d4
            print(f"  {name:38s} | rep2={r2:8d}, rep1={r1:8d}, dist4={d4:9d} | total={tot:9d} ({tot/(p**8):.3f} p^8)")
