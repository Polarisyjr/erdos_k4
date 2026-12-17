# Round 8, part R/S: independent review checks of route_round8_contact_k5_and_wf_2plus2.md
# (Thm 2: two-slice K_{q,q} decomposition of the 3D Wenger copy; Lemma 1.1: triangles of the full
# contact family K_q lie in the planes Pi_{a,b,e}; Thm 1 Case II planar structure), and the
# slope-field families F_alpha = {L(a,b,alpha(a,b,e),d,e)} of the frontier item:
#   * incidence files for the generic search (round8_generic_search.cpp),
#   * triangle-freeness and the quadrilateral count of F_alpha,
#   * the simple constructions (one red slope class; one red Wenger slope with all lifts) checked
#     exactly for several alpha.
# Usage: python3 round8_slopefield.py <outdir>
import itertools
import sys
from collections import Counter, defaultdict
import numpy as np
from round8_common import GF, Wenger3D
from round8_contact_cross import write_inc, triangle_count, verify_colouring


def kqq_check(q):
    """two-slice graph of the Wenger copy between x=t and x=u is q disjoint K_{q,q},
    blocks given by g = w_t + u*y_t = w_u + t*y_u."""
    F = GF(q)
    G = Wenger3D(F)
    A, M = F.A, F.M
    bad = 0
    for t, u in itertools.permutations(range(q), 2):
        adj = defaultdict(set)
        for l in range(G.N):
            P, Q = G.LP[l][t], G.LP[l][u]
            adj[P].add(Q)
        # components
        blocks = Counter()
        for P, S in adj.items():
            _, y, w = G.pt(P)
            g = int(A[w, M[u, y]])
            for Q in S:
                _, y2, w2 = G.pt(Q)
                if int(A[w2, M[t, y2]]) != g:
                    bad += 1
            blocks[g] += 1
            if len(S) != q:
                bad += 1
        # completeness: every P in block g adjacent to all q right points of block g
        right = defaultdict(set)
        for P, S in adj.items():
            _, y, w = G.pt(P)
            right[int(A[w, M[u, y]])] |= S
        if any(len(v) != q for v in right.values()) or any(c != q for c in blocks.values()):
            bad += 1
    return bad


def parallel_slices_disjoint(q, c0=0):
    """lines of the contact family with c=c0 and different d never meet."""
    F = GF(q)
    A, M = F.A, F.M
    pts = {}
    for a, b, d, e in itertools.product(range(q), repeat=4):
        for x in range(q):
            P = (x, int(A[M[a, x], b]), int(A[M[c0, x], d]), int(A[M[b, x], e]))
            pts.setdefault(P, set()).add(d)
    return sum(1 for s in pts.values() if len(s) > 1)


def full_contact_triangles(q):
    """all triangles of the full contact family K_q lie in one plane Pi_{a,b,e}; count them."""
    F = GF(q)
    A, M = F.A, F.M
    lines = list(itertools.product(range(q), repeat=5))
    LP = []
    for (a, b, c, d, e) in lines:
        LP.append(frozenset((x, int(A[M[a, x], b]), int(A[M[c, x], d]), int(A[M[b, x], e])) for x in range(q)))
    PL = defaultdict(list)
    for i, s in enumerate(LP):
        for P in s:
            PL[P].append(i)
    tri = 0
    offplane = 0
    seen = set()
    for i in range(len(lines)):
        for P in LP[i]:
            for j in PL[P]:
                if j <= i:
                    continue
                for Q in LP[j]:
                    if Q == P:
                        continue
                    for k in PL[Q]:
                        if k <= j or k == i:
                            continue
                        R = LP[k] & LP[i]
                        if R and P not in LP[k] and next(iter(R)) != Q:
                            key = (i, j, k)
                            if key in seen:
                                continue
                            seen.add(key)
                            tri += 1
                            abe = {(lines[t][0], lines[t][1], lines[t][4]) for t in (i, j, k)}
                            if len(abe) > 1:
                                offplane += 1
    return tri, offplane, q ** 3 * (q * (q - 1) * (q - 2) // 6) * (q ** 3 - q ** 2)


def planar_caseII(q):
    """In AG(2,q): for every set S of pairwise non-parallel lines with no 4-line quadrilateral,
    some point lies on all but at most one line of S (checked on random maximal sets)."""
    lines = [(a, b) for a in range(q) for b in range(q)]  # y = a x + b, one per slope class used

    def meet(l, m):
        (a, b), (c, d) = l, m
        x = ((d - b) * pow(a - c, -1, q)) % q
        return (x, (a * x + b) % q)

    def has_c4(S):
        for l1, l2, l3, l4 in itertools.permutations(S, 4):
            V = [meet(l1, l2), meet(l2, l3), meet(l3, l4), meet(l4, l1)]
            if len(set(V)) == 4:
                return True
        return False
    rng = np.random.default_rng(0)
    worst = 0
    for trial in range(200):
        order = [int(v) for v in rng.permutation(q)]
        S = []
        O = (int(rng.integers(q)), int(rng.integers(q)))
        for a in order:
            # bias towards a pencil through O so that large sets occur
            b = (O[1] - a * O[0]) % q if rng.random() < 0.7 else int(rng.integers(q))
            if not has_c4(S + [(a, b)]):
                S.append((a, b))
        cnt = Counter()
        for l in S:
            for x in range(q):
                cnt[(x, (l[0] * x + l[1]) % q)] += 1
        best = max(cnt.values()) if cnt else 0
        worst = max(worst, len(S) - best)
    return worst


def alpha_table(q, kind, seed=0):
    F = GF(q)
    M = F.M
    rng = np.random.default_rng(seed)
    T = np.zeros((q, q, q), dtype=np.int64)
    R = rng.integers(0, q, size=(q, q, q))
    for a, b, e in itertools.product(range(q), repeat=3):
        if kind == "const":
            v = 0
        elif kind == "a2":
            v = M[a, a]
        elif kind == "a3":
            v = M[M[a, a], a]
        elif kind == "ab":
            v = M[a, b]
        elif kind == "b2e":
            v = F.add(M[b, b], e)
        elif kind == "random":
            v = R[a, b, e]
        else:
            raise ValueError(kind)
        T[a, b, e] = v
    return T


def slopefield_lines(q, T):
    F = GF(q)
    A, M = F.A, F.M
    L, meta = [], []
    for a, b, d, e in itertools.product(range(q), repeat=4):
        c = int(T[a, b, e])
        L.append([int(((x * q + A[M[a, x], b]) * q + A[M[c, x], d]) * q + A[M[b, x], e]) for x in range(q)])
        meta.append((a, b, c, d, e))
    return q ** 4, L, meta


def quad_count(npts, L):
    col = np.ones(len(L), dtype=np.int64)
    # count all quadrilaterals: reuse verify_colouring's pair machinery with everything red is not
    # possible (it counts only 2+2); count pairs of 2-paths directly instead
    PL = defaultdict(list)
    for i, pts in enumerate(L):
        for p in pts:
            PL[p].append(i)
    W = Counter()
    for Y, ls in PL.items():
        for i, j in itertools.combinations(ls, 2):
            for X in L[i]:
                if X == Y:
                    continue
                for Z in L[j]:
                    if Z != Y:
                        W[(min(X, Z), max(X, Z))] += 1
    nq = sum(w * (w - 1) // 2 for w in W.values()) // 2
    dist = Counter(W.values())
    return nq, dict(sorted(dist.items()))


if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "/tmp/r8"
    print("--- R1  Thm 2 review: two-slice graph of the Wenger copy = q disjoint K_{q,q}")
    for q in [3, 5, 7, 9]:
        print(f"   q={q}: violations over all ordered (t,u): {kqq_check(q)}")
    print("--- R2  lines with c=c0 and different d never meet (parallel copies are disjoint)")
    for q in [3, 5]:
        print(f"   q={q}: points on lines of >=2 different copies: {parallel_slices_disjoint(q)}")
    print("--- R3  Lemma 1.1 review: triangles of the full contact family K_q")
    tri, off, pred = full_contact_triangles(3)
    print(f"   q=3: triangles={tri}, not inside one Pi_(a,b,e): {off}, claimed formula q^3 C(q,3)(q^3-q^2)={pred}")
    print("--- R4  Thm 1 Case II review: C4-free pairwise non-parallel planar line sets are a pencil + <=1 line")
    for q in [5, 7]:
        print(f"   q={q}: max over 200 random maximal sets of (|S| - max point multiplicity) = {planar_caseII(q)}")
    print("--- S0  slope-field families F_alpha: triangles, quadrilaterals, 2-path multiplicity")
    for q in [5, 7]:
        for kind in ["const", "a2", "a3", "ab", "b2e", "random"]:
            T = alpha_table(q, kind, seed=1)
            npts, L, meta = slopefield_lines(q, T)
            write_inc(f"{outdir}/inc_falpha_{kind}_{q}.txt", npts, L)
            if q == 5:
                nq, dist = quad_count(npts, L)
                print(f"   q={q} alpha={kind:6s}: triangles={triangle_count(npts, L)}, quadrilaterals={nq} "
                      f"(q^8={q**8}), W distribution {dist}")
    print("--- S1  simple constructions in F_alpha (exact 2+2 check)")
    for q in [5, 7]:
        for kind in ["const", "a2", "a3", "ab", "b2e", "random"]:
            T = alpha_table(q, kind, seed=1)
            npts, L, meta = slopefield_lines(q, T)
            c1 = np.array([1 if m[0] == 0 else 2 for m in meta])          # one red Wenger slope class
            c2 = np.array([1 if (m[0] == 0 and m[1] == 0) else 2 for m in meta])  # red: a=0,b=0
            out = []
            for name, col in [("red{a=0},blue rest", c1), ("red{a=b=0},blue rest", c2)]:
                q22, nonquad, I, md, nr, nb = verify_colouring(npts, L, col)
                out.append(f"{name}: 2+2={q22} I={I} (I/q^5={I/q**5:.2f})")
            print(f"   q={q} alpha={kind:6s}: " + " | ".join(out))
