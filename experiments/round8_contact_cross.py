# Round 8, part X: incidence files and exact checks for the cross-copy test.
#  * writes incidence files (format of round8_generic_search.cpp) for
#      - the 3D Wenger geometry (cross-check of the dedicated search),
#      - the 4D contact family restricted to c in C (lines L(a,b,c,d,e) = {(x,ax+b,cx+d,bx+e)});
#  * verifies triangle-freeness of these families (needed by the pair-count penalty);
#  * exact 2+2 verification of colourings produced by the searches (independent code path:
#    direct pairwise intersections + enumeration of pairs of 2-paths with the same endpoints, each
#    pair checked to be a genuine quadrilateral: 4 distinct lines, 4 distinct vertices).
import itertools
import sys
from collections import defaultdict
import numpy as np
from round8_common import GF


def wenger_lines(q):
    F = GF(q)
    A, M = F.A, F.M
    L = []
    for a, b, e in itertools.product(range(q), repeat=3):
        L.append([int((x * q + A[M[a, x], b]) * q + A[M[b, x], e]) for x in range(q)])
    return q ** 3, L


def contact_lines(q, C):
    F = GF(q)
    A, M = F.A, F.M
    L = []
    meta = []
    for a, b, c, d, e in itertools.product(range(q), range(q), C, range(q), range(q)):
        L.append([int(((x * q + A[M[a, x], b]) * q + A[M[c, x], d]) * q + A[M[b, x], e]) for x in range(q)])
        meta.append((a, b, c, d, e))
    return q ** 4, L, meta


def write_inc(path, npts, L):
    with open(path, "w") as f:
        f.write(f"{npts} {len(L)} {len(L[0])}\n")
        for pts in L:
            f.write(" ".join(map(str, pts)) + "\n")


def triangle_count(npts, L):
    """number of 2-paths X-Y-Z (distinct lines) whose endpoints are collinear (0 <=> triangle-free)"""
    lineof = {}
    for i, pts in enumerate(L):
        for u, v in itertools.combinations(pts, 2):
            assert (u, v) not in lineof, "two lines share two points"
            lineof[(u, v)] = i
            lineof[(v, u)] = i
    PL = defaultdict(list)
    for i, pts in enumerate(L):
        for p in pts:
            PL[p].append(i)
    bad = 0
    for Y, ls in PL.items():
        for i, j in itertools.combinations(ls, 2):
            for X in L[i]:
                if X == Y:
                    continue
                for Z in L[j]:
                    if Z != Y and (X, Z) in lineof:
                        bad += 1
    return bad


def verify_colouring(npts, L, col):
    """exact count of 2+2 quadrilaterals and I_RB, by enumerating pairs of coloured 2-paths with
    the same endpoints and checking each pair is a genuine quadrilateral."""
    PL = defaultdict(list)
    for i, pts in enumerate(L):
        if col[i]:
            for p in pts:
                PL[p].append(i)
    paths = defaultdict(list)
    for Y, ls in PL.items():
        for i, j in itertools.permutations(ls, 2):
            for X in L[i]:
                if X == Y:
                    continue
                for Z in L[j]:
                    if Z == Y or X >= Z:
                        continue
                    paths[(X, Z)].append((i, Y, j))
    q22 = 0
    nonquad = 0
    for (X, Z), lst in paths.items():
        for (i, Y, j), (i2, Y2, j2) in itertools.combinations(lst, 2):
            lines4 = (i, j, j2, i2)
            pts4 = (X, Y, Z, Y2)
            if len(set(lines4)) < 4 or len(set(pts4)) < 4:
                nonquad += 1
                continue
            r = sum(col[t] == 1 for t in lines4)
            if r == 2:
                q22 += 1
    q22 //= 2  # each quadrilateral seen from its two diagonals
    dR = np.zeros(npts, dtype=np.int64)
    dB = np.zeros(npts, dtype=np.int64)
    for i, pts in enumerate(L):
        if col[i] == 1:
            dR[pts] += 1
        elif col[i] == 2:
            dB[pts] += 1
    return q22, nonquad, int((dR * dB).sum()), int((dR + dB).max()), int((col == 1).sum()), int((col == 2).sum())


def k2_colouring(q, meta):
    """K2: blue = {a=0, c=1} (a spread), red = {c=0, a!=0} U {c=1, a=1}; contact family c in {0,1}."""
    return np.array([2 if (a == 0 and c == 1) else (1 if ((c == 0 and a != 0) or (c == 1 and a == 1)) else 0)
                     for (a, b, c, d, e) in meta])


def verify_main(rundir):
    print("--- X1  contact family c in {0,1}: explicit construction K2 (exact check)")
    for q in [3, 5, 7]:
        npts, L, meta = contact_lines(q, [0, 1])
        col = k2_colouring(q, meta)
        q22, nonquad, I, md, nr, nb = verify_colouring(npts, L, col)
        print(f"   q={q}: K2 2+2 quads={q22}, I_RB={I} (q^5={q**5}), maxdeg={md}, |R|={nr}, |B|={nb}")
    print("--- X2  contact family c in {0,1}: re-verification of search outputs")
    import glob
    import os
    for q in [5, 7]:
        npts, L, meta = contact_lines(q, [0, 1])
        best = None
        for path in sorted(glob.glob(os.path.join(rundir, f"cx*_{q}_*.col"))):
            col = np.loadtxt(path, dtype=np.int64)
            q22, nonquad, I, md, nr, nb = verify_colouring(npts, L, col)
            if q22 != 0:
                print(f"   !! {os.path.basename(path)} not 2+2-free ({q22})")
                continue
            if best is None or I > best[0]:
                best = (I, os.path.basename(path), md, nr, nb)
        I, name, md, nr, nb = best
        print(f"   q={q}: best verified I_RB={I}  I/q^5={I/q**5:.3f}  I/q^6={I/q**6:.4f}  maxdeg={md} |R|={nr} |B|={nb} ({name})")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "verify":
        verify_main(sys.argv[2])
        sys.exit(0)
    outdir = sys.argv[1] if len(sys.argv) > 1 else "/tmp/r8"
    for q in [5, 7, 9, 11, 13]:
        npts, L = wenger_lines(q)
        write_inc(f"{outdir}/inc_wenger_{q}.txt", npts, L)
    for q, C in [(3, [0, 1]), (5, [0, 1]), (7, [0, 1]), (5, [0, 1, 2])]:
        npts, L, meta = contact_lines(q, C)
        tag = "".join(map(str, C))
        write_inc(f"{outdir}/inc_contact_{q}_{tag}.txt", npts, L)
        if q <= 5:
            print(f"X0 contact q={q} C={C}: lines {len(L)}, points {npts}, "
                  f"2-paths with collinear endpoints (triangles) = {triangle_count(npts, L)}")
    for q in [5, 7]:
        npts, L = wenger_lines(q)
        print(f"X0 Wenger q={q}: triangles = {triangle_count(npts, L)}")
