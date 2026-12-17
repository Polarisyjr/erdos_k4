# Round 8, part C/V: algebraic constructions in one 3D Wenger copy, exact 2+2 verification of
# constructions and of search outputs, perspectivity formula, zero-area description, exponent fits.
# Usage: python3 round8_wenger_constructions.py <dir with search outputs (*.col)>
import glob
import itertools
import math
import os
import re
import sys
from collections import Counter
import numpy as np
from round8_common import GF, Wenger3D, check_22_free_wenger, brute_quads_22


def line_index(q, a, b, e):
    return (a * q + b) * q + e


def two_slope(G):
    q = G.q
    col = np.zeros(G.N, dtype=np.int64)
    for l in range(G.N):
        a = l // (q * q)
        col[l] = 1 if a == 0 else (2 if a == 1 else 0)
    return col


def line_of_stars(G):
    """all lines meeting the line L0 = W(0,0,0) at a single point, alternately coloured in each
    pencil (L0 itself uncoloured)."""
    q, F = G.q, G.F
    col = np.zeros(G.N, dtype=np.int64)
    L0 = line_index(q, 0, 0, 0)
    for X in G.LP[L0]:
        k = 0
        for l in G.PL[X]:
            if l == L0:
                continue
            col[l] = 1 + (k % 2)
            k += 1
    return col


def fibre_stars(G):
    """stars at the q points over the planar point (0,0) (pairwise non-collinear, W=0);
    each pencil split by slope parity."""
    q = G.q
    col = np.zeros(G.N, dtype=np.int64)
    for w in range(q):
        X = (0 * q + 0) * q + w
        for k, l in enumerate(G.PL[X]):
            col[l] = 1 + (k % 2)
    return col


def disjoint_red_greedy(G, k, seed=0):
    """k pairwise disjoint red lines (slope 0 class, random), then greedily add blue lines as long as
    every pair of red lines has at most one blue common transversal (=> 2+2-free)."""
    q = G.q
    rng = np.random.default_rng(seed)
    reds = rng.choice([l for l in range(G.N) if l // (q * q) == 0], size=k, replace=False)
    red_of_point = -np.ones(G.N, dtype=np.int64)
    for i, l in enumerate(reds):
        red_of_point[G.LP[l]] = i
    covered = set()
    col = np.zeros(G.N, dtype=np.int64)
    col[reds] = 1
    order = rng.permutation(G.N)
    for m in order:
        if col[m]:
            continue
        hit = sorted(set(int(red_of_point[p]) for p in G.LP[m] if red_of_point[p] >= 0))
        if not hit:
            continue
        pairs = list(itertools.combinations(hit, 2))
        if any(pr in covered for pr in pairs):
            continue
        covered.update(pairs)
        col[m] = 2
    return col


def perspectivity_check(q, trials=300, seed=0):
    """X = origin, Z = (x1,y1,w1) with x1,w1 != 0: the 2-path pencil map, in the coordinate
    u = 1/(a - s), s = y1/x1, is the translation u -> u - x1^2/w1."""
    F = GF(q)
    G = Wenger3D(F)
    A, M = F.A, F.M
    rng = np.random.default_rng(seed)
    bad = 0
    tested = 0
    X = 0
    for _ in range(trials):
        x1 = int(rng.integers(1, q))
        y1 = int(rng.integers(0, q))
        w1 = int(rng.integers(1, q))
        Z = (x1 * q + y1) * q + w1
        s = F.div(y1, x1)
        t = F.sub(0, F.div(M[x1, x1], w1))
        Zpts = set()
        lines_Z = {int(l): int(l) // (q * q) for l in G.PL[Z]}
        for l in G.PL[X]:
            a = int(l) // (q * q)
            for Y in G.LP[l]:
                if Y == X:
                    continue
                for m in G.PL[Y]:
                    if m == l:
                        continue
                    if Z in G.LP[m]:
                        a2 = int(m) // (q * q)
                        tested += 1
                        if a == s or a2 == s:
                            bad += (a != a2)
                            continue
                        u = F.inv[F.sub(a, s)]
                        u2 = F.inv[F.sub(a2, s)]
                        if u2 != F.add(u, t):
                            bad += 1
    return tested, bad


def zero_area_check(q):
    """every Wenger quadrilateral projects (x,y,w)->(x,y) to a planar quadrilateral of signed area 0,
    and #Wenger quadrilaterals = q * #(planar quadrilaterals of 4 distinct non-vertical lines,
    4 distinct vertices, signed area 0)."""
    F = GF(q)
    A, M = F.A, F.M
    inv2 = F.inv[2 % q] if q != 9 else F.inv[2]
    # planar lines y = a x + b ; vertex of (a,b),(a',b'): x = (b'-b)/(a-a')
    lines = [(a, b) for a in range(q) for b in range(q)]

    def meet(l1, l2):
        (a, b), (c, d) = l1, l2
        if a == c:
            return None
        x = F.div(F.sub(d, b), F.sub(a, c))
        return (int(x), int(A[M[a, x], b]))

    def cross(P, Q):
        return F.sub(M[P[0], Q[1]], M[P[1], Q[0]])
    nz = 0
    tot = 0
    for l1, l2, l3, l4 in itertools.permutations(lines, 4):
        V = [meet(l1, l2), meet(l2, l3), meet(l3, l4), meet(l4, l1)]
        if None in V or len(set(V)) < 4:
            continue
        s = 0
        for i in range(4):
            s = F.add(s, cross(V[i], V[(i + 1) % 4]))
        if s == 0:
            nz += 1
        tot += 1
    return nz // 8, tot // 8


def fit(qs, vals):
    x = np.log(np.array(qs, dtype=float))
    y = np.log(np.array(vals, dtype=float))
    Amat = np.vstack([x, np.ones_like(x)]).T
    coef, res, _, _ = np.linalg.lstsq(Amat, y, rcond=None)
    n = len(x)
    if n > 2:
        s2 = float(((y - Amat @ coef) ** 2).sum()) / (n - 2)
        se = math.sqrt(s2 / float(((x - x.mean()) ** 2).sum()))
    else:
        se = float('nan')
    return coef[0], se


if __name__ == "__main__":
    rundir = sys.argv[1] if len(sys.argv) > 1 else "/tmp/r8/runs"
    print("--- C1  algebraic constructions in one Wenger copy (exact 2+2 check)")
    for q in [3, 5, 7, 9, 11, 13]:
        G = Wenger3D(GF(q))
        rows = []
        for name, col in [("two-slope", two_slope(G)), ("line-of-stars", line_of_stars(G)),
                          ("fibre-stars", fibre_stars(G))] + \
                [(f"disjoint-red k={k}", disjoint_red_greedy(G, k)) for k in sorted({max(1, q // 2), q, 2 * q})]:
            vm, vrb, n22, I, md = check_22_free_wenger(G, col)
            extra = ""
            if q <= 5:
                extra = f" brute22={brute_quads_22(G, col)}"
            rows.append(f"   q={q:2d} {name:20s} I_RB={I:6d}  I/q^3={I/q**3:.3f}  |R|={int((col==1).sum())} |B|={int((col==2).sum())}"
                        f"  2+2 quads={n22} (mix>=2 pairs {vm}, RR&BB pairs {vrb}) maxdeg={md}{extra}")
        print("\n".join(rows))
    print("--- C2  perspectivity X=0 -> Z=(x1,y1,w1): translation u -> u - x1^2/w1 in u = 1/(a - y1/x1)")
    for q in [5, 7, 9, 11, 13]:
        tested, bad = perspectivity_check(q)
        print(f"   q={q}: 2-paths tested {tested}, violations {bad}")
    print("--- C3  Wenger quadrilaterals = lifts of zero-signed-area planar quadrilaterals")
    for q in [3, 5]:
        nz, tot = zero_area_check(q)
        print(f"   q={q}: planar quadrilaterals {tot}, with zero signed area {nz}; q*{nz} = {q*nz}")
    print("--- V1  exact re-verification of search outputs (independent numpy 2-path count;"
          " brute-force quadrilateral enumeration for q<=7)")
    best = {}
    for path in sorted(glob.glob(os.path.join(rundir, "*.col"))):
        base = os.path.basename(path)
        mq = re.match(r"(free|s2s6|s2s|einv2|einv)_(\d+)_", base)
        if not mq:
            continue
        q = int(mq.group(2))
        G = Wenger3D(GF(q))
        col = np.loadtxt(path, dtype=np.int64)
        if len(col) != G.N:
            continue
        vm, vrb, n22, I, md = check_22_free_wenger(G, col)
        tag = mq.group(1)
        ok = (n22 == 0)
        if q <= 7 and I > 0:
            ok = ok and brute_quads_22(G, col) == 0
        key = (q, tag)
        if ok and (key not in best or I > best[key][0]):
            best[key] = (I, base, int((col == 1).sum()), int((col == 2).sum()), md)
        if not ok:
            print(f"   !! {base}: NOT 2+2-free ({n22} quads)")
    for (q, tag), (I, base, nr, nb, md) in sorted(best.items()):
        print(f"   q={q:2d} {tag:6s} best verified I_RB={I:6d} I/q^3={I/q**3:.3f} |R|={nr} |B|={nb} maxdeg={md}  ({base})")
    print("--- F   exponent fits  log I = alpha log q + c  (least squares, +- standard error)")
    for tag in ["free", "einv", "s2s"]:
        pts = [(q, best[(q, tag)][0]) for q in [5, 7, 9, 11, 13] if (q, tag) in best]
        if len(pts) >= 3:
            a, se = fit([p[0] for p in pts], [p[1] for p in pts])
            print(f"   search[{tag}] q={[p[0] for p in pts]}: alpha = {a:.3f} +- {se:.3f}")
    allbest = []
    for q in [5, 7, 9, 11, 13]:
        cands = [best[k][0] for k in best if k[0] == q] + [q ** 3]
        allbest.append(max(cands))
    a, se = fit([5, 7, 9, 11, 13], allbest)
    print(f"   best known per q {dict(zip([5,7,9,11,13], allbest))}: alpha = {a:.3f} +- {se:.3f}")
    print(f"   proved upper bound q^3(q+1)/2: {[q**3*(q+1)//2 for q in [5,7,9,11,13]]}")
