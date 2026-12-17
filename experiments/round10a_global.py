# Round 10a, part 4: what the local counterexample means for a single global alpha.
# (G1) For a global alpha, e(G_X0) = number of quadrilaterals of F_alpha through X0 (Theorem C(d) of
#      round 9b) is computed exactly in K^4 at one lift of every Wenger base point (all q lifts of a
#      Wenger point give the same graph).  alpha(G_X0) >= |V| - e(G_X0).  We report the number of base
#      points with e(G_X0) = 0 and the mean e(G_X0)/|V|, for
#        alpha_0 = -ab + b^3/e (0 where b e = 0)    [the explicit local counterexample at the origin]
#        alpha_Q = b^2 - a e                         [all stars planar at every base point]
#        v5 = a^2, a random alpha, constant alpha.
# (G2) 2+2 searches on F_{alpha_0} with round 9b's search code (round9b_search, MODE=22), and an
#      independent recount of I_RB and of 2+2 quadrilaterals with round9b_verify.pair_counts.
# Usage: python3 round10a_global.py census q1,q2,...
#        python3 round10a_global.py prep RUNDIR [kinds]   (prints search jobs; kinds e.g. alpha0,Q)
#        python3 round10a_global.py verify RUNDIR
#        python3 round10a_global.py thmA q1,q2,...   (Theorem A |D| statistics for alpha_Q)
import glob
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_common import slopefield, write_inc, point_lines  # noqa: E402
from round10a_graph import W_through  # noqa: E402


def alpha_kind(q, kind, seed=1):
    F = GF(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    rng = np.random.default_rng(300 + seed)
    T = np.zeros((q, q, q), dtype=np.int64)
    if kind == "rand":
        return rng.integers(0, q, size=(q, q, q))
    if kind == "const":
        return T
    for a in range(q):
        for b in range(q):
            for e in range(q):
                if kind == "alpha0":
                    T[a, b, e] = A[neg[M[a, b]], M[M[M[b, b], b], inv[e]]] if (b and e) else 0
                elif kind == "Q":
                    T[a, b, e] = A[M[b, b], neg[M[a, e]]]
                elif kind == "a2":
                    T[a, b, e] = M[a, a]
                else:
                    raise ValueError(kind)
    return T


def census(q, kind):
    F = GF(q)
    T = alpha_kind(q, kind)
    nV = q * (q - 1) ** 2
    es = []
    for x0 in range(q):
        for y0 in range(q):
            for w0 in range(q):
                W = W_through(F, T, (x0, y0, 0, w0))
                es.append(int((W * (W - 1) // 2).sum()))
    es = np.array(es)
    return es, nV


def prep(rundir):
    os.makedirs(rundir, exist_ok=True)
    exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), "round9b_search")
    secs = {5: 90, 7: 150, 9: 240, 11: 300}
    kinds = sys.argv[3].split(",") if len(sys.argv) > 3 else ["alpha0"]
    for kind in kinds:
        for q in [5, 7, 9, 11]:
            T = alpha_kind(q, kind)
            LP, meta = slopefield(q, T)
            inc = os.path.join(rundir, f"inc_{kind}_{q}.txt")
            if not os.path.exists(inc):
                write_inc(inc, q, LP)
                np.save(os.path.join(rundir, f"alpha_{kind}_{q}.npy"), T)
            for sd in [1, 2, 3]:
                out = os.path.join(rundir, f"col_{kind}_{q}_22_rnd_{sd}.txt")
                print(f"MODE=22 {exe} {inc} {sd} {secs[q]} {out}")


def verify(rundir):
    from round9b_verify import pair_counts
    print("=== round10a_global.py verify (2+2 searches on F_alpha0, F_alphaQ) ===")
    for fn in sorted(glob.glob(os.path.join(rundir, "col_*_22_rnd_*.txt"))):
        kind, q = os.path.basename(fn).split("_")[1], int(os.path.basename(fn).split("_")[2])
        T = np.load(os.path.join(rundir, f"alpha_{kind}_{q}.npy"))
        LP, meta = slopefield(q, T)
        PL = point_lines(q, LP)
        col = np.loadtxt(fn, dtype=np.int64)
        NP = q ** 4
        dR = np.bincount(LP[col == 1].ravel(), minlength=NP)
        dB = np.bincount(LP[col == 2].ravel(), minlength=NP)
        I = int((dR * dB).sum())
        n22, rrbb, rbrb, mx = pair_counts(q, LP, PL, col)
        extra = f"; Prop. 4.2 bound (3/2)q^4(q-1) = {1.5 * q ** 4 * (q - 1):.0f}" if kind == "Q" else ""
        print(f"   {os.path.basename(fn)}: q={q} I_RB={I} = {I / q ** 5:.3f} q^5, 2+2 quadrilaterals={n22}{extra}")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "census":
        print("=== round10a_global.py census: quadrilaterals through each Wenger base point (exact, K^4) ===")
        for q in [int(t) for t in sys.argv[2].split(",")]:
            for kind in ["alpha0", "Q", "a2", "rand", "const"]:
                t0 = time.time()
                es, nV = census(q, kind)
                print(f"   q={q} alpha={kind:6s}: base points with no quadrilateral = {int((es == 0).sum())}/{q ** 3}; "
                      f"mean e(G_X0)/|V| = {es.mean() / nV:.3f}, min = {es.min() / nV:.3f}, max = {es.max() / nV:.3f}; "
                      f"#base points with e(G_X0) <= |V|/2: {int((es <= nV / 2).sum())}  [{time.time() - t0:.0f}s]", flush=True)
    elif mode == "thmA":
        # alpha_Q: round 9b Theorem A column-difference sets |D| and the resulting bound
        from round9b_bounds import block_D_stats
        for q in [int(t) for t in sys.argv[2].split(",")]:
            F = GF(q)
            S, h = block_D_stats(q, alpha_kind(q, "Q"), F)
            tA = sum(q * min(S[t, u] for u in range(q) if u != t) for t in range(q))
            print(f"   alpha_Q q={q}: |D| values over all blocks/column pairs = {np.nonzero(h)[0].tolist()}; "
                  f"Theorem A bound = {tA} = {tA / q ** 6:.3f} q^6 (trivial q^6/4)")
    elif mode == "prep":
        prep(sys.argv[2])
    else:
        verify(sys.argv[2])
