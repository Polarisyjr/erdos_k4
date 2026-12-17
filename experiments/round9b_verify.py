# Round 9b: independent exact re-verification of the slope-field search outputs.
# For each (alpha, q, mode) the best run in search.log is re-checked from the colouring file:
#   * I_RB and the maximal point degree recomputed from the incidences (python, not the C++ code);
#   * number of 2+2 quadrilaterals (mode 22) or RRBB quadrilaterals (mode pair) recounted by
#     endpoint-pair counting with numpy (F_alpha is triangle-free, round 8 S0 / Lemma 1.1, so two
#     distinct 2-paths with equal endpoints form a genuine quadrilateral);
#   * q <= 7: additionally a direct dictionary enumeration of quadrilaterals (round8_contact_cross);
#   * Theorem A of the round 9b note: I_RB(t) <= q * sum_g sum_{y1<y2} |D_{t,u,g}(y1,y2)| for all t != u.
# Usage: python3 round9b_verify.py RUNDIR [q1,q2,...]
import os
import re
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_common import slopefield, point_lines  # noqa: E402
from round9b_bounds import block_D_stats  # noqa: E402


def pair_counts(q, LP, PL, col):
    """Return (#2+2 quadrilaterals, #RRBB quadrilaterals, #RBRB quadrilaterals, max mixed per pair)."""
    NP = q ** 4
    Ys, A1, A2 = [], [], []
    for i in range(q):
        for j in range(i + 1, q):
            l1, l2 = PL[:, i], PL[:, j]
            m = (col[l1] > 0) & (col[l2] > 0)
            Ys.append(np.nonzero(m)[0])
            A1.append(l1[m])
            A2.append(l2[m])
    Y = np.concatenate(Ys)
    L1 = np.concatenate(A1)
    L2 = np.concatenate(A2)
    c1, c2 = col[L1], col[L2]
    typ = np.where(c1 != c2, 1, np.where(c1 == 1, 2, 3)).astype(np.int8)
    xY = Y // q ** 3
    keys_all, typ_all = [], []
    chunk = max(1, 4_000_000 // (q * q))
    for s in range(0, len(Y), chunk):
        sl = slice(s, s + chunk)
        X = LP[L1[sl]]                      # n x q (points by time)
        Z = LP[L2[sl]]
        n = X.shape[0]
        xx = np.arange(q)
        keep = (xx[None, :, None] != xY[sl, None, None]) & (xx[None, None, :] != xY[sl, None, None])
        XX = np.broadcast_to(X[:, :, None], (n, q, q))[keep]
        ZZ = np.broadcast_to(Z[:, None, :], (n, q, q))[keep]
        tt = np.broadcast_to(typ[sl, None, None], (n, q, q))[keep]
        k = np.minimum(XX, ZZ).astype(np.int64) * NP + np.maximum(XX, ZZ)
        keys_all.append(k)
        typ_all.append(tt)
    keys = np.concatenate(keys_all)
    tt = np.concatenate(typ_all)
    order = np.argsort(keys, kind="stable")
    keys, tt = keys[order], tt[order]
    start = np.concatenate([[0], np.nonzero(np.diff(keys))[0] + 1])
    nm = np.add.reduceat((tt == 1).astype(np.int64), start)
    nr = np.add.reduceat((tt == 2).astype(np.int64), start)
    nb = np.add.reduceat((tt == 3).astype(np.int64), start)
    # each RRBB quadrilateral is seen once in rr*bb (one diagonal) and once in C(mix,2) (other
    # diagonal); each RBRB quadrilateral is seen twice in C(mix,2) (both diagonals)
    rrbb = int((nr * nb).sum())
    cmix = int((nm * (nm - 1) // 2).sum())
    assert (cmix - rrbb) % 2 == 0
    rbrb = (cmix - rrbb) // 2
    return rrbb + rbrb, rrbb, rbrb, int(nm.max()) if len(nm) else 0


def degrees(q, LP, col):
    NP = q ** 4
    dR = np.bincount(LP[col == 1].ravel(), minlength=NP)
    dB = np.bincount(LP[col == 2].ravel(), minlength=NP)
    return dR, dB


def theoremA_check(q, T, LP, col):
    F = GF(q)
    S, _ = block_D_stats(q, T, F)
    dR, dB = degrees(q, LP, col)
    It = np.array([(dR * dB)[t * q ** 3:(t + 1) * q ** 3].sum() for t in range(q)])
    viol = 0
    for t in range(q):
        for u in range(q):
            if u != t and It[t] > q * S[t, u]:
                viol += 1
    bound = sum(q * min(S[t, u] for u in range(q) if u != t) for t in range(q))
    return viol, bound


if __name__ == "__main__":
    rundir = sys.argv[1]
    qsel = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else None
    best = {}
    loglines = []
    for fn in sorted(os.listdir(rundir)):
        if fn.startswith("search") and fn.endswith(".log"):
            loglines += open(os.path.join(rundir, fn)).read().splitlines()
    for line in loglines:
        m = re.search(r"inc_(\w+?)_(\d+)\.txt seed=(\d+) mode=(\w+) .*I_RB=(\d+) .*init=(\S+)", line)
        if not m:
            continue
        tag, q, seed, mode, I, init = m.group(1), int(m.group(2)), int(m.group(3)), m.group(4), int(m.group(5)), m.group(6)
        kind = "seed" if init != "-" else "rnd"
        fn = os.path.join(rundir, f"col_{tag}_{q}_{mode}_{kind}_{seed}.txt")
        if qsel and q not in qsel:
            continue
        key = (tag, q, mode)
        if key not in best or I > best[key][0]:
            best[key] = (I, fn, init)
    print("=== round9b_verify.py: best run per (alpha, q, mode), re-verified ===")
    print("    alpha    q  mode  I_RB      I/q^5   I/q^6   maxdeg |R|   |B|    #2+2  #RRBB  #RBRB  maxmix  ThmA-viol  ThmA-bound/q^6  init")
    rows = []
    for (tag, q, mode), (I, fn, init) in sorted(best.items(), key=lambda t: (t[0][0], t[0][1], t[0][2])):
        T = np.load(os.path.join(rundir, f"alpha_{tag}_{q}.npy"))
        LP, meta = slopefield(q, T)
        PL = point_lines(q, LP)
        col = np.loadtxt(fn, dtype=np.int64)
        dR, dB = degrees(q, LP, col)
        I2 = int((dR * dB).sum())
        md = int((dR + dB).max())
        n22, nrrbb, nrbrb, maxmix = pair_counts(q, LP, PL, col)
        extra = ""
        if q <= 5:
            from round8_contact_cross import verify_colouring
            q22, nonquad, I3, _, _, _ = verify_colouring(q ** 4, LP.tolist(), col)
            extra = f"  [direct enumeration: #2+2={q22}, I={I3}]"
        if mode == "22":
            viol, bnd = theoremA_check(q, T, LP, col)
            ta = f"{viol:9d}  {bnd / q ** 6:14.4f}"
        else:
            ta = f"{'-':>9s}  {'-':>14s}"
        ok = (I2 == I) and ((n22 == 0) if mode == "22" else (nrrbb == 0))
        print(f"    {tag:8s} {q:2d}  {mode:4s}  {I2:8d}  {I2 / q ** 5:6.3f}  {I2 / q ** 6:6.4f}  {md:5d}  {int((col == 1).sum()):5d} {int((col == 2).sum()):6d}"
              f"  {n22:6d} {nrrbb:6d} {nrbrb:6d}  {maxmix:5d}  {ta}  {'seed' if init != '-' else 'rnd'}"
              f"{'' if ok else '  <-- MISMATCH'}{extra}")
        sys.stdout.flush()
