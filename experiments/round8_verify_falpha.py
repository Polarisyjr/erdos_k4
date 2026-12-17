# Round 8, part S2: independent exact re-verification of the best slope-field search outputs
# (fa_<kind>_<q>_<seed>.col produced by round8_generic_search.cpp on inc_falpha_<kind>_<q>.txt).
# Usage: python3 round8_verify_falpha.py <rundir> <search log>
import os
import re
import sys
import numpy as np
from round8_slopefield import alpha_table, slopefield_lines
from round8_contact_cross import verify_colouring


def numpy_pair_check(npts, L, col):
    """2+2 count for a triangle-free family via endpoint-pair counts (independent of the C++ search):
    sum over endpoint pairs of C(mix,2) + rr*bb.  Triangle-freeness of F_alpha: Lemma 1.1 / S0."""
    L = np.asarray(L)
    PL = [[] for _ in range(npts)]
    for i in np.nonzero(col)[0]:
        for p in L[i]:
            PL[p].append(i)
    keys, types = [], []
    for Y in range(npts):
        ls = PL[Y]
        for i in ls:
            for j in ls:
                if i >= j:
                    continue
                P1 = L[i][L[i] != Y]
                P2 = L[j][L[j] != Y]
                X = np.repeat(P1, len(P2))
                Z = np.tile(P2, len(P1))
                k = np.minimum(X, Z).astype(np.int64) * npts + np.maximum(X, Z)
                ci, cj = col[i], col[j]
                t = 1 if ci != cj else (2 if ci == 1 else 3)
                keys.append(k)
                types.append(np.full(len(k), t, dtype=np.int8))
    keys = np.concatenate(keys)
    types = np.concatenate(types)
    uk, inv = np.unique(keys, return_inverse=True)
    nm = np.bincount(inv, weights=(types == 1), minlength=len(uk))
    nr = np.bincount(inv, weights=(types == 2), minlength=len(uk))
    nb = np.bincount(inv, weights=(types == 3), minlength=len(uk))
    return int((nm * (nm - 1) / 2 + nr * nb).sum())

rundir, logf = sys.argv[1], sys.argv[2]
best = {}
for line in open(logf):
    m = re.search(r"inc_falpha_(\w+?)_(\d+)\.txt seed=(\d+) .*I_RB=(\d+)", line)
    if not m:
        continue
    kind, q, seed, I = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
    if (kind, q) not in best or I > best[(kind, q)][0]:
        best[(kind, q)] = (I, seed)
print("--- S2  slope-field searches: best run per (alpha, q), re-verified exactly")
for (kind, q), (I, seed) in sorted(best.items(), key=lambda t: (t[0][1], t[0][0])):
    T = alpha_table(q, kind, seed=1)
    npts, L, meta = slopefield_lines(q, T)
    col = np.loadtxt(os.path.join(rundir, f"fa_{kind}_{q}_{seed}.col"), dtype=np.int64)
    if q <= 7:
        q22, nonquad, I2, md, nr, nb = verify_colouring(npts, L, col)
        tag = f"2+2 quads={q22}"
    else:
        # q=9: I_RB recount only (the generic search already recounted; full quad check too slow in python)
        dR = np.zeros(npts, dtype=np.int64)
        dB = np.zeros(npts, dtype=np.int64)
        for i, pts in enumerate(L):
            if col[i] == 1:
                dR[pts] += 1
            elif col[i] == 2:
                dB[pts] += 1
        I2, md = int((dR * dB).sum()), int((dR + dB).max())
        nr, nb = int((col == 1).sum()), int((col == 2).sum())
        tag = f"2+2 quads (numpy pair count)={numpy_pair_check(npts, L, col)}"
    print(f"   q={q} alpha={kind:6s}: I_RB={I2} (log {I})  I/q^5={I2/q**5:.3f}  I/q^6={I2/q**6:.4f}  "
          f"maxdeg={md} |R|={nr} |B|={nb}  {tag}")
