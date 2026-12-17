# Round 10a: driver for round10a_local.cpp (fixed star labels b0, free labels B) and independent
# re-check of its dumps with round 9b's H formula (B(v) = b0(s) - r * lam(v)).
# Also prints the "affine-agreement" lower bound  alpha(Lambda'_{b0}) >= (q-1)^2 * max_g #{s: b0(s)=g(s)}
# over affine g (round 10a Proposition 3).
# Usage: python3 round10a_anneal.py write RUNDIR      -> graph files + job list on stdout
#        python3 round10a_anneal.py check RUNDIR       -> re-check all dumps
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_local_graph import build  # noqa: E402
from round10a_graph import H_of  # noqa: E402
from round10a_theta import lifted_data, b0_of  # noqa: E402

QS = [5, 7, 9, 11, 13, 17]
KINDS = [("zero", 1), ("sq", 1), ("cube", 1), ("rand", 1), ("rand", 2)]
SECS = {5: 60, 7: 120, 9: 180, 11: 240, 13: 300, 17: 420}
EXE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "round10a_local")


def affine_agreement(F, b0):
    q = F.q
    A, M, neg = F.A, F.M, F.neg
    best = 0
    for be in range(q):
        for c in range(q):
            best = max(best, sum(1 for t in range(q) if b0[t] == A[M[be, t], c]))
    return best


def tag(q, kind, seed):
    return f"{kind}{seed if kind == 'rand' else ''}_{q}"


def write(rundir):
    os.makedirs(rundir, exist_ok=True)
    for q in QS:
        for kind, seed in KINDS:
            b0 = b0_of(q, kind, seed)
            F, V, E, two, phi, clique = lifted_data(q, b0)
            A, neg = F.A, F.neg
            Sub = A[:, neg]
            fn = os.path.join(rundir, f"lg_{tag(q, kind, seed)}.txt")
            with open(fn, "w") as f:
                f.write(f"{len(V)} {len(E)} {q}\n")
                np.savetxt(f, Sub, fmt="%d")
                np.savetxt(f, np.stack([E[:, 0], E[:, 1], phi], axis=1), fmt="%d")
            np.save(os.path.join(rundir, f"b0_{tag(q, kind, seed)}.npy"), b0)
            for rs in [1, 2]:
                out = os.path.join(rundir, f"ld_{tag(q, kind, seed)}_{rs}.txt")
                print(f"{EXE} {fn} {rs} {SECS[q]} - {out}")


def check(rundir):
    print("=== round10a_anneal.py check ===")
    for fn in sorted(glob.glob(os.path.join(rundir, "ld_*.txt"))):
        base = os.path.basename(fn)[3:-4]
        t, rs = base.rsplit("_", 1)
        q = int(t.rsplit("_", 1)[1])
        b0 = np.load(os.path.join(rundir, f"b0_{t}.npy"))
        F, V, E = build(q)
        A, M, neg = F.A, F.M, F.neg
        dat = np.loadtxt(fn, dtype=np.int64)
        inU, lam = dat[:, 0], dat[:, 1]
        s, x, m = V.T
        r = M[A[s, neg[m]], x]
        B = A[b0[s], neg[M[r, lam]]]
        kept = H_of(F, E, b0, B) == 0
        bad = int((kept & (inU[E[:, 0]] == 1) & (inU[E[:, 1]] == 1)).sum())
        U = int(inU.sum())
        print(f"   {base}: q={q} |U|={U} |U|/(q-1)^2={U / (q - 1) ** 2:.3f} |U|/|V|={U / len(V):.3f} "
              f"surviving edges inside U (9b H formula) = {bad}; affine agreement A(b0) = {affine_agreement(F, b0)}")


if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(sys.argv[2])
    else:
        check(sys.argv[2])
