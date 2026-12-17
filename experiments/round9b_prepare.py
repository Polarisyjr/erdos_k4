# Round 9b: write incidence files, alpha tables and seed colourings for the slope-field searches,
# and print the job list (one shell command per line) for xargs -P.
# Usage: python3 round9b_prepare.py RUNDIR > jobs.txt
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round9b_common import get_alpha, slopefield, write_inc, seed_colouring  # noqa: E402

rundir = sys.argv[1]
os.makedirs(rundir, exist_ok=True)
exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), "round9b_search")

SECS = {5: 90, 7: 150, 9: 200, 11: 260, 13: 300}
jobs = []


def prep(q, kind, aseed=1):
    tag = f"{kind}{aseed if kind in ('rand', 'fa', 'a2p', 'twoval') else ''}_{q}"
    T = get_alpha(q, kind, aseed)
    LP, meta = slopefield(q, T)
    inc = os.path.join(rundir, f"inc_{tag}.txt")
    if not os.path.exists(inc):
        write_inc(inc, q, LP)
        np.save(os.path.join(rundir, f"alpha_{tag}.npy"), T)
    return tag, inc, meta


def job(q, tag, inc, seed, init=None, mode="22", t0=None):
    out = os.path.join(rundir, f"col_{tag}_{mode}_{'seed' if init else 'rnd'}_{seed}.txt")
    env = f"MODE={mode} "
    if t0 is not None:
        env += f"T0={t0} "
    cmd = f"{env}{exe} {inc} {seed} {SECS[q]} {out}"
    if init:
        cmd += f" {init}"
    jobs.append(cmd)


for q in [5, 7, 9, 11, 13]:
    kinds = ["a2", "a3", "fa", "rand", "k2", "a2p", "b2", "e", "const", "twoval"]
    if q == 9:
        kinds.append("norm")
    for kind in kinds:
        tag, inc, meta = prep(q, kind)
        # random initial colouring, two seeds
        for s in (1, 2):
            job(q, tag, inc, s)
        # structured seeds: v5 construction (red {a=0}) for every alpha (feasible only for a2),
        # K2 construction for k2
        for sk in (["slope0", "k2"] if kind == "k2" else ["slope0"]):
            init = os.path.join(rundir, f"init_{sk}_{tag}.txt")
            np.savetxt(init, seed_colouring(q, meta, sk), fmt="%d")
            job(q, tag, inc, 3, init=init, t0=0.15 * q)
        # paired-only (RRBB) searches
        if kind in ("rand", "a2", "const", "a3", "e", "twoval"):
            job(q, tag, inc, 4, mode="pair")
    # second random alpha
    tag, inc, meta = prep(q, "rand", 2)
    job(q, tag, inc, 1)
    init = os.path.join(rundir, f"init_slope0_{tag}.txt")
    np.savetxt(init, seed_colouring(q, meta, "slope0"), fmt="%d")
    job(q, tag, inc, 3, init=init, t0=0.15 * q)
    job(q, tag, inc, 4, mode="pair")

for j in jobs:
    print(j)
