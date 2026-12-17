# Round 11a, task 1: exact CL(alpha) = q^{-3} sum over Wenger base points of alpha(G_X0)
# (each Wenger base point stands for its q lifts, which have isomorphic graphs, so this equals
#  q^{-4} sum over X0 in K^4).  Graphs built directly in K^4 (round11a_core), independence numbers by
# CP-SAT per component, every returned independent set re-checked against the far-point groups.
# Also: e(G_X0) split into clique (two-time) and matching (four-time) edges, for the counting identity.
# Usage: python round11a_cl.py q kind[,kind...] [seed] [nproc] [timelimit] [bp_subset: all|origin]
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, alpha_table, mis_exact, check_independent, count_edges  # noqa: E402

_G = None
_T = None


def _init(q, T):
    global _G, _T
    _G = Geometry(q)
    _T = T


def _solve(args):
    k, tl, wk = args
    (groups, types), = _G.collision_data(_T, which=[k])
    ec, em = count_edges(groups, types)
    val, opt, ch = mis_exact(_G.nV, groups, time_limit=tl, workers=wk)
    ok = check_independent(groups, ch)
    return k, val, opt, ok, len(ch), ec, em


def run(q, T, nproc=48, tl=600.0, which=None, label=""):
    G = Geometry(q)
    which = list(range(q ** 3)) if which is None else which
    t0 = time.time()
    if len(which) <= 4:
        _init(q, T)
        res = [_solve((k, tl, nproc)) for k in which]
    else:
        with Pool(nproc, initializer=_init, initargs=(q, T)) as P:
            res = P.map(_solve, [(k, tl, int(os.environ.get('R11A_WK', '1'))) for k in which], chunksize=1)
    res.sort()
    vals = np.array([r[1] for r in res])
    lows = np.array([r[4] for r in res])
    opt = all(r[2] for r in res)
    ok = all(r[3] for r in res)
    ec = np.array([r[5] for r in res])
    em = np.array([r[6] for r in res])
    nV = G.nV
    return dict(q=q, label=label, n=len(which), CL=vals.mean(), CL_low=lows.mean(), vals=vals, opt=opt,
                indep_ok=ok, ec=ec, em=em, nV=nV, secs=time.time() - t0)


def report(r, out=print):
    q, nV = r["q"], r["nV"]
    v = r["vals"]
    e = r["ec"] + r["em"]
    out(f"  q={q} {r['label']:10s} base pts={r['n']}: CL={r['CL']:.2f} = {r['CL'] / (q - 1) ** 2:.3f}(q-1)^2 "
        f"= {r['CL'] / nV:.3f}|V|; min/max alpha(G) = {v.min()}/{v.max()} ({v.min() / nV:.3f}/{v.max() / nV:.3f}|V|); "
        f"#alpha(G)>=|V|/2: {int((v >= nV / 2).sum())}; mean e/|V| = {e.mean() / nV:.3f} "
        f"(clique {r['ec'].mean() / nV:.3f}, match {r['em'].mean() / nV:.3f}); exact={r['opt']} "
        f"indep-check={r['indep_ok']} [{r['secs']:.0f}s]", flush=True)


if __name__ == "__main__":
    q = int(sys.argv[1])
    kinds = sys.argv[2].split(",")
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 48
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 600.0
    sub = sys.argv[6] if len(sys.argv) > 6 else "all"
    for kind in kinds:
        if kind.endswith(".npy"):
            T = np.load(kind)
            lab = os.path.basename(kind)[:-4]
        else:
            T = alpha_table(q, kind, seed=seed)
            lab = kind + (f"#{seed}" if kind == "rand" else "")
        if sub == "origin":
            which = [0]
        elif sub.startswith("sample"):
            rng = np.random.default_rng(int(sub[6:]) if len(sub) > 6 else 0)
            which = sorted(rng.choice(q ** 3, size=min(q ** 3, 24), replace=False).tolist())
        else:
            which = None
        r = run(q, T, nproc=nproc, tl=tl, which=which, label=lab)
        report(r)
        os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "round11a_runs"), exist_ok=True)
        np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), "round11a_runs", f"cl_{q}_{lab}.npz"),
                 vals=r["vals"], ec=r["ec"], em=r["em"])
