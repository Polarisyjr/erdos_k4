# Round 11b, part 2: survey of alpha(G_O) over the functional parameter f of the three classes
#   III: alpha = f(a)              (W_f hosts, contains v5 = a^2)
#   II : alpha = e + f(a)
#   I  : alpha = b^2 - a e + f(a)
# (every homogeneous alpha is equivalent to one of these, round 11b Thm 2).
# G_O is built from the definition in K^4 (round11b_common.local_graph_fast), alpha(G_O) by exact MILP.
# Modes:
#   all5            : every f with f(0)=f(1)=0 at q=5, all three classes
#   orbits7         : one f per orbit of the class symmetry group at q=7 (orbits computed here),
#                     plus a check that alpha(G_O) is constant on 3 random orbit elements for 20 orbits
#   rand Q N TL     : N random f per class at q=Q (time limit TL per component; reports MILP dual bound)
#   special Q TL    : monomials a^k and a few named f at q=Q
import sys
import time
import itertools
import numpy as np
from multiprocessing import Pool
from round11b_common import GF, alpha_table, local_graph_fast, mis

CLS = {"III": (0, 0), "II": (0, 1), "I": (1, 0)}


def value(args):
    q, cls, f, tl = args
    F = GF(q)
    kQ, mu = CLS[cls]
    T = alpha_table(F, f=np.array(f), kQ=kQ, mu=mu)
    k, E = local_graph_fast(F, T)
    v, opt, ub = mis(len(k), E, tl=tl, want_ub=True)
    return cls, tuple(int(t) for t in f), v, opt, ub, len(E)


def normalize(F, f):
    """subtract the affine function agreeing with f at 0 and 1"""
    q, A, M, neg = F.q, F.A, F.M, F.neg
    c0 = f[0]
    c1 = A[f[1], neg[c0]]
    return tuple(int(A[f[a], neg[A[c0, M[c1, a]]]]) for a in range(q))


def group(F, cls):
    q, M = F.q, F.M
    sq = set(int(M[x, x]) for x in range(1, q))
    out = []
    for c in range(1, q):
        for rho in range(1, q):
            for nu in range(q):
                if cls == "II" and ((c in sq) != (rho in sq)):
                    continue
                if cls == "I" and (c not in sq or nu != 0):
                    continue
                out.append((c, rho, nu))
    return out


def act(F, g, f):
    c, rho, nu = g
    A, M = F.A, F.M
    return normalize(F, [int(M[c, f[A[M[rho, a], nu]]]) for a in range(F.q)])


def orbit_reps(F, cls):
    q = F.q
    G = group(F, cls)
    seen = set()
    reps = []
    for tail in itertools.product(range(q), repeat=q - 2):
        f = (0, 0) + tail
        if f in seen:
            continue
        orb = set(act(F, g, f) for g in G)
        seen |= orb
        reps.append((f, len(orb), sorted(orb)))
    return reps


def summarize(q, rows, label):
    n2 = (q - 1) ** 2
    vals = np.array([r[2] for r in rows]) / n2
    print(f"  {label}: {len(rows)} f's; alpha(G_O)/(q-1)^2: min {vals.min():.3f}, mean {vals.mean():.3f}, "
          f"max {vals.max():.3f}  (|V|/(q-1)^2 = {q});  all optimal: {all(r[3] for r in rows)}", flush=True)
    i = int(np.argmax(vals))
    print(f"     argmax f = {rows[i][1]}  value {rows[i][2]}  edges {rows[i][5]}", flush=True)
    i = int(np.argmin(vals))
    print(f"     argmin f = {rows[i][1]}  value {rows[i][2]}  edges {rows[i][5]}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    print(f"=== round11b_survey.py {' '.join(sys.argv[1:])} ===", flush=True)
    t0 = time.time()
    if mode == "all5":
        q = 5
        F = GF(q)
        jobs = [(q, cls, (0, 0) + t, 60) for cls in CLS for t in itertools.product(range(q), repeat=q - 2)]
        with Pool(64) as P:
            res = P.map(value, jobs)
        for cls in CLS:
            summarize(q, [r for r in res if r[0] == cls], f"q=5 class {cls} (all f mod affine)")
            hist = {}
            for r in res:
                if r[0] == cls:
                    hist[r[2]] = hist.get(r[2], 0) + 1
            print(f"     histogram alpha(G_O): {dict(sorted(hist.items()))}")
    elif mode == "orbits7":
        q = 7
        F = GF(q)
        rng = np.random.default_rng(7)
        for cls in CLS:
            reps = orbit_reps(F, cls)
            print(f"  q=7 class {cls}: group size {len(group(F, cls))}, {len(reps)} orbits on f mod affine "
                  f"(total {sum(r[1] for r in reps)} = 7^5)", flush=True)
            jobs = [(q, cls, r[0], 120) for r in reps]
            # invariance check: 20 random orbits, 3 random elements each
            chk = []
            for idx in rng.choice(len(reps), size=min(20, len(reps)), replace=False):
                orb = reps[idx][2]
                for j in rng.choice(len(orb), size=min(3, len(orb)), replace=False):
                    chk.append((q, cls, orb[j], 120))
            with Pool(80) as P:
                res = P.map(value, jobs)
                resc = P.map(value, chk)
            summarize(q, res, f"q=7 class {cls} (orbit representatives)")
            # weight by orbit size
            sizes = np.array([r[1] for r in reps])
            vals = np.array([r[2] for r in res])
            print(f"     orbit-size-weighted mean alpha/(q-1)^2 = {(sizes * vals).sum() / sizes.sum() / 36:.3f}")
            byf = {}
            for r in res:
                byf[r[1]] = r[2]
            rep_of = {}
            for r in reps:
                for g in r[2]:
                    rep_of[g] = r[0]
            bad = sum(1 for r in resc if r[2] != byf[tuple(rep_of[r[1]])])
            print(f"     symmetry check: {len(resc)} random orbit elements, alpha(G_O) differs from its "
                  f"representative in {bad} cases", flush=True)
            hist = {}
            for r, s in zip(res, sizes):
                hist[r[2]] = hist.get(r[2], 0) + int(s)
            print(f"     histogram (weighted by orbit size) alpha(G_O): {dict(sorted(hist.items()))}", flush=True)
    elif mode == "rand":
        q, N, tl = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
        rng = np.random.default_rng(1000 + q)
        jobs = []
        for cls in CLS:
            for _ in range(N):
                f = rng.integers(0, q, q)
                jobs.append((q, cls, tuple(int(t) for t in f), tl))
        with Pool(min(96, len(jobs))) as P:
            res = P.map(value, jobs)
        for cls in CLS:
            rows = [r for r in res if r[0] == cls]
            n2 = (q - 1) ** 2
            lo = np.array([r[2] for r in rows]) / n2
            hi = np.array([r[4] for r in rows]) / n2
            print(f"  q={q} class {cls}, {N} random f: alpha(G_O)/(q-1)^2 in [lower {lo.min():.3f}..{lo.max():.3f}], "
                  f"MILP upper bounds up to {hi.max():.3f}; proven optimal {sum(r[3] for r in rows)}/{N}; "
                  f"edges/|V| mean {np.mean([r[5] for r in rows]) / (q * n2):.3f}", flush=True)
    elif mode == "special":
        q, tl = int(sys.argv[2]), float(sys.argv[3])
        F = GF(q)
        fs = {}
        for k in range(2, q):
            fs[f"a^{k}"] = tuple(F.pw(a, k) for a in range(q))
        fs["inv"] = tuple(int(F.inv[a]) if a else 0 for a in range(q))
        fs["delta0"] = tuple(1 if a == 0 else 0 for a in range(q))
        fs["chi"] = tuple(0 if a == 0 else (1 if any(F.M[x, x] == a for x in range(q)) else int(F.neg[1])) for a in range(q))
        jobs = [(q, cls, f, tl) for cls in CLS for f in fs.values()]
        names = [(cls, nm) for cls in CLS for nm in fs]
        with Pool(min(96, len(jobs))) as P:
            res = P.map(value, jobs)
        n2 = (q - 1) ** 2
        for (cls, nm), r in zip(names, res):
            print(f"  q={q} class {cls} f={nm}: alpha(G_O) = {r[2]}{'' if r[3] else f' (time limit; upper {r[4]})'} "
                  f"= {r[2] / n2:.3f}(q-1)^2, edges {r[5]}", flush=True)
    print(f"[{time.time() - t0:.0f}s]")
