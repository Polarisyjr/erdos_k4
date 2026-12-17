# Checks for parallel/I_prime: (1) moment-direction injectivity == G translation criterion == K^4 far points;
# (2) Problem Q' (b0=s^2, lam=2sx+t(x,R)) twisted-line injectivity == translation criterion;
# (3) Codex/C closed forms t = kappa*x^3/R under Q' for q=7,11,13.
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'G_ls2', 'scripts'))
from prime_tools import far_point_pairs, translation_pairs, inv_table


def moment_pairs(q, b0, lam, U):
    """conflict iff same line of direction (1,h,h^2) in (s,x,R), line not inside plane R=h x (h!=0),
    and lam - h b0(s) equal.  Vertices (u,r,s) -> (s, x=1/u, R=1/(ur))."""
    inv = inv_table(q)
    bad = set()
    for h in range(q):
        buckets = {}
        for (u, r, s) in U:
            x, R = int(inv[u]), int(inv[u * r % q])
            key = ((x - h * s) % q, (R - h * h * s) % q, (int(lam[u, r, s]) - h * int(b0[s])) % q)
            if h != 0 and (R - h * x) % q == 0:
                continue  # exempt line (r = r')
            buckets.setdefault(key, []).append((u, r, s))
        for vs in buckets.values():
            for a, b in itertools.combinations(vs, 2):
                bad.add(frozenset([a, b]))
    return bad


def problemQ_pairs(q, tcl, T):
    """clique-level conflicts for b0=s^2, lam=2 s x + t(x,R); cliques (x,R) in T.
    conflict iff exists h!=0: R'-R = h (x'-x), R - h x != 0, and t + x^2/h equal."""
    inv = inv_table(q)
    bad = set()
    for h in range(1, q):
        hi = int(inv[h])
        buckets = {}
        for (x, R) in T:
            rho0 = (R - h * x) % q
            if rho0 == 0:
                continue
            key = (rho0, (tcl[(x, R)] + x * x * hi) % q)
            buckets.setdefault(key, []).append((x, R))
        for vs in buckets.values():
            for a, b in itertools.combinations(vs, 2):
                bad.add(frozenset([a, b]))
    return bad


def lift_cliques(q, tcl, T):
    inv = inv_table(q)
    b0 = np.array([s * s % q for s in range(q)])
    lam = np.zeros((q, q, q), dtype=np.int64)
    U = []
    for (x, R) in T:
        u = int(inv[x]); r = int(x * inv[R] % q)  # R = 1/(u r) = x/r
        for s in range(q):
            lam[u, r, s] = (2 * s * x + tcl[(x, R)]) % q
            U.append((u, r, s))
    return b0, lam, U


def clique_of(q, v):
    inv = inv_table(q)
    u, r, s = v
    return (int(inv[u]), int(inv[u * r % q]))


out = []
for q in (7, 11):
    rng = np.random.default_rng(100 + q)
    V = [(u, r, s) for u in range(1, q) for r in range(1, q) for s in range(q)]
    for trial in range(2):
        b0 = rng.integers(0, q, q)
        lam = rng.integers(0, q, (q, q, q))
        U = [v for v in V if rng.random() < 0.4]
        A = translation_pairs(q, b0, lam, U); B = moment_pairs(q, b0, lam, U)
        C = far_point_pairs(q, b0, lam, U)
        out.append(f"q={q} random trial {trial}: translation={len(A)} moment-lines={len(B)} K4={len(C)} equal={A==B==C}")
    # Problem Q'
    for trial in range(2):
        T = [(x, R) for x in range(1, q) for R in range(1, q) if rng.random() < 0.5]
        tcl = {c: int(rng.integers(0, q)) for c in T}
        b0, lam, U = lift_cliques(q, tcl, T)
        A = translation_pairs(q, b0, lam, U)
        Acl = set(frozenset([clique_of(q, a), clique_of(q, b)]) for a, b in (tuple(e) for e in A))
        Bcl = problemQ_pairs(q, tcl, T)
        out.append(f"q={q} ProblemQ trial {trial}: clique-pairs via translation={len(Acl)} via Q'={len(Bcl)} equal={Acl==Bcl}")
for q in (7, 11, 13):
    inv = inv_table(q)
    T = [(x, R) for x in range(1, q) for R in range(1, q)]
    res = []
    for kappa in range(1, q):
        tcl = {(x, R): kappa * x ** 3 * int(inv[R]) % q for (x, R) in T}
        res.append((kappa, len(problemQ_pairs(q, tcl, T))))
    out.append(f"q={q} full t=kappa x^3/R: conflicts per kappa {res}")
print("\n".join(out))
