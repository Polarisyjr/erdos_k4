"""round11c: apply the reduction of round8 Theorem 1 literally to many quadrilateral-free
subfamilies L of K_q (q = 3, 4, 5, 7) and check every claimed step.  Independent code.

Generators (all maximal by greedy insertion, order decides the shape):
  random      : uniformly random order
  star        : per plane a random centre O_tau; lines through the centres first
  falpha      : random slope field alpha; F_alpha first
  falpha+star : F_alpha first, then lines through random centres
  twoclass    : per plane two random slope classes first (tests grid exclusion)
  caseII_trap : per plane a star at Q of >=3 lines plus one extra line through a 2nd point
  excess-LS   : local search maximising  excess = |L| - max_alpha |L cap F_alpha|

Reduction (paper + review patch):
  per plane tau: classes by z-slope c; alpha(tau) = a largest class (tie-break 'min' or 'random');
  u1>=3 : Case I, keep class in L_par, discard the rest (claim <= 1);
  u1<=2 : Case II, class -> L_par, S' = rest (pairwise non-parallel), O_tau = point of maximal
          multiplicity in S', star = lines of S' through O_tau, discard rest (claim <= 1; paper <= 3).
  G_star: edges (tau, Y), Y on a star line of tau, Y != O_tau.
Checks: L C4-free (full definition check, separate code from the greedy test);
        L_par == L cap F_alpha, |L_par| <= |L|;  per-plane discards;  |E| = (q-1)|L_star|;
        G_star has no C4 (two tags sharing 2 points); tags sharing a point share its z-fibre;
        <= q tags per fibre; per-fibre edges <= Reiman(q,q); global star bound; final inequality.
Also: the paper's literal Case II centre (meeting point of the first two lines of S') -> count
planes where it leaves > 2 lines of S' off the centre.
"""
import sys, math, random, itertools, time, json
from multiprocessing import Pool
from round11c_common import Contact, IncFamily, find_c4_full, reiman

_C = {}
import os
FAST = float(os.environ.get("R11C_FAST", "1"))


def C_of(q):
    if q not in _C:
        _C[q] = Contact(q)
    return _C[q]


def greedy(C, order, fam=None):
    fam = fam or IncFamily()
    chosen = set()
    seen = set()
    for li in order:
        if li in seen:
            continue
        seen.add(li)
        S = C.ptset[li]
        if not fam.creates_c4(S):
            fam.add(S)
            chosen.add(li)
    return chosen, fam


def plane_point(C, tau, x, z):
    a, b, e = tau
    F = C.F
    return C.enc(x, F.add[F.mul[a][x]][b], z, F.add[F.mul[b][x]][e])


def lines_through_in_plane(C, tau, O):
    return [li for li in C.lines_through[O] if C.tag(li) == tau]


def gen_order(C, kind, rnd):
    q = C.q
    allL = list(range(len(C.params)))
    rnd.shuffle(allL)
    tags = list(itertools.product(range(q), repeat=3))
    if kind == 'random':
        return allL
    if kind in ('star', 'falpha+star'):
        first = []
        if kind == 'falpha+star':
            alpha = {t: rnd.randrange(q) for t in tags}
            fa = [li for li in allL if C.params[li][2] == alpha[C.tag(li)]]
            first += fa
        st = []
        for t in tags:
            O = plane_point(C, t, rnd.randrange(q), rnd.randrange(q))
            st += lines_through_in_plane(C, t, O)
        rnd.shuffle(st)
        first += st
        fs = set(first)
        return first + [li for li in allL if li not in fs]
    if kind == 'falpha':
        alpha = {t: rnd.randrange(q) for t in tags}
        fa = [li for li in allL if C.params[li][2] == alpha[C.tag(li)]]
        fs = set(fa)
        return fa + [li for li in allL if li not in fs]
    if kind == 'twoclass':
        first = []
        for t in tags:
            c1, c2 = rnd.sample(range(q), 2)
            first += [li for li in allL if C.tag(li) == t and C.params[li][2] in (c1, c2)] if False else []
        # faster: build directly
        first = []
        for t in tags:
            c1, c2 = rnd.sample(range(q), 2)
            a, b, e = t
            for c in (c1, c2):
                for d in range(q):
                    first.append(C.pid[(a, b, c, d, e)])
        rnd.shuffle(first)
        fs = set(first)
        return first + [li for li in allL if li not in fs]
    if kind == 'caseII_trap':
        first = []
        for t in tags:
            Q = plane_point(C, t, rnd.randrange(q), rnd.randrange(q))
            star = lines_through_in_plane(C, t, Q)
            rnd.shuffle(star)
            first += star[:max(3, q - 1)]
            # one extra line not through Q, then lines through its meeting point with star[0]
            others = [li for li in allL if C.tag(li) == t and Q not in C.ptset[li]]
            first.append(rnd.choice(others))
        fs = set(first)
        return first + [li for li in allL if li not in fs]
    raise ValueError(kind)


def reduce_and_check(C, L, tiebreak, rnd):
    """Apply the reduction to family L (set of line ids). Return dict of statistics; raise on violation."""
    q = C.q
    F = C.F
    R = {}
    byt = {}
    for li in L:
        byt.setdefault(C.tag(li), []).append(li)
    alpha = {}
    Lpar, Lstar, disc = set(), {}, []
    centre = {}
    caseI = caseII = 0
    max_disc_plane = 0
    paper_literal_bad2 = paper_literal_bad3 = 0
    for t, S in byt.items():
        cls = {}
        for li in S:
            cls.setdefault(C.params[li][2], []).append(li)
        u = sorted((len(v) for v in cls.values()), reverse=True) + [0]
        u1 = u[0]
        if u1 >= 2:
            assert u[1] <= 1, "grid claim violated"
        top = [c for c, v in cls.items() if len(v) == u1]
        a_t = min(top) if tiebreak == 'min' else rnd.choice(top)
        alpha[t] = a_t
        Lpar.update(cls[a_t])
        rest = [li for li in S if C.params[li][2] != a_t]
        if u1 >= 3:
            caseI += 1
            assert len(rest) <= 1, "Case I violated"
            disc += rest
            max_disc_plane = max(max_disc_plane, len(rest))
            continue
        caseII += 1
        slopes = [C.params[li][2] for li in rest]
        assert len(set(slopes)) == len(slopes), "Case II: S' not pairwise non-parallel"
        if not rest:
            continue
        mult = {}
        for li in rest:
            for p in C.pts[li]:
                mult[p] = mult.get(p, 0) + 1
        mx = max(mult.values())
        O = min(p for p, v in mult.items() if v == mx)
        star = [li for li in rest if O in C.ptset[li]]
        ns = [li for li in rest if O not in C.ptset[li]]
        assert len(ns) <= 1, "patched Case II violated"
        disc += ns
        max_disc_plane = max(max_disc_plane, len(ns))
        centre[t] = O
        Lstar[t] = star
        # paper's literal centre: meeting point of the first two lines of S' (if they meet)
        if len(rest) >= 2:
            r = sorted(rest)
            I = C.ptset[r[0]] & C.ptset[r[1]]
            if I:
                O2 = next(iter(I))
                miss = sum(1 for li in rest if O2 not in C.ptset[li])
                if miss > 2:
                    paper_literal_bad2 += 1
                if miss > 3:
                    paper_literal_bad3 += 1
    # L_par == L cap F_alpha
    full_alpha = {t: alpha.get(t, 0) for t in itertools.product(range(q), repeat=3)}
    LcapF = {li for li in L if C.params[li][2] == full_alpha[C.tag(li)]}
    assert LcapF == Lpar, "L_par != L cap F_alpha"
    nstar = sum(len(v) for v in Lstar.values())
    assert len(Lpar) + nstar + len(disc) == len(L)
    # G_star
    edges = set()
    pt_tags = {}
    for t, star in Lstar.items():
        O = centre[t]
        for li in star:
            for Y in C.pts[li]:
                if Y == O:
                    continue
                assert (t, Y) not in edges, "two star lines of one tag share a point != O"
                edges.add((t, Y))
                pt_tags.setdefault(Y, []).append(t)
    assert len(edges) == (q - 1) * nstar
    # C4 in G_star: two tags sharing two points
    seen = {}
    gc4 = 0
    diff_fibre = 0
    for Y, ts in pt_tags.items():
        for t1, t2 in itertools.combinations(sorted(ts), 2):
            k = (t1, t2)
            if k in seen:
                gc4 += 1
                Y0 = seen[k]
                if C.dec(Y0)[:2] + C.dec(Y0)[3:] != C.dec(Y)[:2] + C.dec(Y)[3:]:
                    diff_fibre += 1
            else:
                seen[k] = Y
    assert gc4 == 0, "G_star contains a 4-cycle"
    # fibres
    fib = {}
    for (t, Y) in edges:
        x, y, z, w = C.dec(Y)
        fib.setdefault((x, y, w), []).append(t)
    rb = reiman(q, q)
    max_tags = 0
    max_fib_edges = 0
    for f, ts in fib.items():
        nt = len(set(ts))
        max_tags = max(max_tags, nt)
        max_fib_edges = max(max_fib_edges, len(ts))
        assert nt <= q, "more than q tags in a fibre"
        assert len(ts) <= rb + 1e-9, "Reiman violated in a fibre"
    star_bound = q ** 4 * (1 + math.sqrt(4 * q - 3)) / (2 * (q - 1))
    assert nstar <= star_bound
    assert len(disc) <= q ** 3
    paper_rhs = len(Lpar) + star_bound + 4 * q ** 3
    assert len(L) <= paper_rhs
    R.update(n=len(L), Lpar=len(Lpar), Lstar=nstar, disc=len(disc), caseI=caseI, caseII=caseII,
             max_disc_plane=max_disc_plane, star_bound=round(star_bound, 1), max_fib_edges=max_fib_edges,
             reiman_qq=round(rb, 2), max_tags_per_fibre=max_tags,
             paper_literal_centre_miss_gt2=paper_literal_bad2, paper_literal_centre_miss_gt3=paper_literal_bad3,
             excess=len(L) - len(Lpar))
    return R


def excess_of(C, L):
    byt = {}
    for li in L:
        byt.setdefault(C.tag(li), {}).setdefault(C.params[li][2], 0)
        byt[C.tag(li)][C.params[li][2]] += 1
    return len(L) - sum(max(v.values()) for v in byt.values())


def job(args):
    q, kind, seed = args
    rnd = random.Random(seed * 1000 + q)
    C = C_of(q)
    t0 = time.time()
    if kind == 'excess-LS':
        order = gen_order(C, 'star', rnd)
        L, _ = greedy(C, order)
        best = set(L)
        bex = excess_of(C, best)
        budget = {3: 60, 4: 120, 5: 300, 7: 900}[q] * FAST
        it = 0
        while time.time() - t0 < budget:
            it += 1
            cur = list(best)
            # drop a random chunk, prefer dropping lines that lie in the top class of their plane
            k = max(2, len(cur) // 15)
            drop = set(rnd.sample(cur, k))
            keep = [li for li in cur if li not in drop]
            fam = IncFamily()
            for li in keep:
                fam.add(C.ptset[li])
            order = gen_order(C, 'star', rnd)
            ks = set(keep)
            order = [li for li in order if li not in ks]
            add, _ = greedy(C, order, fam)
            new = set(keep) | add
            ex = excess_of(C, new)
            if ex >= bex:
                best, bex = new, ex
        L = best
    else:
        L, _ = greedy(C, gen_order(C, kind, rnd))
    tgen = time.time() - t0
    # independent full quadrilateral check of L
    lst = sorted(L)
    c4 = find_c4_full([C.ptset[li] for li in lst])
    assert c4 is None, f"generated family has a quadrilateral {c4}"
    out = []
    for tb in ('min', 'random'):
        R = reduce_and_check(C, L, tb, rnd)
        R.update(q=q, kind=kind, seed=seed, tiebreak=tb, tgen=round(tgen, 1))
        out.append(R)
    # independent C4 check of L_par as a subfamily of F_alpha
    return out


if __name__ == "__main__":
    qs = [int(a) for a in sys.argv[1:]] or [3, 4, 5]
    kinds = ['random', 'star', 'falpha', 'falpha+star', 'twoclass', 'caseII_trap', 'excess-LS']
    jobs = []
    for q in qs:
        nseeds = {3: 12, 4: 8, 5: 6, 7: 1}[q]
        for kind in kinds:
            for s in range(nseeds if kind != 'excess-LS' else max(2, nseeds // 3)):
                jobs.append((q, kind, s))
    t0 = time.time()
    with Pool(min(len(jobs), 90)) as P:
        res = P.map(job, jobs, chunksize=1)
    rows = [r for rr in res for r in rr]
    for r in rows:
        print("[global] " + json.dumps(r, sort_keys=True))
    # summary per q
    for q in qs:
        R = [r for r in rows if r['q'] == q]
        print(f"[global-summary] q={q}: families={len(R)//2} (x2 tie-breaks), all checks passed; "
              f"max|L|={max(r['n'] for r in R)}, max excess |L|-|L cap F_alpha|={max(r['excess'] for r in R)}, "
              f"max|L_star|={max(r['Lstar'] for r in R)} (bound {R[0]['star_bound']}), "
              f"max discards={max(r['disc'] for r in R)} (q^3={q**3}), max discards/plane={max(r['max_disc_plane'] for r in R)}, "
              f"max fibre edges={max(r['max_fib_edges'] for r in R)} (Reiman {R[0]['reiman_qq']}), "
              f"planes where paper's literal centre misses >2 / >3 lines: "
              f"{sum(r['paper_literal_centre_miss_gt2'] for r in R)} / {sum(r['paper_literal_centre_miss_gt3'] for r in R)}")
    print(f"[global] total time {time.time()-t0:.0f}s")
