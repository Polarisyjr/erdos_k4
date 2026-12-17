"""Round 12: Delsarte-type LP relaxation for a point-regular (d_X = q), triangle-free, C4-free
family of q^4 lines in AG(4,q)  (= (q,q)-biregular bipartite girth-10 graph with q^4 points per side).

Exact consequences (round12 note, Prop. 2.3):
   A2 := A^2-(q-2)A-kI is the 0/1 matrix of point pairs at distance 2,
   B  := J-I-A-A2 is 0/1 (distance >= 3), delta-regular, delta = 3q^3-4q^2+2q-1, k = q(q-1).
Relaxation: a nonnegative measure w (total mass N-1) on possible eigenvalues lambda of A on 1^perp, with
   * moments 0..4 fixed: tr A = 0, tr A^2 = Nk, tr A^3 = Nk(q-2), tr A2^2 = N k(k-q+1);
   * support: |lambda|<=k, |a2(lambda)|<=k(k-q+1), |b(lambda)|<=delta;
   * tr(P1...Pm) >= 0 for all cyclic words of length 3,4 in {A,A2,B} of degree > 4
     (degree <= 4 words are fixed by the moments, e.g. tr(AAB)=0) and tr(A^5),tr(A2^5),tr(B^5) >= 0.
The LP is solved in scaled variables t = lambda/q, then the solution's support is re-weighted EXACTLY
(mpmath, 60 digits) on the support points and all constraints are re-checked: this is a certified
feasibility witness (a finite atomic measure satisfying every listed constraint).
q = 3, 4 are sanity checks (actual families K_3(m^2+c^2), K_4(mb) exist).
"""
import itertools, sys
import numpy as np
from scipy.optimize import linprog
import mpmath as mp
mp.mp.dps = 60

def words_list():
    deg = {'A': 1, 'A2': 2, 'B': 2}
    ws = []
    for L in (3, 4):
        for wd in itertools.product(['A', 'A2', 'B'], repeat=L):
            c = min(wd[i:] + wd[:i] for i in range(L))
            if c not in ws and sum(deg[x] for x in c) > 4:
                ws.append(c)
    ws += [('A',) * 5, ('A2',) * 5, ('B',) * 5]
    return ws

def params(q):
    N = q ** 4; k = q * (q - 1); K2 = k * (k - q + 1); delta = N - 1 - k - K2
    m = [N - 1, -k, N * k - k**2, N * k * (q - 2) - k**3, N * K2 + (q - 2)**2 * N * k + k**2 * N - k**4]
    return N, k, K2, delta, m

def polys(q, lam):
    N, k, K2, delta, m = params(q)
    a2 = lam**2 - (q - 2) * lam - k
    b = -1 - lam - a2
    return {'A': lam, 'A2': a2, 'B': b}

def run(q, ngrid=20001):
    N, k, K2, delta, m = params(q)
    t = np.linspace(-k / q, k / q, ngrid)          # t = lambda / q
    lam = t * q
    P = polys(q, lam)
    ok = (np.abs(P['A2']) <= K2) & (np.abs(P['B']) <= delta)
    t = t[ok]; lam = lam[ok]; P = {x: y[ok] for x, y in P.items()}
    deg = {'A': 1, 'A2': 2, 'B': 2}; top = {'A': k, 'A2': K2, 'B': delta}
    Aeq = [t**j for j in range(5)]; beq = [m[j] / (N * q**j) for j in range(5)]
    Aub = []; bub = []
    W = words_list()
    for wd in W:
        D = sum(deg[x] for x in wd)
        row = np.ones_like(t); tp = 1.0
        for x in wd:
            row = row * P[x] / q**deg[x]; tp *= top[x] / q**deg[x]
        Aub.append(-row); bub.append(tp / N)
    res = linprog(np.zeros(t.size), A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq),
                  b_eq=np.array(beq), bounds=(0, None), method='highs')
    out = dict(q=q, lp_status=res.status, grid=int(t.size))
    if res.status != 0:
        return out
    supp = np.nonzero(res.x > 1e-12 * res.x.max())[0]
    # exact re-weighting on the support: least-norm solution of the moment system, then check
    pts = [mp.mpf(q) * mp.mpf(float(t[i])) for i in supp]
    Mx = mp.matrix([[p**j for p in pts] for j in range(5)])
    rhs = mp.matrix([mp.mpf(x) for x in m])
    # solve with LP weights as starting point: correct by minimal-norm adjustment
    w0 = mp.matrix([mp.mpf(float(res.x[i])) * N for i in supp])
    r = rhs - Mx * w0
    G = Mx * Mx.T
    w = w0 + Mx.T * mp.lu_solve(G, r)
    eqerr = max(abs(x) for x in (Mx * w - rhs))
    minw = min(w)
    # inequality check
    topm = {'A': mp.mpf(k), 'A2': mp.mpf(K2), 'B': mp.mpf(delta)}
    def pv(x, l):
        a2 = l**2 - (q - 2) * l - k
        return {'A': l, 'A2': a2, 'B': -1 - l - a2}[x]
    worst = mp.inf; worst_w = None
    for wd in W:
        val = mp.mpf(1)
        for x in wd: val *= topm[x]
        for wi, l in zip(w, pts):
            pr = mp.mpf(1)
            for x in wd: pr *= pv(x, l)
            val += wi * pr
        scale = mp.mpf(1)
        for x in wd: scale *= topm[x]
        rel = val / scale
        if rel < worst: worst, worst_w = rel, wd
    supp_ok = all(abs(pv('A2', l)) <= K2 and abs(pv('B', l)) <= delta and abs(l) <= k for l in pts)
    th = [(q - 1) * (1 + 5**.5) / 2 - 1, -(q - 1) * 2 / (1 + 5**.5) - 1]
    out.update(support=[round(float(p), 3) for p in pts], weights_over_N=[float(x / N) for x in w],
               min_weight=float(minw), moment_err=float(eqerr), worst_word=worst_w, worst_rel_trace=float(worst),
               support_ok=supp_ok, certified=(minw >= 0 and eqerr < mp.mpf(10)**-30 and worst >= 0 and supp_ok),
               theta=[round(x, 3) for x in th])
    return out

if __name__ == '__main__':
    qs = [int(x) for x in sys.argv[1:]] or [3, 4, 5, 7, 8, 9, 11, 13, 17, 23, 31, 47, 64, 101, 127, 199, 401, 1009]
    for q in qs:
        print(run(q)); sys.stdout.flush()

def certify_scaled(q, ratios):
    """Exact check of a 5-atom witness with atoms lambda_i = ratios_i * q (weights solved exactly)."""
    N, k, K2, delta, m = params(q)
    pts = [mp.mpf(r) * q for r in ratios]
    Mx = mp.matrix([[p**j for p in pts] for j in range(5)])
    w = mp.lu_solve(Mx, mp.matrix([mp.mpf(x) for x in m]))
    topm = {'A': mp.mpf(k), 'A2': mp.mpf(K2), 'B': mp.mpf(delta)}
    def pv(x, l):
        a2 = l**2 - (q - 2) * l - k
        return {'A': l, 'A2': a2, 'B': -1 - l - a2}[x]
    worst = mp.inf; worst_w = None
    for wd in words_list():
        val = mp.mpf(1); scale = mp.mpf(1)
        for x in wd: val *= topm[x]; scale *= topm[x]
        for wi, l in zip(w, pts):
            pr = mp.mpf(1)
            for x in wd: pr *= pv(x, l)
            val += wi * pr
        if val / scale < worst: worst, worst_w = val / scale, wd
    supp_ok = all(abs(pv('A2', l)) <= K2 and abs(pv('B', l)) <= delta and abs(l) <= k for l in pts)
    return dict(q=q, weights_over_N=[float(x / N) for x in w], min_weight=float(min(w)),
                worst_word=worst_w, worst_rel=float(worst), support_ok=supp_ok,
                certified=bool(min(w) >= 0 and worst >= 0 and supp_ok))

def certify_sqrt_scaled(q, offs, mid):
    """Witness with atoms theta_- + o_1 sqrt q, theta_- + o_2 sqrt q, mid*sqrt q, theta_+ + o_3 sqrt q,
    theta_+ + o_4 sqrt q (theta_pm = pentagon SRG eigenvalues); weights solved exactly from moments 0..4."""
    phi = (1 + mp.sqrt(5)) / 2
    thp = (q - 1) * phi - 1; thm = -(q - 1) / phi - 1
    s = mp.sqrt(q)
    lam = [thm + offs[0] * s, thm + offs[1] * s, mid * s, thp + offs[2] * s, thp + offs[3] * s]
    return certify_points(q, lam)

def certify_points(q, pts):
    N, k, K2, delta, m = params(q)
    pts = [mp.mpf(p) for p in pts]
    Mx = mp.matrix([[p**j for p in pts] for j in range(5)])
    w = mp.lu_solve(Mx, mp.matrix([mp.mpf(x) for x in m]))
    topm = {'A': mp.mpf(k), 'A2': mp.mpf(K2), 'B': mp.mpf(delta)}
    def pv(x, l):
        a2 = l**2 - (q - 2) * l - k
        return {'A': l, 'A2': a2, 'B': -1 - l - a2}[x]
    worst = mp.inf; worst_w = None
    for wd in words_list():
        val = mp.mpf(1); scale = mp.mpf(1)
        for x in wd: val *= topm[x]; scale *= topm[x]
        for wi, l in zip(w, pts):
            pr = mp.mpf(1)
            for x in wd: pr *= pv(x, l)
            val += wi * pr
        if val / scale < worst: worst, worst_w = val / scale, wd
    supp_ok = all(abs(pv('A2', l)) <= K2 and abs(pv('B', l)) <= delta and abs(l) <= k for l in pts)
    return dict(q=q, atoms=[float(p) for p in pts], weights_over_N=[float(x / N) for x in w],
                min_weight=float(min(w)), worst_word=worst_w, worst_rel=float(worst), support_ok=supp_ok,
                certified=bool(min(w) >= 0 and worst >= 0 and supp_ok))
