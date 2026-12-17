"""Referee E: (i) K^4-built local graphs vs the paper's edge rule (s'=s+delta, R=0), at the origin
and at random base points (tests the base-change formulas of §4 as well);
(ii) walk statistics relevant to the endpoint-counting lemma.
usage: python e2_walks.py q [nbase]"""
import sys, random, time
import numpy as np
from gf import GF
from local_k4 import Poly, build_local, local_poly, local_coeffs, formula_edges, Psi

def families(K):
    q = K.q
    one = 1
    fam = {}
    P = lambda d: Poly(K, d)
    neg1 = K.neg[1]
    if q % 2:
        # c with 2c nonsquare
        c = next(c for c in range(1, q) if K.m(K.a(1, 1), c) not in K.squares)
        fam['P1 b^2-ae+ca^2'] = P({(0, 2, 0): 1, (1, 0, 1): neg1, (2, 0, 0): c})
        fam['-ab'] = P({(1, 1, 0): neg1})
    else:
        fam['P1 b^2+ae+a^2'] = P({(0, 2, 0): 1, (1, 0, 1): 1, (2, 0, 0): 1})
        fam['caseII a^2+ab+e^2'] = P({(2, 0, 0): 1, (1, 1, 0): 1, (0, 0, 2): 1})
        fam['ab'] = P({(1, 1, 0): 1})
    fam['a^2+e'] = P({(2, 0, 0): 1, (0, 0, 1): 1})
    fam['a^2'] = P({(2, 0, 0): 1})
    fam['alphaQ b^2-ae'] = P({(0, 2, 0): 1, (1, 0, 1): neg1})
    rng = random.Random(1000 + q)
    for k in range(2):
        mons = [(2, 0, 0), (1, 1, 0), (0, 2, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2), (0, 0, 1), (1, 0, 0), (0, 1, 0), (0, 0, 0)]
        fam[f'rand{k}'] = P({mm: rng.randrange(q) for mm in mons})
    return fam

def classify(K, c, x0):
    if c['A'] == 0: return 'A_loc=0 (exceptional time)'
    if c['D'] or c['H']: return 'Case I'
    if K.p == 2 and c['E'] == 0 and c['B'] and c['F']: return 'Case II'
    return 'degenerate (D=H=0, other)'

def walk_stats(T, j, q):
    n = T.shape[0]
    Tj = np.linalg.matrix_power(T, j)
    off = ~np.eye(n, dtype=bool)
    vals = Tj[off].astype(float)
    mean = vals.mean()
    out = dict(n=n, dbar=T.sum(1).mean(), dmin=T.sum(1).min(), dmax=T.sum(1).max(),
               mean_over_q=mean / q**(j - 3), rel_std=vals.std() / mean if mean else float('nan'),
               frac_zero=(vals == 0).mean(), max_over_mean=vals.max() / mean if mean else float('nan'),
               second_moment=(vals**2).mean() / mean**2 if mean else float('nan'),
               heavy_mass=vals[vals > 2 * mean].sum() / vals.sum() if mean else float('nan'))
    return out

def main():
    q = int(sys.argv[1]); nbase = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    K = GF(q)
    rng = random.Random(7 * q)
    j = 4 if q % 2 else 5
    print(f'==== q={q}  walk length j={j} ====', flush=True)
    for name, al in families(K).items():
        bases = [(0, 0, 0, 0)] + [tuple(rng.randrange(q) for _ in range(4)) for _ in range(nbase - 1)]
        # force one base point at time 1 as well (time 0 is exceptional for -ab)
        bases.append((1, rng.randrange(q), rng.randrange(q), rng.randrange(q)))
        for X in bases:
            t0 = time.time()
            verts, idx, edges, badq = build_local(al, X)
            loc = local_poly(al, X[0], X[1], X[3])
            c = local_coeffs(loc)
            four = {(i, jj) for (i, jj, two) in edges if not two}
            two = sum(1 for e in edges if e[2])
            fe = formula_edges(K, c, verts, idx)
            cls = classify(K, c, X[0])
            # lemma graph: vertices with Psi(u) != 0, four-time edges only
            keep = [i for i, (u, r, s) in enumerate(verts) if Psi(K, c, u) != 0]
            pos = {i: k for k, i in enumerate(keep)}
            T = np.zeros((len(keep), len(keep)), dtype=np.float64)
            for (i, jj) in four:
                if i in pos and jj in pos:
                    T[pos[i], pos[jj]] = T[pos[jj], pos[i]] = 1
            st = walk_stats(T, j, q) if len(keep) and T.any() else None
            print(f'[{name}] X={X} {cls} loc={ {k: int(v) for k, v in c.items()} }', flush=True)
            print(f'   K4: two-time edges={two} four-time={len(four)} degenerate-quads={badq} | formula==K4 four-time: {fe == four} (sym diff {len(fe ^ four)})')
            if st:
                print('   walks: ' + ' '.join(f'{k}={v:.3g}' if isinstance(v, float) else f'{k}={v}' for k, v in st.items()) + f'  [{time.time()-t0:.1f}s]', flush=True)
            else:
                print(f'   lemma graph empty (n={len(keep)})', flush=True)

if __name__ == '__main__':
    main()
