"""Round 12 checks: (1) hyperplane second-moment identity
     sum_H M_H^2 = M(q^2+q+1) + q (P2 + Pi) + M(M-1),   Pi = sum_a m_a(m_a-1)  (ordered parallel pairs)
   (2) line-side identity sum_{A!=B} s(A,B) = sum_L g_L^2 - sum_X d_X (d_X-1)^2 (U = all points),
       and sum C(s,2) = 2 sum_triangles sum_{vertices}(d_X-2)  (C4-free families).
   Prime q only (hyperplanes enumerated with integer arithmetic mod q)."""
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import round12_structure as S
import redteam_falsification_probe as rt

def coords(idx, q):
    w = idx % q; z = (idx // q) % q; y = (idx // q**2) % q; x = idx // q**3
    return np.stack([x, y, z, w], axis=-1)

def check(name, q, lines):
    lines = np.asarray(lines, dtype=np.int64); M = len(lines); N = q**4
    deg = np.bincount(lines.ravel(), minlength=N); P2 = int((deg * (deg - 1)).sum())
    C = coords(lines, q)                       # M x q x 4
    dirs = (C[:, 1, :] - C[:, 0, :]) % q
    # normalise direction projectively: first nonzero coord = 1
    nd = []
    for v in dirs:
        i = np.nonzero(v)[0][0]; inv = pow(int(v[i]), q - 2, q); nd.append(tuple((v * inv) % q))
    from collections import Counter
    m = Counter(nd); Pi = sum(c * (c - 1) for c in m.values())
    # hyperplanes: normals n (projective), offsets c
    normals = []
    for v in itertools.product(range(q), repeat=4):
        v = np.array(v)
        if not v.any(): continue
        i = np.nonzero(v)[0][0]
        if v[i] == 1: normals.append(v)
    MH = []
    for n in normals:
        vals = (C @ n) % q                      # M x q
        const = (vals == vals[:, :1]).all(axis=1)
        cnt = np.bincount(vals[const, 0], minlength=q)
        MH.extend(cnt.tolist())
    MH = np.array(MH)
    lhs = int((MH**2).sum()); rhs = M * (q * q + q + 1) + q * (P2 + Pi) + M * (M - 1)
    h = len(MH); mu = M * (q * q + q + 1) / h
    print(f"{name}: q={q} M={M} #H={h} sum M_H={MH.sum()} (=M(q^2+q+1)={M*(q*q+q+1)}) "
          f"sumM_H^2={lhs} formula={rhs} ok={lhs==rhs} meanM_H/q^2={mu/q**2:.4f} maxM_H/q^2={MH.max()/q**2:.4f} "
          f"sd(M_H)/q^2={MH.std()/q**2:.4f} Pi={Pi} P2={P2}")
    # line side
    g = np.array([int((deg[l] - 1).sum()) for l in lines])
    # s(A,B): count middle lines L meeting A,B at distinct points: brute force via point->lines
    order = np.argsort(lines.ravel(), kind='stable'); line_of = (np.arange(M * q) // q)[order]
    pts_sorted = lines.ravel()[order]; starts = np.searchsorted(pts_sorted, np.arange(N + 1))
    from collections import defaultdict
    s = defaultdict(int)
    for L in range(M):
        nb = []
        for X in lines[L]:
            for A in line_of[starts[X]:starts[X + 1]]:
                if A != L: nb.append((A, X))
        for (A, X) in nb:
            for (B, Y) in nb:
                if X != Y: s[(A, B)] += 1
    tot = sum(s.values()); form = int((g**2).sum() - (deg * (deg - 1)**2).sum())
    sc2 = sum(v * (v - 1) // 2 for v in s.values())
    pairs_reached = len(s)
    print(f"   line side: sum s={tot} formula={form} ok={tot==form}; sum C(s,2)={sc2}; "
          f"frac of ordered line pairs with s>=1: {pairs_reached/(M*(M-1)):.4f}")

if __name__ == '__main__':
    fams = {n: (q, L) for (n, q, L, ef) in S.families()}
    for nm in ['q3_96', 'q5_425', 'q5_v5host', 'q7_1470']:
        q, L = fams[nm]
        check(nm, q, L)
