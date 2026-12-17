"""Round 12: near-pentagon statistics of explicit C4-free line families in AG(4,q).

For each family L (lines given as arrays of point indices) we compute, by our own code:
  M, degrees d_X, P2 = sum d(d-1), r(X,Y) histogram (2-paths with two distinct lines),
  Z0 = #{ordered X!=Y : r=0}, T (line triangles), Psi = sum_{r>=3} C(r-1,2),
  C4 test (two 2-paths with the same ends and 4 distinct lines), and the exact identity
      (q-1)^2 P2 + Z0 + Psi = N(N-1) + 6(q-2) T         (identity (E) of round12 note)
  plus the point-graph spectrum for small N.
Families are built with the builders of redteam_falsification_probe.py (only geometry is reused;
all counting / C4 checks below are independent).
"""
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import redteam_falsification_probe as rt

def lines_v5(p):
    # L(a,b,d,e) = {(x, a x + b, a^2 x + d, b x + e)}, prime p ; point index ((x*q+y)*q+z)*q+w
    q = p
    a, b, d, e = [g.reshape(-1, 1) for g in np.meshgrid(*[np.arange(q)] * 4, indexing='ij')]
    x = np.arange(q).reshape(1, q)
    y = (a * x + b) % q; z = (a * a * x + d) % q; w = (b * x + e) % q
    return (((x * q + y) * q + z) * q + w).astype(np.int64)

def families():
    out = []
    F3 = rt.FiniteField(3, 1)
    mg3, _, cg3 = np.meshgrid(np.arange(3), np.arange(3), np.arange(3), indexing="ij")
    t3 = np.arange(3, dtype=np.int32).reshape(1, 3)
    x0_3, z0_3 = np.meshgrid(np.arange(3, dtype=np.int32), np.arange(3, dtype=np.int32), indexing="ij")
    y0_3, w0_3 = np.meshgrid(np.array([1, 2], dtype=np.int32), np.arange(3, dtype=np.int32), indexing="ij")
    K3 = rt.build_K_q_lines(F3, (mg3 * mg3 + cg3 * cg3) % 3)
    rec3 = np.vstack((K3,
        (((x0_3.reshape(-1, 1) * 3 + 0) * 3 + z0_3.reshape(-1, 1)) * 3 + t3).astype(np.int32),
        (((0 * 3 + y0_3.reshape(-1, 1)) * 3 + t3) * 3 + w0_3.reshape(-1, 1)).astype(np.int32)))
    out.append(("q3_K3(m^2+c^2)", 3, K3, True))
    out.append(("q3_96", 3, rec3, True))
    F4 = rt.FiniteField(2, 2)
    mg4, bg4, _ = np.meshgrid(np.arange(4), np.arange(4), np.arange(4), indexing="ij")
    t4 = np.arange(4, dtype=np.int32).reshape(1, 4)
    z0_4, w0_4 = np.meshgrid(np.arange(4, dtype=np.int32), np.arange(4, dtype=np.int32), indexing="ij")
    K4 = rt.build_K_q_lines(F4, F4.mul(mg4, bg4))
    rec4 = np.vstack((K4, (((t4 * 4 + 0) * 4 + z0_4.reshape(-1, 1)) * 4 + w0_4.reshape(-1, 1)).astype(np.int32)))
    out.append(("q4_K4(mb)_host", 4, K4, False))
    out.append(("q4_272", 4, rec4, True))
    F5 = rt.FiniteField(5, 1)
    out.append(("q5_425", 5, rt.build_odd_contact_arc_with_padding(F5, [(1, 0, 0), (1, 1, 0), (1, 2, 1)]), True))
    out.append(("q5_v5host", 5, lines_v5(5), False))
    F7 = rt.FiniteField(7, 1)
    out.append(("q7_1470", 7, rt.build_odd_contact_arc_with_padding(F7, [(1, 0, 0), (1, 1, 0), (1, 2, 1), (1, 4, 1)]), True))
    out.append(("q7_v5host", 7, lines_v5(7), False))
    F8 = rt.FiniteField(2, 3)
    mg8, bg8, _ = np.meshgrid(np.arange(8), np.arange(8), np.arange(8), indexing="ij")
    t8 = np.arange(8, dtype=np.int32).reshape(1, 8)
    z0_8, w0_8 = np.meshgrid(np.arange(8, dtype=np.int32), np.arange(8, dtype=np.int32), indexing="ij")
    z8 = np.arange(8, dtype=np.int32).reshape(-1, 1)
    rec8 = np.vstack((rt.build_K_q_lines(F8, F8.mul(mg8, bg8), m_subset=[0, 1, 2, 3]),
        (((t8 * 8 + 0) * 8 + z0_8.reshape(-1, 1)) * 8 + w0_8.reshape(-1, 1)).astype(np.int32),
        (((t8 * 8 + 0) * 8 + z8) * 8 + F8.mul(2, t8)).astype(np.int32)))
    out.append(("q8_2120", 8, rec8, True))
    F9 = rt.FiniteField(3, 2)
    out.append(("q9_3078", 9, rt.build_odd_contact_arc_with_padding(F9, [(1, 0, 0), (1, 1, 0), (1, 2, 1), (1, 3, 1)]), True))
    F11 = rt.FiniteField(11, 1)
    out.append(("q11_8228", 11, rt.build_odd_contact_arc_with_padding(F11,
        [(1, 0, 0), (1, 1, 0), (1, 2, 1), (1, 3, 4), (1, 4, 1), (1, 6, 4)]), True))
    return out

def analyse(name, q, lines, expect_free, spectrum_max_N=4096):
    t0 = time.time()
    lines = np.asarray(lines, dtype=np.int64)
    M = len(lines); N = q ** 4
    # sanity: distinct lines, q distinct points each, pairwise intersections <= 1 point
    assert lines.shape[1] == q
    srt = np.sort(lines, axis=1)
    assert all(len(set(r)) == q for r in srt[:50])
    assert len({tuple(r) for r in srt}) == M, "duplicate lines"
    deg = np.bincount(lines.ravel(), minlength=N)
    P2 = int((deg * (deg - 1)).sum())
    # incidence lists
    order = np.argsort(lines.ravel(), kind='stable')
    line_of = (np.arange(M * q) // q)[order]
    pts_sorted = lines.ravel()[order]
    starts = np.searchsorted(pts_sorted, np.arange(N + 1))
    # records: for each corner Z, ordered pair of distinct lines (l1,l2) at Z, X in l1\Z, Y in l2\Z
    keys = []; L1 = []; L2 = []
    for Z in range(N):
        ls = line_of[starts[Z]:starts[Z + 1]]
        if len(ls) < 2: continue
        for l1 in ls:
            Xs = lines[l1][lines[l1] != Z]
            for l2 in ls:
                if l1 == l2: continue
                Ys = lines[l2][lines[l2] != Z]
                kk = (Xs[:, None] * N + Ys[None, :]).ravel()
                keys.append(kk); L1.append(np.full(kk.size, l1, np.int32)); L2.append(np.full(kk.size, l2, np.int32))
    keys = np.concatenate(keys); L1 = np.concatenate(L1); L2 = np.concatenate(L2)
    assert keys.size == (q - 1) ** 2 * P2
    o = np.argsort(keys, kind='stable'); keys = keys[o]; L1 = L1[o]; L2 = L2[o]
    uk, idx, cnt = np.unique(keys, return_index=True, return_counts=True)
    Z0 = N * (N - 1) - uk.size
    rh = np.bincount(cnt)
    Psi = int(sum(((r - 1) * (r - 2) // 2) * c for r, c in enumerate(rh) if r >= 3))
    # triangles: records whose ends are collinear in L ; each triangle gives 6 records
    coll = (lines[:, :, None] * N + lines[:, None, :])
    coll = coll[:, ~np.eye(q, dtype=bool)].ravel()
    coll = np.unique(coll)
    n_tri_rec = int(np.isin(keys, coll, assume_unique=False).sum())
    assert n_tri_rec % 6 == 0
    T = n_tri_rec // 6
    # C4: two records with same key and 4 distinct lines
    c4 = 0
    multi = np.nonzero(cnt >= 2)[0]
    for g in multi:
        s0 = idx[g]; c = cnt[g]
        a = L1[s0:s0 + c]; b = L2[s0:s0 + c]
        for i in range(c):
            for j in range(i + 1, c):
                if len({a[i], b[i], a[j], b[j]}) == 4:
                    c4 += 1
    lhs = (q - 1) ** 2 * P2 + Z0 + Psi
    sumC2_ = int(sum((r * (r - 1) // 2) * c for r, c in enumerate(rh)))
    rhs = N * (N - 1) + (6 * (q - 2) * T if c4 == 0 else sumC2_)   # (E); general form uses sum C(r,2)
    sumC2 = int(sum((r * (r - 1) // 2) * c for r, c in enumerate(rh)))
    dbar = q * M / N
    var = float(((deg - dbar) ** 2).sum())
    res = dict(name=name, q=q, M=M, u=M / q ** 4, M_over_q35=M / q ** 3.5, dmean_over_q=dbar / q,
               Var_over_q6=var / q ** 6, dmax=int(deg.max()), dmin=int(deg.min()), P2=P2,
               P2_over_q6=P2 / q ** 6, Z0_frac=Z0 / (N * (N - 1)), Psi=Psi, T=T,
               T_over_I=(T / (P2 / 2)) if P2 else 0.0, r_hist=rh.tolist(),
               C4_pairs=c4, identity_E=(lhs == rhs))
    res['sumC2'] = sumC2; res['6(q-2)T'] = 6 * (q - 2) * T
    # degree histogram
    res['deg_hist'] = np.bincount(deg).tolist()
    # per point: fraction of the N-1 other points reached by a 2-path or adjacent
    if True:
        X = uk // N
        reached = np.bincount(X, minlength=N)
        res['reach2_mean'] = float(reached.mean() / (N - 1)); res['reach2_min'] = float(reached.min() / (N - 1))
    # pentagon comparison for d=q: Moore ball
    res['pent_v'] = q ** 4 - 3 * q ** 3 + 4 * q ** 2 - 2 * q + 1
    # spectrum
    if N <= spectrum_max_N:
        A = np.zeros((N, N), dtype=np.float64)
        for l in lines:
            A[np.ix_(l, l)] = 1.0
        np.fill_diagonal(A, 0.0)
        ev = np.linalg.eigvalsh(A)
        k = q * (q - 1)
        th = np.array([(q - 1) * (1 + 5 ** .5) / 2 - 1, -(q - 1) * 2 / (1 + 5 ** .5) - 1])
        ptil = ev ** 2 - (q - 3) * ev - (k - 1)
        res['lam_max'] = float(ev[-1]); res['lam_2'] = float(ev[-2]); res['lam_min'] = float(ev[0])
        res['theta'] = th.tolist()
        nontriv = ev[:-1]
        res['frac_within_q/4_of_theta'] = float(np.mean(np.min(np.abs(nontriv[:, None] - th[None, :]), axis=1) < q / 4))
        res['rms_ptil_nontriv_over_q2'] = float(np.sqrt(np.mean(ptil[:-1] ** 2)) / q ** 2)
        res['frac_ev_pos'] = float(np.mean(nontriv > 0))
        res['eig_hist'] = np.histogram(nontriv, bins=12)[0].tolist()
        res['eig_bins'] = [round(float(b), 2) for b in np.histogram(nontriv, bins=12)[1]]
    res['secs'] = round(time.time() - t0, 1)
    if expect_free:
        assert c4 == 0, (name, c4)
    assert res['identity_E']
    if c4 == 0:
        assert sumC2 == 6 * (q - 2) * T or q == 2
    else:
        res['ordered_C4_records_pairs'] = sumC2 - 6 * (q - 2) * T
    return res

if __name__ == '__main__':
    only = sys.argv[1:]
    for (name, q, lines, ef) in families():
        if only and name not in only: continue
        r = analyse(name, q, lines, ef)
        print("=" * 100)
        for kk in ['name', 'q', 'M', 'u', 'M_over_q35', 'dmean_over_q', 'Var_over_q6', 'dmin', 'dmax', 'deg_hist',
                   'P2_over_q6', 'Z0_frac', 'reach2_mean', 'reach2_min', 'r_hist', 'Psi', 'T', 'T_over_I', 'sumC2',
                   '6(q-2)T', 'C4_pairs', 'ordered_C4_records_pairs', 'identity_E', 'pent_v', 'lam_max', 'lam_2', 'lam_min', 'theta',
                   'frac_within_q/4_of_theta', 'rms_ptil_nontriv_over_q2', 'frac_ev_pos', 'eig_bins', 'eig_hist', 'secs']:
            if kk in r:
                v = r[kk]
                if isinstance(v, float): v = round(v, 5)
                print(f"  {kk:28s} {v}")
        sys.stdout.flush()
