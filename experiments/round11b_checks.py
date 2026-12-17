# Round 11b, part 3: brute-force checks.
#  C1 tau formula on points; homogeneity of the representatives (all q^3 translations); random control.
#  C2 all base-point local graphs coincide with G_O under the canonical identification (s,u,m)
#     (Wenger base points (x0,y0,0,w0), all q^3 of them, plus random lifts z0); random-alpha control.
#  C3 the explicit description of G_O for every homogeneous alpha (Lemma 3 of the note):
#     four-time edges <-> (s,s',u,u',w), u != u', w not in {0,u,u'}, with
#        m - s = w u'(s-s')/((u-u')(w-u)),  m' - s' = w u (s-s')/((u-u')(w-u')),
#     kept iff  u'[f;s,m] - u[f;s',m'] - (u'-u)[f;s,s'] = u u' (kQ (s u - s' u') - mu (u - u'));
#     two-time edges (same u, same k = m - s) kept iff [f;s,s+k] - [f;s',s'+k] = kQ u^2 (s - s').
#     Compared edge-by-edge with the graph built from the definition in K^4.
#  C4 exact alpha(G_O) (MILP) for the normal forms with affine f:  0, e, b^2 - a e,  and the structure
#     claims  G_O = Gbar,  (q-1)^2 K_q,  (q-1)^2 K_{q-2} + 2(q-1)^2 K_1.
#  C5 4D quadrilateral counts: Q(F_alpha) by counting pairs of 2-paths between non-collinear points
#     (sparse A^2 over all q^4 points; independent of the local-graph code) versus q^4 e(G_O)/4.
# Usage: python round11b_checks.py C1|C2|C3|C4|C5 q1,q2,...
import sys
import time
import numpy as np
from multiprocessing import Pool
from round11b_common import (GF, tau_points_check, alpha_table, homogeneity_profile, local_graph_fast,
                             edge_keyset, mis)


def reps(F, seed=0):
    q = F.q
    rng = np.random.default_rng(seed + q)
    sq = [F.pw(a, 2) for a in range(q)]
    fr = rng.integers(0, q, q)
    return {
        "0": alpha_table(F),
        "e": alpha_table(F, mu=1),
        "Q=b^2-ae": alpha_table(F, kQ=1),
        "a^2 (v5)": alpha_table(F, f=sq),
        "e+a^2": alpha_table(F, f=sq, mu=1),
        "Q+a^2": alpha_table(F, f=sq, kQ=1),
        "III rand f": alpha_table(F, f=fr),
        "II rand f": alpha_table(F, f=fr, mu=1),
        "I rand f": alpha_table(F, f=fr, kQ=1),
        "Q+3e+rand f+2b": alpha_table(F, f=fr, kQ=1, mu=3 % q, nu=2),
    }


def C1(q):
    F = GF(q)
    print(f"q={q}: tau formula vs T(x,y,w) on points: {tau_points_check(F, 30)} mismatches")
    for name, T in reps(F).items():
        g, d = homogeneity_profile(F, T)
        print(f"   {name:16s}: {g}/{q ** 3} translations good")
    rng = np.random.default_rng(q)
    for i in range(2):
        g, d = homogeneity_profile(F, rng.integers(0, q, (q, q, q)))
        print(f"   random alpha #{i}: {g}/{q ** 3} good; mean distance of alpha o tau - alpha to span{{1,a,b}}: {d.mean():.3f}")


def _c2job(args):
    q, name, X0, ref = args
    F = GF(q)
    T = reps(F)[name] if name != "random" else np.random.default_rng(99 + q).integers(0, q, (q, q, q))
    k, E = local_graph_fast(F, T, X0)
    return edge_keyset(k, E) == ref


def C2(q, names):
    F = GF(q)
    rng = np.random.default_rng(5)
    for name in names:
        T = reps(F)[name] if name != "random" else np.random.default_rng(99 + q).integers(0, q, (q, q, q))
        k, E = local_graph_fast(F, T)
        ref = edge_keyset(k, E)
        pts = [(x0, y0, 0, w0) for x0 in range(q) for y0 in range(q) for w0 in range(q)]
        pts += [tuple(int(t) for t in rng.integers(0, q, 4)) for _ in range(20)]
        t0 = time.time()
        with Pool(80) as P:
            res = P.map(_c2job, [(q, name, X0, ref) for X0 in pts])
        print(f"q={q} {name:16s}: G_X0 == G_O (same edge set in (s,u,m) coordinates) at {sum(res)}/{len(res)} "
              f"base points (all q^3 Wenger points + 20 random lifts) [{time.time() - t0:.0f}s]", flush=True)


def predicted_edges(F, f, kQ, mu):
    """edge set of G_O from the closed-form description (C3)."""
    q, A, M, neg, inv, S = F.q, F.A, F.M, F.neg, F.inv, F.S
    f = np.asarray(f)

    def dd(x, y):  # divided difference [f;x,y], x != y
        return M[S[f[x], f[y]], inv[S[x, y]]]
    s, s2, u, u2, w = np.meshgrid(*([np.arange(q)] * 5), indexing="ij")
    ok = (s != s2) & (u != 0) & (u2 != 0) & (u != u2) & (w != 0) & (w != u) & (w != u2)
    s, s2, u, u2, w = s[ok], s2[ok], u[ok], u2[ok], w[ok]
    ds, du = S[s, s2], S[u, u2]
    k = M[M[M[w, u2], ds], inv[M[du, S[w, u]]]]
    k2 = M[M[M[w, u], ds], inv[M[du, S[w, u2]]]]
    m, m2 = A[s, k], A[s2, k2]
    lhs = S[S[M[u2, dd(s, m)], M[u, dd(s2, m2)]], M[S[u2, u], dd(s, s2)]]
    rhs = M[M[u, u2], S[M[kQ, S[M[s, u], M[s2, u2]]], M[mu, du]]]
    keep = lhs == rhs
    q1 = q
    c1 = (s * q1 + u) * q1 + m
    c2 = (s2 * q1 + u2) * q1 + m2
    four = set(zip(np.minimum(c1, c2)[keep].tolist(), np.maximum(c1, c2)[keep].tolist()))
    allfour = set(zip(np.minimum(c1, c2).tolist(), np.maximum(c1, c2).tolist()))
    # two-time
    s, s2, u, k = np.meshgrid(*([np.arange(q)] * 4), indexing="ij")
    ok = (s != s2) & (u != 0) & (k != 0)
    s, s2, u, k = s[ok], s2[ok], u[ok], k[ok]
    lhs = S[dd(s, A[s, k]), dd(s2, A[s2, k])]
    rhs = M[M[kQ, M[u, u]], S[s, s2]]
    keep = lhs == rhs
    c1 = (s * q1 + u) * q1 + A[s, k]
    c2 = (s2 * q1 + u) * q1 + A[s2, k]
    two = set(zip(np.minimum(c1, c2)[keep].tolist(), np.maximum(c1, c2)[keep].tolist()))
    return four | two, four, two, len(allfour)


def C3(q):
    F = GF(q)
    rng = np.random.default_rng(31 + q)
    bad = 0
    for trial in range(6):
        f = rng.integers(0, q, q)
        kQ, mu, nu = (int(t) for t in rng.integers(0, q, 3))
        if trial == 0:
            kQ = mu = 0
        T = alpha_table(F, f=f, kQ=kQ, mu=mu, nu=nu)
        k, E = local_graph_fast(F, T)
        real = edge_keyset(k, E)
        pred, four, two, nall = predicted_edges(F, f, kQ, mu)
        bad += (pred != real)
        print(f"   q={q} trial {trial} (kQ={kQ}, mu={mu}, nu={nu}, random f): definition {len(real)} edges, "
              f"closed form {len(pred)} ({len(four)} four-time, {len(two)} two-time), equal: {pred == real}; "
              f"Wenger four-time edges parametrised: {nall} = q(q-1)^2(q-2)(q-3)/2 = {q * (q - 1) ** 2 * (q - 2) * (q - 3) // 2}",
              flush=True)
    return bad


def C4(q):
    F = GF(q)
    import networkx as nx
    for name, T in [("0", alpha_table(F)), ("e", alpha_table(F, mu=1)), ("Q=b^2-ae", alpha_table(F, kQ=1))]:
        k, E = local_graph_fast(F, T)
        G = nx.Graph()
        G.add_nodes_from(range(len(k)))
        G.add_edges_from(map(tuple, E.tolist()))
        comps = [len(c) for c in nx.connected_components(G)]
        cliq = all(G.subgraph(c).number_of_edges() == len(c) * (len(c) - 1) // 2 for c in nx.connected_components(G))
        hist = {}
        for c in comps:
            hist[c] = hist.get(c, 0) + 1
        if name == "0":
            # certificate instead of MILP: the (u, k=m-s) classes are cliques of G_O partitioning V
            # (upper bound), and a star class {s = s0} is independent (lower bound)
            Es = set(map(tuple, E.tolist()))
            cls_ = {}
            for i, (s_, u_, m_) in enumerate(k.tolist()):
                cls_.setdefault((u_, int(F.S[m_, s_])), []).append(i)
            cover = all(all((min(i, j), max(i, j)) in Es for i in C for j in C if i < j) for C in cls_.values())
            star = all(k[i, 0] != k[j, 0] for i, j in E)
            v = (len(cls_) if (cover and star) else None, cover and star)
            print(f"q={q} alpha=0: e(G_O)={len(E)} (= |E(Gbar)| = q(q-1)^2(q^2-4q+5)/2 = {q * (q - 1) ** 2 * (q * q - 4 * q + 5) // 2}); "
                  f"star classes independent: {star}; alpha(G_O) = {v} vs (q-1)^2 = {(q - 1) ** 2}", flush=True)
        else:
            print(f"q={q} alpha={name}: components {dict(sorted(hist.items()))}, all components cliques: {cliq}, "
                  f"alpha(G_O) = #components = {len(comps)} = {len(comps) / (q - 1) ** 2:.3f}(q-1)^2", flush=True)


def C5(q):
    import scipy.sparse as sp
    F = GF(q)
    A, M = F.A, F.M
    n = q ** 4
    for name, T in reps(F).items():
        if name in ("Q+3e+rand f+2b",):
            continue
        t0 = time.time()
        a, b, e, d = np.meshgrid(*([np.arange(q)] * 4), indexing="ij")
        a, b, e, d = a.ravel(), b.ravel(), e.ravel(), d.ravel()
        c = T[a, b, e]
        xs = np.arange(q)
        P = ((xs[None] * q + A[M[a[:, None], xs[None]], b[:, None]]) * q + A[M[c[:, None], xs[None]], d[:, None]]) * q \
            + A[M[b[:, None], xs[None]], e[:, None]]
        I = np.repeat(P, q, 1).ravel()
        J = np.tile(P, (1, q)).ravel()
        keep = I != J
        Adj = sp.csr_matrix((np.ones(keep.sum(), dtype=np.int32), (I[keep], J[keep])), shape=(n, n))
        Adj.sum_duplicates()
        maxmult = Adj.data.max()  # >1 would mean two lines share two points
        Adj.data[:] = 1
        W = (Adj @ Adj).tocsr()
        W.setdiag(0)
        W.eliminate_zeros()
        # drop collinear pairs
        Wc = W - W.multiply(Adj)
        Wc.eliminate_zeros()
        vals = Wc.data.astype(np.int64)
        twoQ = int((vals * (vals - 1) // 2).sum()) // 2  # unordered pairs
        Q = twoQ // 2
        k, E = local_graph_fast(F, T)
        pred = q ** 4 * len(E) / 4
        # triangle check: a collinear pair (X,Z) with a 2-path through a point off their line
        Wl = W.multiply(Adj)
        tri = int((Wl.data != (q - 2)).sum())
        print(f"q={q} {name:12s}: 4D count Q(F_alpha) = {Q}; q^4 e(G_O)/4 = {pred:.0f}; equal: {Q == pred}; "
              f"max line-pair multiplicity {maxmult} (1 = linear space); collinear pairs with extra 2-paths "
              f"(triangles): {tri} [{time.time() - t0:.0f}s]", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    qs = [int(t) for t in sys.argv[2].split(",")]
    print(f"=== round11b_checks.py {mode} {sys.argv[2]} ===", flush=True)
    for q in qs:
        if mode == "C1":
            C1(q)
        elif mode == "C2":
            C2(q, sys.argv[3].split(";") if len(sys.argv) > 3 else
               ["Q=b^2-ae", "e+a^2", "Q+a^2", "I rand f", "II rand f", "Q+3e+rand f+2b", "random"])
        elif mode == "C3":
            print(f"q={q}: mismatching trials {C3(q)}")
        elif mode == "C4":
            C4(q)
        elif mode == "C5":
            C5(q)
