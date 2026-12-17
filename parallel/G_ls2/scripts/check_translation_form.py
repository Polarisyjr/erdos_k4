# Cross-check of the translation form (1) against an independent K^4 far-point build and the
# C-report 10a local model, on random labellings (q=7,11) and on Codex's half example.
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prime_tools import far_point_pairs, translation_pairs, fold_agreements, inv_table
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'C_combinatorial', 'scripts'))
from local_model import Local
for q in (7, 11):
    rng = np.random.default_rng(q)
    V = [(u, r, s) for u in range(1, q) for r in range(1, q) for s in range(q)]
    for trial in range(2):
        b0 = rng.integers(0, q, q)
        lam = rng.integers(0, q, (q, q, q))
        U = [v for v in V if rng.random() < 0.5]
        A = far_point_pairs(q, b0, lam, U); B = translation_pairs(q, b0, lam, U)
        # 10a model (C report code): retained edges with the same labels, restricted to U
        L = Local(q); lv = np.zeros(L.nV, dtype=np.int64)
        for (u, r, s) in V: lv[L.vid(u, r, s)] = lam[u, r, s]
        E = L.retained_edges(b0, lv)
        Uid = {L.vid(*v): v for v in U}
        C = set(frozenset([Uid[a], Uid[b]]) for (a, b) in E if a in Uid and b in Uid and Uid[a][2] != Uid[b][2])
        print(f"q={q} random trial {trial}: K4 pairs={len(A)} translation pairs={len(B)} 10a pairs={len(C)} equal={A==B==C}")
    inv = inv_table(q)
    b0 = np.array([s * s % q for s in range(q)])
    lam = np.zeros((q, q, q), dtype=np.int64)
    for (u, r, s) in V: lam[u, r, s] = 2 * s * inv[u] % q
    T = [u for u in range(1, q) if u < q - u]
    U = [v for v in V if v[0] in T]
    fa = fold_agreements(q, b0, lam, U)
    print(f"q={q} Codex half: |U|/|V|={len(U)/len(V):.3f} K4 conflicts={len(far_point_pairs(q,b0,lam,U))} "
          f"translation conflicts={len(translation_pairs(q,b0,lam,U))} mean A_P/(|M_P|+1)={np.mean([a/(m+1) for a,m in fa.values()]):.3f}")
