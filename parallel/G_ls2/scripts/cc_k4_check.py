# K^4 check of a clique-level CC configuration: U = all vertices (u,r,s) of chosen cliques,
# lambda = 2s/u + tau(x,R); report conflicts (independent far-point build) and fold-point agreement.
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prime_tools import far_point_pairs, fold_agreements, inv_table
q, fn = int(sys.argv[1]), sys.argv[2]
tau = np.load(fn); inv = inv_table(q)
cl = [(x, R) for x in range(1, q) for R in range(1, q)]
b0 = np.array([s * s % q for s in range(q)]); lam = np.zeros((q, q, q), dtype=np.int64); U = []
for i, (x, R) in enumerate(cl):
    if tau[i] < 0: continue
    u = inv[x]; r = inv[u * R % q]
    for s in range(q):
        lam[u, r, s] = (2 * s * x + tau[i]) % q; U.append((u, r, s))
fa = fold_agreements(q, b0, lam, U)
ratios = [a / (m + 1) for a, m in fa.values()]
print(f"q={q} {os.path.basename(fn)}: |U|/|V|={len(U)/(q*(q-1)**2):.3f}, K4 conflicts={len(far_point_pairs(q,b0,lam,U))}, "
      f"fold points={len(fa)}, max A_P={max(a for a,m in fa.values())}, mean |M_P|={np.mean([m for a,m in fa.values()]):.1f}, mean A_P/(|M_P|+1)={np.mean(ratios):.3f}")
