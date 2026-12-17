"""N6: P1 base graph T_1 -- off-diagonal 2-walk and 3-walk counts (sanity check of (B-DN) and fibre sizes)."""
import sys
import numpy as np, scipy.sparse as sps
from lg import poly
from p1_blocks import rep_edges
for p in [int(a) for a in sys.argv[1].split(',')]:
    n = next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1); h = pow(2, p - 2, p)
    X, Y, L = rep_edges(poly({(0,2,0):1, (1,0,1):-1, (2,0,0): n*h % p}), p)
    nb = p*(p-1)
    T = sps.csr_matrix((np.ones(len(X)), (X, Y)), shape=(nb, nb)).toarray()
    T2 = T @ T; T3 = T2 @ T
    off = ~np.eye(nb, dtype=bool)
    print(f"q={p}: base deg avg {T.sum(1).mean():.2f}; max offdiag 2-walks={T2[off].max():.0f}; "
          f"max offdiag 3-walks={T3[off].max():.0f} (q={p}); mean 3-walks={T3[off].mean():.3f}; "
          f"#pairs with 3-walks > 2q: {int((T3[off] > 2*p).sum())}; tr(T1^6)/q^6={np.sum(T3*T3.T)/p**6:.3f}", flush=True)
