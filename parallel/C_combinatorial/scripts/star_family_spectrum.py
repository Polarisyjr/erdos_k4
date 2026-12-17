# Star-curve family (coordinator's step (ii)): star of the Wenger point (x0,y0,w0) is the affine line
# {(s, y0 - s x0, w0 - (y0 - s x0) x0)} in parameter space K^3, direction v(x0)=(1,-x0,x0^2).
# Check: (1) every parameter tau lies on exactly q star lines, one per direction;
#        (2) singular values of the tau-vs-star-line incidence matrix (= Wenger incidence graph).
import sys
import numpy as np
for q in [5, 7]:
    idx = lambda a, b, e: (a * q + b) * q + e
    N = np.zeros((q ** 3, q ** 3))
    for x0 in range(q):
        for y0 in range(q):
            for w0 in range(q):
                row = (x0 * q + y0) * q + w0
                for s in range(q):
                    b = (y0 - s * x0) % q; e = (w0 - b * x0) % q
                    N[row, idx(s, b, e)] = 1
    print(f"q={q}: column sums {set(N.sum(0).astype(int))}, row sums {set(N.sum(1).astype(int))}")
    sv = np.linalg.svd(N, compute_uv=False)
    vals, cnt = np.unique(np.round(sv ** 2, 6), return_counts=True)
    print("   squared singular values (multiplicity):", dict(zip(vals.tolist(), cnt.tolist())), " q, 2q =", q, 2 * q)
