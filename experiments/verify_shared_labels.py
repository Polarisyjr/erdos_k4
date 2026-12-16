"""Small prime-field checks for conlon_shared_labels.md, sections 3, 4 and 6.

Use a greedy family without even ordinary graph C4. No asymptotic inference.
A deliberately wrong centering is required to fail the exact variance test.
"""
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q):
    rng = np.random.RandomState(450 + q)
    base = np.array(list(product(range(q), repeat=3)), dtype=int)
    points, directions, neighbors = [], [], []
    for idx in rng.permutation(len(base)**2)[:6*q**4]:
        a, b = base[idx // len(base)], base[idx % len(base)]
        line = {(x, *tuple((a*x+b) % q)) for x in range(q)}
        meet = {i for i, prev in enumerate(points) if line & prev}
        if any(len(meet & row) > 1 for row in neighbors):
            continue
        for i in meet:
            neighbors[i].add(len(points))
        neighbors.append(meet)
        directions.append(tuple(a))
        points.append(line)
        if len(points) >= 64:
            break

    m = len(points)
    A = np.array([[int(j in neighbors[i]) for j in range(m)] for i in range(m)])
    co = np.array([[int(i != j and (A[i, j] or directions[i] == directions[j]))
                    for j in range(m)] for i in range(m)])
    normals = np.array([a for a in product(range(q), repeat=4)
                        if next((x for x in a if x), 0) == 1])
    offsets = np.array([min(line) for line in points])
    slopes = np.array([(1, *a) for a in directions])
    vals = normals @ offsets.T % q
    admissible = normals @ slopes.T % q == 0
    mask = np.vstack([(vals == b) & admissible for b in range(q)])
    N, Q = len(mask), q*q + q + 1
    p, rho = Q/N, (q+1)/Q
    assert N == q*(q+1)*(q*q+1)
    assert np.array_equal(mask.astype(int).T @ mask.astype(int),
                          np.ones((m, m)) + q*co + (Q-1)*np.eye(m))

    def variances(scale):
        f = sample_vector
        lhs = np.sum((mask @ f - p*sum(f))**2)
        rhs = (Q-1)*(f @ f) + q*(f @ co @ f) + (1-Q*Q/N)*sum(f)**2
        assert abs(lhs-rhs) < 1e-7
        for i in range(m):
            n = sorted(neighbors[i])
            if not n:
                continue
            # Two incident neighbors span the same plane with line i iff
            # their lists of containing hyperplanes through i coincide.
            P = mask[mask[:, i]][:, n].astype(int)
            gram = P.T @ P
            assert set(gram.flat) <= {1, q+1}
            w2 = f[n] @ (gram == q+1) @ f[n]
            total = sum(f[n])
            a = np.sum((P @ f[n] - scale*total)**2)
            b = q*w2 + (1-(q+1)**2/Q)*total**2
            if abs(a-b) > 1e-7:
                return False
        return True

    sample_vector = rng.normal(size=m)
    assert variances(rho)
    assert not variances(1/q), "wrong centering went undetected"

    # No edge deletion in this finite check, h=1 and xi=rho.
    C = (rho/q)*(A - np.ones((m, m))/q**2) + rho*np.eye(m)
    assert np.linalg.eigvalsh(C)[0] >= -1e-9
    tau = 0.01
    W, residual, compressed, second, cross = [np.zeros((m, m)) for _ in range(5)]
    Z = rng.choice([-1., 1.], size=(N, m))
    B = np.zeros_like(Z)
    witness, active = 0., 0
    for j, row in enumerate(mask):
        I = np.flatnonzero(row)
        n = len(I)
        if not n:
            continue
        D = A[np.ix_(I, I)]/q - rho/(p*q**3)*np.ones((n,n)) + rho*np.eye(n)
        E = -C[I].copy()
        E[:, I] += D
        eigen, U = np.linalg.eigh(D)
        neg = eigen <= -tau
        P = U[:, neg] @ U[:, neg].T
        X = (U * np.where(neg, -eigen, 0.)) @ U.T
        W[np.ix_(I, I)] += X
        residual += E.T @ P @ E
        compressed[np.ix_(I, I)] += X @ X
        second += C[I].T @ P @ C[I]
        cross[I] += X @ C[I]
        y = Z[j, I]
        val = y @ X @ y
        if val > 1e-9:
            B[j, I] = (X @ y)/np.sqrt(val)
            witness += np.sqrt(val)
            active += 1
    assert active > 0
    assert np.allclose(cross, W @ C)
    assert np.allclose(residual, compressed + second + cross + cross.T)
    eig, U = np.linalg.eigh(W)
    top, f = eig[-1], U[:, -1]
    assert f @ residual @ f + 1e-8 >= tau*top + 2*top*(f @ C @ f)
    op = np.sqrt(np.linalg.eigvalsh(B.T @ B)[-1])
    assert op**2 <= top + 1e-7
    assert abs(np.sum(B*Z) - witness) < 1e-7
    Z[~mask] = rng.normal(size=(~mask).sum())
    assert abs(np.sum(B*Z) - witness) < 1e-7
    assert witness <= op*np.linalg.svd(Z, compute_uv=False).sum() + 1e-7
    # Test the finite-regularizer variant of section 6, including outliers.
    # Updating one coordinate exactly by the rank-one inverse formula gives
    # w_i = min(1, theta / ((1-theta) * v_i^T G_{-i}^{-1} v_i)).
    r, theta, ridge = 3, 0.36, 1e-6
    V = rng.normal(size=(m, r))
    V[:3] *= 100
    w = np.ones(m)
    eye = np.eye(r)
    for step in range(200):
        old = w.copy()
        for i in range(m):
            w[i] = 0.
            gram = ridge*eye + (V.T*w) @ V
            scale = V[i] @ np.linalg.solve(gram, V[i])
            w[i] = min(1., theta / ((1-theta)*scale))
        if np.max(np.abs(old-w)) < 1e-12:
            break
    gram = ridge*eye + (V.T*w) @ V
    vals, vecs = np.linalg.eigh(gram)
    b = (np.sqrt(w)[:, None]*V @ vecs) / np.sqrt(vals)
    leverage = np.sum(b*b, axis=1)
    assert np.all(leverage <= theta+1e-7)
    assert np.allclose(leverage[w<1], theta)
    assert 0 < np.sum(w<1) <= r/theta
    blocks = (b[:, :, None]*b[:, None, :]).reshape(m, -1)
    assert (blocks**2).sum() <= theta*r + 1e-7
    result = mask @ blocks - p*blocks.sum(axis=0)
    variance = ((Q-1)*np.sum(blocks**2) + q*np.sum(blocks*(co @ blocks))
                + (1-Q**2/N)*np.sum(blocks.sum(axis=0)**2))
    assert abs(np.sum(result**2)-variance) < 1e-7
    print(f"q={q}: lines={m}, slices={N}, active witness rows={active}, "
          f"||B||^2={op**2:.5f} <= lambda_max(W)={top:.5f}; bad centering rejected; "
          f"downweighted={np.sum(w<1)}, matrix variance OK")


if __name__ == "__main__":
    for q in (2, 3, 5, 7):
        check(q)
