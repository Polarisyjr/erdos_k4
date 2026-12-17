"""Finite matrix identities for conlon_slice_surface_transfer.md §§4–5.

Stress truncation using small artificial thresholds. Only identities and
finite inequalities are tested. No claim about asymptotic rates follows.
"""
from itertools import product
import numpy as np


def line_sample(q, rng):
    triples = np.array(list(product(range(q), repeat=3)))
    lines, nbr, offsets, slopes = [], [], [], []
    # Start with a pencil so omitting rows of high degree matters.
    indices = list(range(0, len(triples)**2, len(triples)))[:6]
    indices += rng.permutation(len(triples)**2)[:5*q**4].tolist()
    for idx in indices:
        a, b = triples[idx // len(triples)], triples[idx % len(triples)]
        line = {(x, *tuple((a*x+b) % q)) for x in range(q)}
        if line in lines:
            continue
        meet = {i: next(iter(line & old)) for i, old in enumerate(lines) if line & old}
        if any(len({meet[i], meet[j], nbr[i][k], nbr[j][k]}) == 4
               for i in meet for j in meet if i < j for k in nbr[i].keys() & nbr[j].keys()):
            continue
        for i, point in meet.items():
            nbr[i][len(lines)] = point
        nbr.append(meet)
        lines.append(line)
        offsets.append((0, *tuple(b)))
        slopes.append((1, *tuple(a)))
        if len(lines) == 65:
            break
    normals = np.array([a for a in product(range(q), repeat=4)
                        if next((x for x in a if x), 0) == 1])
    masks = np.vstack([((normals @ np.array(slopes).T) % q == 0) &
                       ((normals @ np.array(offsets).T) % q == j) for j in range(q)])
    V = np.array([[float(x in line) for line in lines] for x in set.union(*lines)])
    return V, masks


def check(q):
    rng = np.random.RandomState(1201+q)
    V, masks = line_sample(q, rng)
    m = V.shape[1]
    Q = q*q+q+1
    assert np.all(masks.sum(axis=0) == Q)
    d = V.sum(axis=1)
    B, U = V[d <= 2], V[d > 2]
    keep = (V[d > 4].sum(axis=0) == 0)
    f = rng.uniform(-1, 1, m)*keep
    h = B.sum(axis=0)/q
    assert 0 < keep.sum() < m and np.linalg.norm(U@f) > 1e-7
    energy = sum(np.linalg.norm(U@(f*mask))**2 for mask in masks)
    diag = (U.sum(axis=0) @ (f*f))
    expected = Q*diag+(q+1)*(np.linalg.norm(U@f)**2-diag)
    assert abs(energy-expected) < 1e-8
    assert abs(energy-(Q*diag+q*(np.linalg.norm(U@f)**2-diag))) > 1e-7
    for centered in (0, 1):
        C = (B.T@B-centered*np.outer(h,h)/q**2)*np.outer(keep,keep)/q**2
        c, W = np.linalg.eigh(C)
        assert c.min() > -1e-9
        wf = W.T @ f
        s = 0.73
        active, tested = 0, 0
        for rows in masks:
            n = rows.sum()
            if not n:
                continue
            v = V[:, rows]
            D = v.T@v/q-np.eye(n)-centered*np.ones((n,n))/q**2
            eig, F = np.linalg.eigh(D)
            neg = eig < -0.05
            if not neg.any():
                continue
            active += 1
            E, F = eig[neg], F[:,neg]
            high = U[:,rows] @ F
            assert np.linalg.norm(high,2)**2/q <= 1+n/q**2+1e-9
            tested += np.linalg.norm(high) > 1e-8
            # Integrate the derivative exactly in the two eigenbases.
            K = F.T @ W[rows]
            T = E[:,None]-c[None,:]
            deriv = F.T @ (D@W[rows]-C[rows]@W)
            integ = (deriv * (np.expm1(s*T)/T)) @ wf
            diff = np.exp(s*E)*(K@(np.exp(-s*c)*wf))-F.T@f[rows]
            assert np.max(np.abs(diff-integ)) < 1e-9
        assert active and tested
        print(f'q={q}, centered={centered}, lines={m}, active={active}, '
              f'high-point projection tested on {tested} slices')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for prime in (2, 3, 5):
        check(prime)
