"""Three Fourier blocks of the local graph for a^2+e over prime fields."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def probe(q):
    roots = {i * i % q: i for i in range(q)}
    inv = [None] + [pow(i, -1, q) for i in range(1, q)]
    row, col, shifts = [], [], []
    for u in range(1, q):
        for r in range(1, q):
            for v in range(u + 1, q):
                disc = (u - v)**2 * ((r + u*v*v)**2 + 4*r*u*u*v) % q
                if disc not in roots:
                    continue
                for d in {roots[disc], -roots[disc]}:
                    t = ((u+v)*r-u*v*v*(u-v)+d) * inv[2*u % q] % q
                    if t == 0:
                        continue
                    D = (r*u-t*v) % q
                    assert t != r
                    if not D:
                        assert u + v == q and r + t == q
                        continue
                    assert ((r-t)*(r*inv[u]-t*inv[v])-(u-v)*D) % q == 0
                    row.append((u-1)*(q-1)+r-1)
                    col.append((v-1)*(q-1)+t-1)
                    shifts.append((t*inv[v]-r*inv[u]+(r-t)**2*inv[D]) % q)
    n = (q-1)**2
    assert 2*len(row) == (q-1)*(q-3)**2
    deg = np.bincount(row + col, minlength=n)
    vals = []
    for xi in [0, 1, next(i for i in range(q) if i not in roots)]:
        weights = np.exp(2j*np.pi*((xi*np.array(shifts)) % q)/q)
        mat = coo_matrix((weights, (row, col)), shape=(n, n)).tocsr()
        mat = mat + mat.conj().T
        rng = np.random.default_rng(880)
        val, vec = eigsh(mat, k=1, which='SA', tol=1e-9, v0=rng.normal(size=n))
        assert np.linalg.norm(mat @ vec - val * vec) < 1e-6
        vals.append(-val[0])
    print(q, deg.min(), deg.max(), *(f'{x:.4f}' for x in vals),
          f'{max(vals)/np.sqrt(q):.4f}', f'{max(vals)/q:.4f}', flush=True)


if __name__ == '__main__':
    print('q min_deg max_deg -lambda(0) -lambda(square) -lambda(nonsquare) max/sqrt(q) max/q')
    for prime in (5, 7, 11, 13, 17, 23, 31, 43, 59, 79, 101):
        probe(prime)
