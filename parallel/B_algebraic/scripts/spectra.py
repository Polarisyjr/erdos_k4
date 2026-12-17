"""N1: spectra of local graphs (formula construction, verified against K^4 in V1)."""
import sys, time, random
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as sla
from lg import *

def nonsq(p):
    return next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)

def testfields(p):
    n = nonsq(p); h = pow(2, p - 2, p)
    rng = random.Random(1000 + p)
    rq = {k: rng.randrange(1, p) for k in [(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2),(0,0,1)]}
    rc = {(i,j,k): rng.randrange(1, p) for i in range(4) for j in range(4) for k in range(4) if i+j+k == 3}
    X = (rng.randrange(1, p), rng.randrange(p), rng.randrange(p))
    return [
        ('a2+e', poly({(2,0,0):1,(0,0,1):1}), (0,0,0)),
        ('P1 b2-ae+(n/2)a2', poly({(0,2,0):1,(1,0,1):-1,(2,0,0):n*h % p}), (0,0,0)),
        ('b2-ae+(1/2)a2', poly({(0,2,0):1,(1,0,1):-1,(2,0,0):h}), (0,0,0)),
        ('e2-n a2 @x0!=0', poly({(0,0,2):1,(2,0,0):-n}), X),
        ('rand quad', poly(rq), X),
        ('rand cubic(hom)', poly(rc), X),
        ('alpha0 @generic', alpha0, X),
        ('-ab @x0!=0', poly({(1,1,0):-1}), X),
        ('alphaQ', poly({(0,2,0):1,(1,0,1):-1}), (0,0,0)),
        ('a2', poly({(2,0,0):1}), (0,0,0)),
    ]

DROP_CLIQUE = True
def adjacency(al, p, X0):
    I, J, n = formula_edges_fast(al, p, X0)
    if DROP_CLIQUE:   # alpha(G) <= alpha(G minus clique edges): drop the two-time (clique) edges
        keep = (I // p) != (J // p)
        I, J = I[keep], J[keep]
    A = sps.coo_matrix((np.ones(len(I)), (I, J)), shape=(n, n)).tocsr()
    A = A + A.T
    return A

def analyse(A, p, dense):
    n = A.shape[0]
    deg = np.asarray(A.sum(axis=1)).ravel()
    out = dict(n=n, e=int(A.nnz // 2), dmin=deg.min(), dmax=deg.max(), davg=deg.mean())
    if dense:
        w = np.linalg.eigvalsh(A.toarray())
        out['lmax'] = w[-1]; out['l2'] = w[-2]; out['lmin'] = w[0]
        out['m8'] = float(np.sum(w[:-1] ** 8) / p ** 8)       # sum of 8th powers of non-top eigenvalues / q^8
        out['m6'] = float(np.sum(w[:-1] ** 6) / p ** 6)
        out['nbig'] = int(np.sum(np.abs(w) > 0.5 * p))          # eigenvalues of size >= q/2
        out['top'] = np.round(w[-4:][::-1], 2).tolist()
    else:
        out['lmax'] = sla.eigsh(A, k=1, which='LA', return_eigenvectors=False)[0]
        out['lmin'] = sla.eigsh(A, k=1, which='SA', return_eigenvectors=False)[0]
        w2 = sla.eigsh(A, k=2, which='LA', return_eigenvectors=False)
        out['l2'] = min(w2)
    return out

if __name__ == '__main__':
    ps = [int(x) for x in sys.argv[1].split(',')]
    import os
    DROP_CLIQUE = os.environ.get('KEEPCLIQUE') is None
    print('drop clique edges:', DROP_CLIQUE)
    dense_max = int(sys.argv[2]) if len(sys.argv) > 2 else 23
    only = sys.argv[3].split('|') if len(sys.argv) > 3 else None
    for p in ps:
        for name, al, X0 in testfields(p):
            if only and not any(o in name for o in only):
                continue
            t0 = time.time()
            A = adjacency(al, p, X0)
            o = analyse(A, p, p <= dense_max)
            extra = f" m6={o['m6']:.3f} m8={o['m8']:.3f} #|l|>q/2={o['nbig']} top={o['top']}" if 'm8' in o else ''
            print(f"q={p:3d} {name:20s} X0={X0} e={o['e']} deg[{o['dmin']:.0f},{o['dmax']:.0f}] avg={o['davg']:.2f} "
                  f"lmax={o['lmax']:.2f} l2={o['l2']:.2f} lmin={o['lmin']:.2f} |lmin|/q={-o['lmin']/p:.3f} l2/q={o['l2']/p:.3f}{extra} ({time.time()-t0:.0f}s)", flush=True)
