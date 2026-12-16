"""Line compressions, endpoint masks and pinching for the uniform residual."""
from itertools import combinations, permutations, product
import numpy as np
from verify_rank_one_closing import check


def test(q,lines,D,F,pts,lab,V,add,mul,sub,scale,direction):
    n = q**4
    nums = {X:i for i,X in enumerate(pts)}
    subsets = [sorted(nums[X] for X in points) for points in lines.values()]
    owner = np.full((n,n),-1,int)
    degrees = np.zeros(n,int)
    for idx,L in enumerate(subsets):
        degrees[L] += 1
        for x,z in permutations(L,2):
            assert owner[x,z]==-1
            owner[x,z] = idx
    chi = [(-1)**(a%2) if q==4 else np.exp(2j*np.pi*a/q) for a in range(q)]
    def phase(x,y):
        t = 0
        for a,b in zip(x,y):
            t = add(t,mul(a,b))
        return chi[t]
    basis = np.array([[phase(x,y) for y in V] for x in V])/q**1.5
    Fourier = np.kron(np.eye(q),basis)
    rng = np.random.default_rng(875+q)
    for cap in (q,int(max(degrees))):
        good = degrees<=cap
        A = ((owner>=0)&good[:,None]&good[None,:])/q**2
        eig,vec = np.linalg.eigh(A)
        cutoff = 0.7*eig[-1]
        pos = np.where(eig>cutoff,eig,0)
        H = (vec*pos**3) @ vec.T
        Ah = (vec*pos) @ vec.T
        neighbors = [np.flatnonzero(row) for row in A]
        W = np.zeros_like(A)
        for x,row in enumerate(neighbors):
            for y in row:
                for v in neighbors[y]:
                    if owner[x,y]==owner[y,v]:
                        continue
                    for z in neighbors[v]:
                        if x==z or owner[v,z]==owner[y,v]:
                            continue
                        if owner[x,z] in (owner[x,y],owner[v,z]):
                            continue
                        assert len({x,y,v,z})==4 and owner[x,z]<0
                        W[x,z] += q**-6
        assert np.allclose(W,W.T) and not np.any(np.diag(W))
        Y = W-H
        assert np.dot(degrees,H.diagonal())<=cap*np.trace(H)+1e-10
        assert np.trace(H)*cutoff<=np.sum(eig**4)+1e-10
        v = Ah @ (Ah @ np.ones(n))
        s = Ah.sum()
        Bt = np.zeros_like(A)
        masks = 0
        for L in subsets:
            assert np.max(abs(W[np.ix_(L,L)]))<1e-14
            assert np.linalg.eigvalsh(-Y[np.ix_(L,L)])[0]>=-1e-11
            for k in range(2,q+1):
                for U in combinations(L,k):
                    assert v[list(U)].sum()**2<=s*H[np.ix_(U,U)].sum()+1e-9
                    masks += 1
            selected = rng.choice(L,size=rng.integers(2,q+1),replace=False)
            for x,z in permutations(selected,2):
                Bt[x,z] = q**-2
        assert abs(np.vdot(Y,Bt)+np.vdot(H,Bt))<1e-10
        Db = Fourier @ Bt @ Fourier.conj().T
        mask = (lab[:,None]==0)|(lab[None,:]==0)|(lab[:,None]==lab[None,:])
        slopes = [a[:3] for a in lines]
        m2 = sum(slopes.count(a) for a in slopes)
        assert np.linalg.norm(Db*mask)**2 <= (np.dot(degrees,degrees)+m2)/q**5+1e-10
        dirs = [a for a in V if any(a) and a==direction(a)]
        def orth(a,b):
            z = 0
            for x,y in zip(a,b):
                z = add(z,mul(x,y))
            return z==0
        for w in dirs:
            inside = np.array([orth(x,w) for t,x in pts])
            block = np.ix_(inside,inside)
            assert np.linalg.norm(Db[block])<=np.linalg.norm(D[block])+1e-10
        print(f'q={q} cap={cap} lines={len(lines)} subsets={masks} paths={round(W.sum()*q**6)} '
              f'active_eigenvalues={sum(pos>0)} masked_pair={np.vdot(Y,Bt):.6g}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5):
        check(q,test)
