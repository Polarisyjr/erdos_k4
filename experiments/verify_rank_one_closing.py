"""Three independent expressions for the rank-one part of the closing count."""
from collections import Counter
from itertools import combinations, permutations, product
from random import Random
import numpy as np
from verify_b3_local import field


def check(q, blocks=None):
    add, mul = field(q)
    K = range(q)
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    sub = lambda x,y: add(x,neg[y])
    scale = lambda a,v: tuple(mul(a,x) for x in v)
    def direction(x):
        return scale(inv[next((a for a in x if a),0)],x)
    def pos(L,t):
        return tuple(map(add,scale(t,L[:3]),L[3:]))
    def join(X,Y):
        t,x = X
        u,y = Y
        a = scale(inv[sub(t,u)],tuple(map(sub,x,y)))
        return a+tuple(map(sub,x,scale(t,a)))
    zero = (0,0,0)
    V = list(product(K,repeat=3))
    pts = list(product(K,V))
    num = {X:i for i,X in enumerate(pts)}
    rng = Random(731+q)
    lines = {}
    def add_line(L):
        X = {(u,pos(L,u)) for u in K}
        for Y,Z in combinations(lines.values(),2):
            if not X&Y or not X&Z or X&Y==X&Z:
                continue
            if any(W!=Y and W!=Z and Y&W and Z&W and
                   len((X&Y)|(X&Z)|(Y&W)|(Z&W))==4 for W in lines.values()):
                return
        lines[L] = X
    for t in (0,1,2):
        for _ in range(7):
            a = tuple(rng.choice(K) for _ in zero)
            add_line(a+scale(neg[t],a))
    for _ in range(55):
        add_line(tuple(rng.choice(K) for _ in range(6)))
    d = Counter(X for L in lines.values() for X in L)
    m = Counter(L[:3] for L in lines)
    n = q**4
    adj = np.zeros((n,n))
    edges = {}
    for L,B in lines.items():
        for X,Y in permutations(B,2):
            i,j = num[X],num[Y]
            adj[i,j] = 1
            edges[i,j] = L
    chi = [(-1)**(i%2) if q==4 else np.exp(2j*np.pi*i/q) for i in K]
    def phase(u,v):
        z = 0
        for a,b in zip(u,v):
            z = add(z,mul(a,b))
        return chi[z]
    H = np.array([[phase(a,b) for b in V] for a in V])/q**1.5
    W = np.kron(np.eye(q),H)
    B = adj/q**2
    D = W @ B @ W.conj().T
    lab = np.array([V.index(direction(a)) for t,a in pts])
    x,y = lab[:,None],lab[None,:]
    mixed = (x==0)^(y==0)
    same = (x==y)&(x!=0)
    mask = mixed|same
    R = W.conj().T @ (D*mask) @ W
    f_one = {L:q**-3*(m[L[:3]]+sum(d[t,pos(L,t)] for t in K))-(q+1)*len(lines)/q**6
             for L in product(K,repeat=6)}
    physical = np.array([[0 if X[0]==Y[0] else f_one[join(X,Y)]/q**2 for Y in pts] for X in pts])
    err = np.max(np.abs(R-physical))
    assert err < 1e-11
    # Character inversion on all six coordinates, with independent rank test.
    fft,ifft = [],[]
    for axis in range(6):
        fft.append(H[:q,:q]*q)
        ifft.append(fft[-1].conj().T)
    def transform(tensor,ops):
        for i,op in enumerate(ops):
            tensor = np.moveaxis(np.tensordot(op,tensor,axes=(1,i)),0,i)
        return tensor
    f = np.zeros((q,)*6)
    for L in lines:
        f[L] = 1
    F = transform(f,fft)/q
    rank = np.array([len({direction(P),direction(Q)}-{zero}) for P,Q in product(V,repeat=2)]).reshape(f.shape)
    back = transform(F*(rank==1),ifft)*q
    assert max(abs(back[z]-v) for z,v in f_one.items()) < 1e-11
    assert abs(np.linalg.norm(R)**2-(1-1/q)*np.sum(abs(F[rank==1])**2)) < 1e-10
    if blocks is not None:
        return blocks(q,lines,D,F,pts,lab,V,add,mul,sub,scale,direction)
    # Exhaust all three-step walks with and without an inner degree cutoff.
    neighbors = [np.flatnonzero(row) for row in adj]
    for cap in (q, n):
        good = np.array([d[pt]<=cap for pt in pts])
        A = (good[:,None]*B)*good[None,:]
        Ahat = W @ A @ W.conj().T
        cubic = Ahat @ Ahat @ Ahat
        mixed_pair = np.vdot(Ahat*mixed,cubic).real
        assert mixed_pair >= -1e-11
        mass = np.zeros_like(f)
        full = np.zeros_like(adj)
        path = np.zeros_like(adj)
        stats = Counter()
        for i,j in edges:
            if not good[j]:
                continue
            for k in neighbors[j]:
                if not good[k]:
                    continue
                for l in neighbors[k]:
                    full[i,l] += 1
                    if pts[i][0]==pts[l][0]:
                        continue
                    if edges[i,j]==edges[j,k] or edges[j,k]==edges[k,l]:
                        kind = 'repeat_line'
                    elif pts[i][0]==pts[k][0] or pts[j][0]==pts[l][0]:
                        kind = 'repeat_time'
                    else:
                        z = join(pts[i],pts[l])
                        if z in lines:
                            assert z in (edges[i,j],edges[k,l])
                            kind = 'triangle'
                        else:
                            mass[z] += 1
                            path[i,l] += q**-6
                            kind = 'proper'
                    stats[kind] += physical[i,l]/q**6
        assert np.max(abs(full/q**6-B @ A @ B)) < 1e-11
        assert abs(sum(stats.values())-np.vdot(R,full/q**6)) < 1e-10
        hat_mass = transform(mass,fft)*q**3
        assert abs(stats['proper']-np.vdot(hat_mass,F*(rank==1))/q**10) < 1e-10
        assert np.sum(mass)>0 and abs(np.vdot(hat_mass,F))<1e-7
        # Test the transfer to six-dimensional frequencies for both signed
        # parts.  A sample-dependent cutoff keeps the test nontrivial.
        eig,vec = np.linalg.eigh(A)
        keep = eig > eig.max()*0.8
        high = (vec[:,keep]*eig[keep]) @ vec[:,keep].T
        main = B @ high @ B
        for t in K:
            sl = slice(t*q**3,(t+1)*q**3)
            main[sl,sl] = 0
        assert abs(np.vdot(B,main)-np.trace(B@B@high@B))<1e-10
        def compress(T):
            flat = W @ T @ W.conj().T
            out = np.zeros_like(F)
            for t,u in permutations(K,2):
                for ia,alpha in enumerate(V):
                    for ib,beta in enumerate(V):
                        P = tuple(map(sub,scale(t,alpha),scale(u,beta)))
                        Q = tuple(map(sub,alpha,beta))
                        out[P+Q] += flat[t*q**3+ia,u*q**3+ib]/q
            assert np.linalg.norm(out)**2 <= (1-1/q)*np.linalg.norm(T)**2+1e-10
            assert abs(np.vdot(out,F)-np.vdot(T,B))<1e-10
            return out
        hf = compress(main)
        yf = compress(path-main)
        assert np.max(abs(hf+yf-hat_mass/q**10))<1e-10
        assert abs(np.vdot(yf,F)+np.vdot(B,main))<1e-10
        print(f'q={q} lines={len(lines)} cap={cap} kept={int(np.sum(mass))} '
              f'projection_err={err:.2g} mixed_pair={mixed_pair:.6g} rank1_pair={stats["proper"]:.6g} '
              f'signed_pair={np.vdot(yf,F).real:.6g}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5):
        check(q)
