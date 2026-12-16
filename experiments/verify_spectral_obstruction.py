"""Enumerate actual closing paths, then compare them with a proxy in the same basis."""
from itertools import combinations, permutations, product
import numpy as np
from verify_c2_charts import check


def test(q,G,H,C,K,add,mul,neg,sub,div,sq,one,g,plus,scale,times,recip,alpha,T):
    pts = list(product(K,repeat=4))
    ids = {p:i for i,p in enumerate(pts)}
    N = len(pts)
    owner = np.full((N,N),-1,int)
    for label,(s,*a) in enumerate(pts):
        L = [ids[(t,)+plus(times((t,1,0),a),(s,0,0))] for t in K]
        for i,j in permutations(L,2):
            assert owner[i,j]<0
            owner[i,j] = label
    adj = owner>=0
    assert np.all(adj.sum(axis=1)==q*(q-1))
    A = adj/q**2
    val,vec = np.linalg.eigh(A)
    rho = 1-1/q
    assert abs(val[-1]-rho)<1e-10 and max(abs(val[:-1]))<=2/q+1e-10
    Hbig = rho**3*np.ones_like(A)/N
    assert np.max(abs(Hbig-val[-1]**3*np.outer(vec[:,-1],vec[:,-1])))<1e-10
    proxy = Hbig*(~adj)*(1-np.eye(N))
    assert np.vdot(A,proxy)==0
    real = np.zeros_like(A)
    nb = [np.flatnonzero(r) for r in adj]
    for x,z in zip(*np.where(adj)):
        for y in nb[x]:
            if owner[x,y]==owner[x,z]:
                continue
            for v in nb[z]:
                if owner[v,z]==owner[x,z] or owner[y,v]<0:
                    continue
                if len({owner[x,y],owner[y,v],owner[v,z],owner[x,z]})<4:
                    continue
                assert len({x,y,v,z})==4 and pts[x][0]==pts[v][0] and pts[y][0]==pts[z][0]
                real[x,z] += 1
    assert np.all(real[adj]==(q-1)**2)
    pairing = np.vdot(A,real)/q**6
    assert abs(pairing-rho**3)<1e-10
    assert abs(np.vdot(A,proxy-Hbig)+rho**4)<1e-10
    chi = [(-1)**(i%2) if q==4 else np.exp(2j*np.pi*i/q) for i in K]
    F = np.array([[chi[mul(x,y)] for y in K] for x in K])/q**.5
    full = np.kron(np.kron(F,F),np.kron(F,F))
    M = full @ A @ full.conj().T
    print(f'q={q} lines={N} ordered_cycles={int(real.sum())} true_pair={pairing:.7g} '
          f'proxy_pair={np.vdot(A,proxy):.3g} proxy_residual={np.vdot(A,proxy-Hbig):.7g} '
          f'second_abs={max(abs(val[:-1])):.6g} fourier_m3={np.sum(abs(M)**3):.6g}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5):
        check(q,0,1,test)
