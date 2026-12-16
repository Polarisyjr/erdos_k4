"""C2 v4 geometry and v5/v6 identities, with independent random layer data."""
from itertools import product
import numpy as np
from verify_c2_charts import check


def auxiliary(q,G,H,C,K,add,mul,neg,sub,div,sq,one,g,plus,scale,times,recip,alpha,T):
    U = list(product(K,repeat=3))[1:]
    N = len(U)
    for gen in U:
        powers = [one]
        while (v:=times(powers[-1],gen))!=one:
            powers.append(v)
        if len(powers)==N:
            break
    assert len(powers)==N
    logs = {v:i for i,v in enumerate(powers)}
    rng = np.random.default_rng(755+q+10*G+100*H)
    valid = 0
    tested = 0
    worst = 0
    def minor(u,v,r,s):
        return sub(mul(u,s),mul(v,r))
    for d in K:
        def basis(x):
            return x[0],x[2],sub(x[1],mul(d,x[2]))
        L,M,D = basis(times(alpha[d],alpha[d]))
        J,F,B = basis(times(g,alpha[d]))
        assert D
        if not F:
            continue
        rows = {}
        for z in range(1,q):
            b = add(d,z)
            V = sub(neg[B],div(D,z))
            P,Q = add(add(M,mul(z,F)),V),add(L,mul(z,J))
            if not add(V,P):
                continue
            h = times(T(V,d),recip(T(V,b)))
            cube = mul(sq(z),z)
            rows[z] = (mul(cube,add(sq(V),Q)),neg[mul(cube,add(V,P))],
                       mul(sq(z),sub(Q,mul(V,P))),b,h,V,P)
        log_r = np.full((q,q),-1,int)
        for z,w in product(rows,repeat=2):
            a,b,c,i,h,V,P = rows[z]
            u,v,s,j,k,W,R = rows[w]
            X,Y,Z = minor(b,c,v,s),minor(c,a,s,u),minor(a,b,u,v)
            if not Z:
                continue
            x = div(X,Z)
            if not add(mul(x,z),1) or not add(mul(x,w),1):
                continue
            t = div(sub(mul(mul(x,z),V),P),add(mul(x,z),1))
            l = div(sub(mul(mul(x,w),W),R),add(mul(x,w),1))
            if t==l:
                continue
            num = plus(scale(Y,one),scale(X,alpha[d]))
            r = times(num,recip(plus(num,scale(neg[Z],g))))
            lines = [(d,one),(i,h),(d,r),(j,k)]
            assert len(set(lines))==4
            points = set()
            for n,clock in enumerate((V,t,l,W)):
                x1,m1 = lines[n]
                x2,m2 = lines[(n+1)%4]
                y1 = times(m1,T(clock,x1))
                assert y1==times(m2,T(clock,x2))
                points.add((clock,y1))
            assert len(points)==4
            log_r[z,w] = logs[r]
            valid += 1
        assert np.array_equal(log_r,log_r.T)
        mask = log_r>=0
        if not mask.any():
            continue
        tested += 1
        f = rng.integers(0,2,N)
        f[0] = 1
        p = f.mean()
        A = f[(np.arange(N)[:,None,None]+log_r)%N]*mask
        Dm = A-p*mask
        coeff = np.fft.fft(f-p)/N
        Mats = np.exp((2j*np.pi/N)*np.arange(N)[:,None,None]*log_r)*mask
        assert np.max(abs(np.fft.fft(Dm,axis=0)/N-coeff[:,None,None]*Mats))<1e-10
        e2 = (Dm.sum(axis=2)**2).sum(axis=1).mean()
        rhs = np.dot(abs(coeff)**2,(abs(Mats.sum(axis=2))**2).sum(axis=1))
        assert abs(e2-rhs)<1e-8
        def fourth(B):
            return (abs(B @ B.conj().transpose(0,2,1))**2).sum(axis=(1,2))
        bound = fourth(Mats[1:]).max()
        worst = max(worst,bound/q**3)
        corr = np.fft.ifft(abs(np.fft.fft(abs(coeff)))**2).real
        assert fourth(Dm).mean()<=bound*np.dot(corr,corr)+1e-7
        Zset = []
        for z in rows:
            if not A[0,z,Zset].any():
                Zset.append(z)
        h = len(Zset)
        cnt = mask[np.ix_(Zset,Zset)].sum()
        assert h*np.linalg.eigvalsh(Dm[0])[0]<=-p*cnt+1e-8
    print(f'q={q} G={G} H={H} C={C} valid={valid} nonempty={tested} max_fourth_over_q3={worst:.5f}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5,7,8,9,11,13,16):
        for G,H in product((0,1),repeat=2):
            check(q,G,H,auxiliary)
