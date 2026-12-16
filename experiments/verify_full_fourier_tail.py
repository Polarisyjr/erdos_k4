"""Verify the full 4D Fourier/plane identities and the dyadic stopping rule."""
from collections import Counter
from itertools import combinations, product
import numpy as np
from verify_rank_one_closing import check


def test(q,lines,D,F,pts,lab,V,add,mul,sub,scale,direction):
    K = range(q)
    vecs = [(t,)+x for t,x in pts]
    N = len(vecs)
    pos = {x:i for i,x in enumerate(vecs)}
    zero = vecs[0]
    pg = [x for x in vecs[1:] if x==direction(x)]
    def dot(x,y):
        z = 0
        for a,b in zip(x,y):
            z = add(z,mul(a,b))
        return z
    perp = {x:frozenset(a for a in pg if not dot(a,x)) for x in pg}
    dual = {perp[x]&perp[y]:[x,y] for x,y in combinations(pg,2)}
    assert len(dual)==(q*q+1)*(q*q+q+1)
    chi = np.array([(-1)**(x%2) if q==4 else np.exp(2j*np.pi*x/q) for x in K])
    phase = chi[np.array([[dot(x,y) for y in vecs] for x in vecs])]
    adj = np.zeros((N,N))
    degree = np.zeros(N)
    origins = {a:[] for a in pg}
    for L,S in lines.items():
        ids = [pos[(t,)+x] for t,x in S]
        adj[np.ix_(ids,ids)] += 1
        degree[ids] += 1
        origins[(1,)+L[:3]].append(pos[(0,)+L[3:]])
    np.fill_diagonal(adj,0)
    full = phase @ adj @ phase.conj().T/q**6
    d_hat = phase @ degree
    f = {a:phase[:,ids].sum(axis=1) for a,ids in origins.items()}
    freq = {J:sum(f[a] for a in J) for J in dual}
    rank_one = {x:sum(f[a] for a in perp[x]) for x in pg}
    rank_one[zero] = np.zeros(N)
    repeated = Counter()
    err = 0
    ds = {x:direction(x) for x in vecs}
    for i,x in enumerate(vecs):
        for j,y in enumerate(vecs):
            h = pos[tuple(map(sub,x,y))]
            a,b = ds[x],ds[y]
            if a!=zero and b!=zero and a!=b:
                J = perp[a]&perp[b]
                raw = freq[J][h]
                repeated[J,h] += 1
            elif x==zero and y==zero:
                raw = len(lines)
            else:
                raw = rank_one[b if a==zero else a][h]
            err = max(err,abs(full[i,j]-(raw/q**4-d_hat[h]/q**6)))
    assert err<1e-10 and set(repeated.values())=={q*q-q}
    assert len(repeated)==len(dual)*(q*q-1)
    m = {a:len(v) for a,v in origins.items()}
    s2 = sum(k*k for k in m.values())
    weighted = Counter()
    for L,points in lines.items():
        for x in points:
            weighted[x] += m[(1,)+L[:3]]
    assert sum(weighted.values())==q*s2
    assert s2*s2<=q*q*sum(x*x for x in weighted.values())
    assert sum(x*x for x in weighted.values())<=(q**4+2*len(lines))*s2
    sizes = sorted({1<<(k-1).bit_length() for k in m.values() if k})
    def moments(w):
        mu = sum(w.values())
        x = {a:len(pg)*w[a]-mu for a in pg}
        squares = sum(v*v for v in x.values())
        sums = [sum(x[a] for a in J) for J in dual]
        planes = [sum(x[a] for a in pi) for pi in perp.values()]
        assert sum(v*v for v in sums)==(q*q+q)*squares
        assert sum(v*v for v in planes)==q*q*squares
        assert sum(v**3 for v in planes)==q*sum(v**3 for v in sums)-q**3*sum(v**3 for v in x.values())
    for u in sizes:
        moments({a:k if k<=u else 0 for a,k in m.items()})
    moments({a:(i*41+13)%37 for i,a in enumerate(pg)})
    # For nontrivial small examples use a threshold in line counts, not an asymptotic constant.
    threshold = max(2,len(lines)//(q*q+1))
    weighted_lhs = weighted_rhs = third = 0
    for h in vecs[1:]:
        hyp = perp[ds[h]]
        mass = sum(m[a] for a in hyp)
        weighted_rhs += sum((mass+q*m[a])*abs(f[a][pos[h]])**2 for a in hyp)
    tail = 0
    split = 0
    for J,(x,y) in dual.items():
        coords = lambda i:(dot(vecs[i],x),dot(vecs[i],y))
        cosets = {a:Counter(coords(i) for i in origins[a]) for a in J}
        keep = [a for a in J if m[a] and sum(m[b] for b in J if m[b]<=1<<(m[a]-1).bit_length())>threshold]
        hids = [0]+[pos[scale(k,i)] for i in pg if J<=perp[i] for k in range(1,q)]
        assert len(hids)==q*q
        weighted_lhs += sum(m[a] for a in J)*sum(np.sum(abs(f[a][hids[1:]])**2) for a in J)
        third += np.sum(abs(freq[J][hids[1:]])**3)
        assert abs(np.sum(abs(freq[J][hids])**2)-
                   q*q*sum(k*k for k in sum(cosets.values(),Counter()).values()))<1e-7
        for a,b0 in combinations(J,2):
            pair = sum(cosets[a][k]*c for k,c in cosets[b0].items())
            assert pair<=m[a]+m[b0]
            assert abs(np.vdot(f[a][hids[1:]],f[b0][hids[1:]])-(q*q*pair-m[a]*m[b0]))<1e-7
        if not keep:
            continue
        split += int(sum(m[a] for a in keep)<sum(m[a] for a in J))
        b = sum((cosets[a] for a in keep),Counter())
        squares = sum(v*v for v in b.values())
        tail += squares
        lhs = abs(sum(f[a][hids] for a in keep))**3
        rhs = np.zeros(len(hids))
        for u in sizes:
            suffix = sum((f[a][hids] for a in keep if m[a]>u/2),np.zeros(len(hids)))
            nu = sum(m[a] for a in keep if u/2<m[a]<=u)
            rhs += 3*nu*abs(suffix)**2
        assert np.max(lhs-rhs)<1e-6
        assert abs(np.linalg.norm(sum(f[a][hids] for a in keep))**2-q*q*squares)<1e-7
        same = sum(sum(v*v for v in cosets[a].values()) for a in keep)
        assert squares-same <= 2*sum(b.values())+sum(min(m[a],m[c]) for a in keep for c in keep if a!=c)
    assert abs(weighted_lhs-weighted_rhs)<1e-6
    # Model two heavy classes with disjoint large parallel pencils plus exceptions.
    g = np.arange(q*q)
    u = np.where(g<q*q//2,q,1)
    v = np.where(g>=q*q//2,q,1)
    assert u.sum()>=2*q*q and v.sum()>=2*q*q
    assert np.var(u+v)<=np.var(u)+np.var(v)+1e-10
    print(f'q={q} matrices={N*N} planes={len(dual)} parameters={len(repeated)} '
          f'copies={q*q-q} full_err={err:.3g} threshold={threshold} split={split} tail_squares={tail} '
          f'm3={np.sum(abs(full)**3):.5f} G3_over_q10={third/q**10:.5f}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5):
        check(q,test)
