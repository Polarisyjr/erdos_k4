"""Check C2 v3's four intersections and the two-time obstruction in the v1 chart."""
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache
from verify_b3_local import field


def check(q, G, H, auxiliary=None):
    add,mul = field(q)
    K = range(q)
    neg = [next(y for y in K if not add(x,y)) for x in K]
    sub = lambda x,y:add(x,neg[y])
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    div = lambda x,y:mul(x,inv[y])
    sq = lambda x:mul(x,x)
    C = next((c for c in range(1,q) if all(mul(x,sq(x))!=add(c,add(mul(G,sq(x)),mul(H,x))) for x in K)),None)
    if C is None:
        return
    # g^3=G*g^2+H*g+C
    one = (1,0,0)
    g = (0,1,0)
    plus = lambda x,y:tuple(map(add,x,y))
    scale = lambda t,x:tuple(mul(t,a) for a in x)
    def times(x,y):
        z = [0]*5
        for i,r in enumerate(x):
            for j,s in enumerate(y):
                z[i+j] = add(z[i+j],mul(r,s))
        for i in (4,3):
            for j,a in enumerate((C,H,G)):
                z[i-3+j] = add(z[i-3+j],mul(a,z[i]))
        return tuple(z[:3])
    @lru_cache(None)
    def recip(x):
        a,y,n = x,one,q**3-2
        while n:
            if n&1:
                y = times(y,a)
            a = times(a,a)
            n >>= 1
        assert times(x,y)==one
        return y
    alpha = [(0,i,1) for i in K]
    T = lambda x,a:plus(scale(x,one),alpha[a])
    if auxiliary is not None:
        return auxiliary(q,G,H,C,K,add,mul,neg,sub,div,sq,one,g,plus,scale,times,recip,alpha,T)
    reciprocal_pos = lambda i,m,x:times(m,plus(one,scale(x,alpha[i])))
    times_with_collision = 0
    for t,u in combinations(K,2):
        z = [times(T(t,i),recip(T(u,i))) for i in K]
        products = [times(z[a],z[b]) for a,b in combinations_with_replacement(K,2)]
        if len(set(products)) != len(products):
            times_with_collision += 1
            assert mul(add(1,1),sub(sq(C),mul(H,mul(t,u)))) == mul(add(t,u),add(mul(C,G),mul(t,u)))
    valid = 0
    for d in K:
        def basis(x):
            return x[0],x[2],sub(x[1],mul(d,x[2]))
        L,M,D = basis(times(alpha[d],alpha[d]))
        J,F,B = basis(times(g,alpha[d]))
        assert D
        if not F:
            continue
        for b in K:
            if b==d:
                continue
            u = sub(b,d)
            V = sub(neg[B],div(D,u))
            P,Q = add(add(M,mul(u,F)),V),add(L,mul(u,J))
            assert times(T(V,d),alpha[b]) == plus(scale(P,alpha[d]),scale(Q,one))
            assert Q != mul(V,P)
            if not V or not add(V,P):
                continue
            for c in K:
                if c in (b,d):
                    continue
                t = div(sub(mul(sub(d,b),V),mul(sub(c,d),P)),sub(c,b))
                assert add(t,P)
                s = div(add(mul(V,t),Q),add(t,P))
                if not t or not s or s==t:
                    continue
                r = times(T(t,d),recip(T(t,b)))
                h = times(T(V,b),recip(T(V,d)))
                lines = [(d,one),(b,r),(d,times(r,h)),(c,one)]
                clocks = [inv[t],inv[V],inv[s],0]
                assert len(set(clocks))==len(set(lines))==4
                for i,x in enumerate(clocks):
                    assert reciprocal_pos(*lines[i],x)==reciprocal_pos(*lines[(i+1)%4],x)
                valid += 1
    print(f'q={q} G={G} H={H} C={C} v1_time_pairs_with_collision={times_with_collision} v3_valid_triples={valid}')


if __name__=='__main__':
    assert __debug__
    for q in (4,5,7,8,9,11,16):
        for G,H in product((0,1),repeat=2):
            check(q,G,H)
