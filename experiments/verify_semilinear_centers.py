"""Check affine composition, slope/translation recovery, flags and Hermitian levels."""
from itertools import product
from random import Random
from collections import Counter
from verify_b3_local import field

if not __debug__:
    raise RuntimeError('Enable assertions')


def check(q):
    rng = Random(23891 + q)
    add, mul = field(q)
    k = range(q)
    nz = range(1,q)
    neg = [next(y for y in k if add(x,y) == 0) for x in k]
    inv = {x: next(y for y in nz if mul(x,y) == 1) for x in nz}
    def sub(x,y):
        return add(x, neg[y])
    def div(x,y):
        return mul(x,inv[y])
    def power(x,p):
        y = 1
        for _ in range(p):
            y = mul(y,x)
        return y
    p = 2 if q in (4,8,16) else (3 if q==9 else q)
    aut = [power(x,p) for x in k]
    tau = [aut.index(x) for x in k]
    def after(t,s):
        return mul(t[0],s[0]),add(t[1],mul(t[0],s[1]))
    def inverse(t):
        return inv[t[0]],neg[div(t[1],t[0])]
    def apply(t,x):
        return add(mul(t[0],x),t[1])
    def comm(t,s):
        return after(after(t,s),inverse(after(s,t)))
    lam,mu,a = (rng.choice(nz) for _ in range(3))
    d,e,h = (rng.choice(k) for _ in range(3))
    def matched(t):
        m,b = t
        return mul(mu,aut[m]),add(add(mul(lam,aut[b]),d),mul(e,aut[m]))
    def A(x):
        return div(sub(mul(lam,aut[x]),e),mu)
    def B(y):
        return add(mul(a,aut[y]),h)
    def C(z):
        return add(mul(lam,aut[z]),d)
    group = list(product(nz,k))
    t0 = rng.choice(group)
    s0 = matched(t0)
    d0 = add(d,mul(e,aut[t0[0]]))
    # Z=T t0^-1, discrepancy c' - lambda*sigma(c) = d*(1-sigma(r)).
    assert d0 == sub(s0[1],mul(lam,aut[t0[1]]))
    assert e == div(sub(sub(s0[1],d),mul(lam,aut[t0[1]])),aut[t0[0]])
    Z = []
    for t in group:
        for x in k:
            assert apply(matched(t),A(x)) == C(apply(t,x))
        r = after(t,inverse(t0))
        s = after(matched(t),inverse(s0))
        assert s[0] == aut[r[0]]
        assert sub(s[1],mul(lam,aut[r[1]])) == mul(d,sub(1,s[0]))
        Z.append((r,s))
    translations = set()
    for (r,s),(u,v) in product(Z, repeat=2):
        w,z = comm(r,u),comm(s,v)
        assert w == (1,add(mul(sub(1,u[0]),r[1]),mul(sub(r[0],1),u[1])))
        assert z == (1,mul(lam,aut[w[1]]))
        translations.add(w[1])
    assert len(translations) == q
    # Recover all ratios from a deliberately truncated slope set.
    slopes = list(nz)
    rng.shuffle(slopes)
    slopes = slopes[:q//2+1]
    diff = {(sub(x,y),sub(aut[x],aut[y])) for x,y in product(slopes,repeat=2)}
    ratios = {(div(x,z),div(y,w)) for (x,y),(z,w) in product(diff,repeat=2) if z}
    assert ratios == set(enumerate(aut))

    # The 3D grid, including recovery after a y-slice.
    flags = 0
    for m,n in product(nz,repeat=2):
        M = mul(mu,aut[m])
        N = div(mul(lam,aut[n]),a)
        for b in k:
            D = sub(matched((m,b))[1],mul(N,h))
            for y in k:
                t = m,add(b,mul(n,y))
                assert matched(t) == (M,add(D,mul(N,B(y))))
                for x in k:
                    assert C(apply(t,x)) == add(mul(M,A(x)),add(mul(N,B(y)),D))
                    flags += 1

    def dot(x,y):
        t = 0
        for i,j in zip(x,y):
            t = add(t,mul(i,j))
        return t
    def vec(n):
        return tuple(rng.randrange(q) for _ in range(n))
    # X = quotient(Y); M0*tau(X) evaluated on v, then apply sigma.
    # Take quotient onto first three or four coordinates after a shear.
    for rank in (3,4):
        center = vec(rank)
        mat = [vec(rank) for _ in range(4)]
        for _ in range(400):
            Y,v = vec(5),vec(4)
            X = tuple(add(Y[i],mul(center[i],Y[4])) for i in range(rank))
            f = [dot(row,[tau[z] for z in X]) for row in mat]
            MY = [dot([aut[z] for z in row],X) for row in mat]
            assert aut[dot(f,v)] == dot(MY,[aut[z] for z in v])

    counts = None
    if q in (4,9,16):
        conj = [power(x,int(q**.5)) for x in k]
        coeff = vec(4)
        def norm(z):
            return dot([conj[t] for t in z],z)
        def level(z):
            t = dot([conj[j] for j in z],coeff)
            return add(norm(z),add(t,conj[t]))
        counts = Counter(level(z) for z in product(k,repeat=4))
        assert len(counts)**2 == q and max(counts.values()) <= 2*q**3.5
        checked = 0
        for _ in range(2000):
            r = vec(4)
            if not any(r) or norm(r):
                continue
            i = next(j for j,t in enumerate(r) if t)
            z = list(vec(4))
            value = dot([conj[t] for t in r],[add(x,y) for x,y in zip(z,coeff)])
            z[i] = sub(z[i],div(value,conj[r[i]]))
            assert len({level([add(x,mul(t,y)) for x,y in zip(z,r)]) for t in k}) == 1
            checked += 1
        assert checked > 0
    print(f'GF({q:2}) affine pairs={len(Z)} commutators={len(Z)**2} ratios={len(ratios)} '
          f'grid flags={flags} quotient checks=800 hermitian levels={counts and len(counts)}')


if __name__ == '__main__':
    for q in (3,4,5,7,8,9,11,13,16):
        check(q)
