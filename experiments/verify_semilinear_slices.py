"""Check finite intersections, degenerate steps, and multiplicative differential bounds."""
from itertools import product, combinations
from collections import Counter
from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q, exponent):
    add, mul = field(q)
    K, nz = range(q),range(1,q)
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    inv = {x: next(y for y in nz if mul(x,y)==1) for x in nz}
    def sub(x,y):
        return add(x,neg[y])
    def div(x,y):
        return mul(x,inv[y])
    def power(x,n):
        v = 1
        for _ in range(n):
            v = mul(v,x)
        return v
    s = [power(x,exponent) for x in K]
    tau = [s.index(x) for x in K]
    fixed = {x for x in K if s[x]==x}
    r = len(fixed)
    F = [div(mul(s[x],tau[x]),x) if x else 0 for x in K]
    diff = Counter()
    for x in K:
        delta = sub(F[add(x,1)],F[x])
        if x and add(x,1):
            assert delta == sub(1,div(mul(sub(s[x],x),sub(tau[x],x)),mul(x,add(x,1))))
        diff[delta] += 1
        for y in K:
            assert F[mul(x,y)] == mul(F[x],F[y])
    assert F.count(1) <= r**3+1
    c,h,lam,mu = 2,1,1,q-1
    t = {d:neg[div(add(h,mul(mu,div(s[s[d]],s[d]))),c)] for d in nz}
    steps = {d:(d,neg[mul(d,t[d])]) for d in nz}
    for d,(x,z) in steps.items():
        assert div(sub(mul(c,z),mul(h,x)),mu)==F[s[d]]
    def plus(p,q):
        return tuple(map(add,p,q))
    lines = {}
    for u,p in product(K,repeat=2):
        lines[u,p] = set()
        for x in K:
            z = add(mul(c,x),h)
            y = add(mul(u,x),p)
            w = add(add(mul(z,s[u]),lam),mul(mu,s[s[u]]))
            assert sub(w,mul(s[u],z)) == add(lam,mul(mu,s[s[u]]))
            lines[u,p].add((x,y,w))
    for i,j in combinations(lines,2):
        d = sub(j[0],i[0])
        meet = lines[i]&lines[j]
        assert len(meet)==int(bool(d) and plus(i,steps[d])==j)
        if meet:
            assert next(iter(meet))[0] == t[d]
    good = deg = 0
    for d,e in product(nz,repeat=2):
        assert (t[d]==t[e]) == (div(d,e) in fixed)
        if t[d]==t[e]:
            deg += 1
            continue
        vs = [(0,0),steps[d],plus(steps[d],steps[e]),steps[e]]
        assert len(set(x[0] for x in vs))==4
        meets = [lines[i]&lines[j] for i,j in zip(vs,vs[1:]+vs[:1])]
        assert all(len(z)==1 for z in meets) and len(set.union(*meets))==4
        good += 1
    assert deg==(q-1)*(r-1)
    print(f"GF({q}) exponent={exponent} fixed={r} pairs={len(lines)*(len(lines)-1)//2} "
          f"good step pairs={good} degenerate={deg} max differential={max(diff.values())}")


def large_check():
    # Verify the full nonzero cycle before using logarithms for GF(2^17).
    q = 1<<17
    powers = []
    t = 1
    for _ in range(q-1):
        powers.append(t)
        t <<= 1
        if t>=q:
            t ^= q+9
    assert t==1 and len(set(powers))==q-1
    assert 2<q**(1/16)
    for j in [1,4,7,8]:
        # F(x)=sigma(x)*tau(x)/x.
        exponent = 2**j+2**(17-j)-1
        F = [0]*q
        for n,x in enumerate(powers):
            F[x] = powers[(n*exponent)%(q-1)]
        assert F.count(1)<=9
        diff = Counter(F[x]^F[x^1] for x in range(q))
        assert diff[1] == 2
        assert all(n*(n-2) <= q*4 for n in diff.values())
        print(f"GF({q}) exponent={2**j} fixed=2 image={len(set(F))} "
              f"max differential={max(diff.values())} sum of squares={sum(n*n for n in diff.values())}")


if __name__=='__main__':
    for q,s in [(4,2),(8,2),(8,4),(9,3),(16,2),(16,4),(16,8)]:
        check(q,s)
    large_check()
