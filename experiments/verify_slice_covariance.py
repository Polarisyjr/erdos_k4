"""Check the slice Gram formula on all pairs of records of small line families."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations
from verify_b3_local import field
from verify_endpoint_projection import sample

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(q, planted):
    add, mul = field(q)
    K = range(q)
    lines, normals, _, plus, scale, neg = sample(q)
    inv = [0] + [next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    def diff(x,y):
        return tuple(add(a,neg[b]) for a,b in zip(x,y))
    def normalize(v):
        return scale(inv[next(x for x in v if x)], v)
    def span(u,v):
        return {plus(scale(t,u),scale(r,v)) for t in K for r in K}
    if planted:
        cycle = [(0,0,0,0),(1,0,0,0),(1,1,0,0),(0,0,1,0)]
        for x,y in zip(cycle, cycle[1:]+cycle[:1]):
            L = frozenset(plus(x,scale(t,diff(y,x))) for t in K)
            if L not in lines:
                lines.append(L)
    at = defaultdict(list)
    dirs = []
    for i,L in enumerate(lines):
        dirs.append(normalize(diff(*list(L)[:2])))
        for p in L:
            at[p].append(i)
    good = {p for p in at if planted or len(at[p]) <= 4}
    records = defaultdict(list)
    for p in good:
        for i,j in permutations(at[p],2):
            for x in lines[i]-{p}:
                records[x].append((p,i,j))
    level = [{p:reduce(add,map(mul,xi,p)) for p in at} for xi in normals]
    flat = [{i for i,L in enumerate(lines) if len({f[p] for p in L})==1} for f in level]
    m = Counter(dirs)
    var = 0
    for f, fl in zip(level,flat):
        mh = Counter((dirs[i], f[next(iter(lines[i]))]) for i in fl)
        var += sum((q*mh[a,t]-m[a])**2 for a in {dirs[i] for i in fl} for t in K)
    assert var == q**4 * len(lines)-q*sum(z*z for z in m.values())
    cases = Counter()
    total, radial = 0, 0
    for x,row in records.items():
        vectors = []
        at_slice = defaultdict(Counter)
        direct = Counter()
        for p,i,j in row:
            z = {}
            for h,(f,fl) in enumerate(zip(level,flat)):
                if f[x]==f[p]:
                    continue
                cell = h,f[p]
                z[cell] = q*int(j in fl)-1
                at_slice[cell][dirs[j]] += z[cell]
            vectors.append(z)
        for i in at[x]:
            for p in (lines[i]-{x}) & good:
                for h,(f,fl) in enumerate(zip(level,flat)):
                    if f[x]!=f[p]:
                        direct[h,f[p]] += q*len(fl.intersection(at[p]))-len(at[p])+1
        assert all(sum(c.values())==direct[k] for k,c in at_slice.items())
        assert all(d==sum(at_slice[k].values()) for k,d in direct.items())
        budget = sum(sum(z*z for z in c.values())-sum(c.values())**2
                     for c in at_slice.values())
        pair_sum = 0
        for s,t in combinations(range(len(row)),2):
            p,i,j = row[s]
            r,k,l = row[t]
            a,b = dirs[j],dirs[l]
            if a==b:
                continue
            g = sum(z*vectors[t].get(h,0) for h,z in vectors[s].items())
            pair_sum -= 2*g
            assert planted or g<=0
            u,v = diff(p,x),diff(r,x)
            W = span(u,v)
            if i==k:
                name = 'same-start-line'
                expected = -q if p==r and b in span(u,a) else 0
            elif a in W or b in W:
                name = 'plane'
                d = normalize(diff(r,p))
                expected = ((q*int(a==d)-1)*(q*int(b==d)-1)
                            if a in W and b in W else 0)
            elif not any(diff(b,scale(c,a)) in W for c in K):
                name,expected = 'rank4',0
            else:
                hit = bool(lines[j] & lines[l])
                rays = {normalize(diff(y,x)) for y in lines[j]-{p}}
                matches = sum(normalize(diff(y,x)) in rays for y in lines[l]-{r})
                assert matches<=1
                if hit:
                    assert matches==1
                    name,expected = 'closed',q-1
                else:
                    name,expected = ('open' if matches else 'degenerate'),-1
                    radial += 2*matches
                assert bool(matches)==(u not in span(a,b) and v not in span(a,b))
            assert g == q*q*expected
            cases[name] += 1
        assert budget==pair_sum
        total += budget
    assert bool(cases['closed'])==planted
    assert planted or total>=radial*q*q
    print(f"GF({q}) planted={planted} pairs={dict(sorted(cases.items()))} "
          f"deficit={total//(q*q)} radial={radial} OK")


if __name__=='__main__':
    for q in (3,4,5,7):
        for positive in (False,True):
            check(q,positive)
