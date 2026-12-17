"""Exact checks of the simple-graph restriction using q-scaled weights."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations, product
from random import Random
from verify_b3_local import field
from verify_endpoint_projection import sample

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def check(q):
    K = range(q)
    lines, normals, _, _, _, neg = sample(q)
    add,mul = field(q)
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    def direction(p,r):
        d = [add(a,neg[b]) for a,b in zip(p,r)]
        t = inv[next(x for x in d if x)]
        return tuple(mul(t,x) for x in d)
    dirs = [direction(*list(L)[:2]) for L in lines]
    at = defaultdict(set)
    adj = defaultdict(dict)
    for i,L in enumerate(lines):
        for p,r in permutations(L,2):
            at[p].add(i)
            adj[p][r] = i
    U = {p for p in at if len(at[p])<=6}
    starts = set(at)
    # Test uniqueness against the full, uncoloured line family.
    mids = defaultdict(list)
    for x in at:
        for p,r in permutations(adj[x],2):
            if adj[x][p]!=adj[x][r]:
                mids[p,r].append(x)
    triangles = Counter()
    for i,j,l in combinations(range(len(lines)),3):
        a,b,c = lines[i],lines[j],lines[l]
        if len((a&b)|(a&c)|(b&c))==3:
            triangles.update([i,j,l])
    weights = {}
    for i,L in enumerate(lines):
        row = {}
        for r in at.keys()-L:
            k = len(set(adj[r]).intersection(L))
            if k>=2:
                row[r] = k
        assert sum(k*(k-1)//2 for k in row.values())==triangles[i]
        weights[i] = {p:k for p,k in row.items() if p in U}
    cases = Counter()
    opens = []
    for (p,r),xx in mids.items():
        if p not in U or r not in U or r in adj[p] or len(xx)!=1:
            continue
        x = xx[0]
        for j,l in product(at[p]-{adj[x][p]},at[r]-{adj[x][r]}):
            if dirs[j]==dirs[l]:
                continue
            rays = {direction(x,y) for y in lines[j]-{p}}
            if any(direction(x,y) in rays for y in lines[l]-{r}):
                opens.append((adj[x][p],adj[x][r],j,l))
    rng = Random(q*919)
    def score(F):
        return sum(i in F and k in F and j not in F and l not in F
                   for i,k,j,l in opens)
    Fs = []
    for _ in range(128):
        split = {a for a in sorted(set(dirs)) if rng.randrange(2)}
        Fs.append({i for i,a in enumerate(dirs) if a in split})
    F = max(Fs,key=score)
    T = set(range(len(lines)))-F
    A = {a for a in sorted(set(dirs[i] for i in T)) if rng.randrange(2)}
    fixed = {}
    direction_sets = {p:{dirs[i] for i in at[p]&T} for p in U}
    target = 0
    for (p,r),xx in mids.items():
        if p in U and r in U and r not in adj[p]:
            choices = [x for x in xx if x in starts and adj[x][p] in F and adj[x][r] in F]
            if choices:
                fixed[p,r] = min(choices)
                target += sum(a!=b for a,b in product(direction_sets[p],direction_sets[r]))
    fixed_sum = 0
    internal = 0
    slices = 0
    total = 0
    for xi in normals:
        level = {p:reduce(add,map(mul,xi,p)) for p in at}
        flat = {i for i,L in enumerate(lines) if len({level[p] for p in L})==1}
        for t in K:
            H = {p for p in U if level[p]==t}
            h = {p:q*len(at[p]&flat)+len(at[p])+q for p in H}
            b = {p:{dirs[i]:q*int(i in flat)-1 for i in at[p]&T} for p in H}
            def mixed(p,r):
                return sum(w*z for a,w in b[p].items() for c,z in b[r].items() if a!=c)
            def coloured(p,r):
                return (sum(w for a,w in b[p].items() if a in A)*
                        sum(z for c,z in b[r].items() if c not in A))
            diag = loss = S = Z = E = D = signed = edges = 0
            for x in starts:
                if level[x]==t:
                    continue
                row = [p for p,i in adj[x].items() if i in F and p in H]
                if not row:
                    continue
                z = Counter()
                for p in row:
                    z.update(b[p])
                    diag += mixed(p,p)
                E += sum(z.values())**2
                D += sum(v*v for v in z.values())
                signed += sum(v*(1 if a in A else -1) for a,v in z.items())**2
                for p,r in permutations(row,2):
                    if r in adj[p] or len(mids[p,r])!=1:
                        cases['adjacent' if r in adj[p] else 'repeated']+=1
                        loss += h[p]*h[r]
                        assert r in weights[adj[x][p]] or p in weights[adj[x][r]]
                    else:
                        edges += 1
                        S += mixed(p,r)
                        Z += coloured(p,r)
            oracle = [(p,r) for p,r in permutations(H,2) if r not in adj[p]
                      and len(mids[p,r])==1 for x in mids[p,r]
                      if x in starts and level[x]!=t and adj[x][p] in F and adj[x][r] in F]
            assert edges==len(oracle) and S==sum(mixed(p,r) for p,r in oracle)
            R = 0
            diag_upper = 0
            for i in F-flat:
                for p in lines[i]&H:
                    R += 2*h[p]*sum(k*h[r] for r,k in weights[i].items() if r in H)
                    diag_upper += (q-1)*h[p]**2
            induced = [(p,r,fixed[p,r]) for p,r in permutations(H,2) if (p,r) in fixed]
            outside_sum = sum(mixed(p,r) for p,r,x in induced if level[x]!=t)
            inner_sum = sum(mixed(p,r) for p,r,x in induced if level[x]==t)
            internal += sum(level[x]==t for p,r,x in induced)
            fixed_sum += inner_sum + outside_sum
            assert abs(E-D-outside_sum-diag)<=R
            negatives = sum(-w*z for p,r,x in induced if level[x]==t
                            for a,w in b[p].items() for c,z in b[r].items()
                            if a!=c and w*z<0)
            bound = sum(len(at[p]&flat)+len(at[r]&flat)
                        for p,r,x in induced if level[x]==t)
            assert negatives<=6*bound and inner_sum>=-negatives
            assert abs(E-D-S-diag)<=loss<=R
            assert abs(4*Z-E+signed)<=4*(diag_upper+R)
            total += S
            slices += 1
            cases['edges'] += edges
    assert total<=-q*q*score(F)
    assert internal==(q+1)*len(fixed)
    assert fixed_sum==-(q-1)*target
    print(f"GF({q}) H={slices} paths={dict(cases)} radial={score(F)} "
          f"sum(-S)={-total//(q*q)} triangles={sum(triangles.values())//3} fixed-edges={len(fixed)} internal={internal} q^2*deficit={(q-1)*target} OK")


if __name__=='__main__':
    for q in (3,4,5,7):
        check(q)
