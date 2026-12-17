"""Enumerate paths and check projected supports and label counts in small fields."""
from collections import defaultdict, Counter
from itertools import permutations, product, combinations
from cmath import exp, pi
from random import Random
from verify_b3_local import field

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def sample(q):
    K = range(q)
    add, mul = field(q)
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    plus = lambda x,y: tuple(map(add,x,y))
    scale = lambda t,x: tuple(mul(t,a) for a in x)
    rng = Random(828+q)
    vectors = list(product(K,repeat=4))
    dirs = [v for v in vectors if next((x for x in v if x),0)==1]
    lines = []
    def insert(O,v):
        A = frozenset(plus(O,scale(t,v)) for t in K)
        if A in lines:
            return
        near = [B for B in lines if A&B]
        for B,D in combinations(near,2):
            if A&B == A&D:
                continue
            if any(B!=C and C!=D and B&C and D&C and len((A&B)|(A&D)|(B&C)|(D&C))==4
                   for C in lines):
                return
        lines.append(A)
    zero = (0,)*4
    for v in dirs[:6]:
        insert(zero,v)
    insert(next(iter(lines[0]-{zero})),(0,0,0,1))
    for _ in range(48):
        insert(rng.choice(vectors),rng.choice(dirs))
    return lines, dirs, rng, plus, scale, neg


def check(q,method):
    K = range(q)
    add, mul = field(q)
    lines, dirs, rng, plus, scale, neg = sample(q)
    at = defaultdict(list)
    for i,L in enumerate(lines):
        for X in L:
            at[X].append(i)
    paths = defaultdict(lambda:defaultdict(list))
    for P,inc in at.items():
        for i,j in permutations(inc,2):
            for X,Y in product(lines[i]-{P},lines[j]-{P}):
                paths[X][Y].append((i,j))
    colors = [rng.randrange(2) for _ in lines]
    F,G = defaultdict(set),defaultdict(set)
    unique = defaultdict(dict)
    ambiguous = 0
    for X,row in paths.items():
        for Y,pairs in row.items():
            assert sorted(paths[Y][X])==sorted((j,i) for i,j in pairs)
            if len(pairs)==1:
                unique[X][Y] = pairs[0]
            else:
                ambiguous+=1
                assert all(i==s or j==t for (i,j),(s,t) in combinations(pairs,2))
            for i,j in pairs:
                if colors[i]!=colors[j]:
                    (G if colors[i] else F)[X].add(Y)
        assert not (F[X]&G[X])
    assert sum(map(len,F.values()))==sum(map(len,G.values()))
    chi = [(-1)**(t%2) if q==4 else exp(2j*pi*t/q) for t in K]
    phase = [[chi[mul(l,t)] for t in K] for l in K]
    total = Counter()
    # Select an independent direction at each X maximizing either imbalance or overlap.
    for X,row in list(paths.items()):
        best = -1
        for w in dirs:
            i = w.index(1)
            def label(Y):
                return plus(Y,scale(neg[Y[i]],w))
            f,g = Counter(map(label,F[X])),Counter(map(label,G[X]))
            score = sum((f[j]-g[j])**2 for j in f.keys()|g.keys())
            if method=='overlap':
                score = sum(f[j]*g[j] for j in f)
            if score>best:
                best = score
                chosen = w
                expected = sum(f[j]*g[j] for j in f)
        w = chosen
        i = w.index(1)
        shift = [sum(plus(Y,scale(t,w)) in G[X] for Y in F[X]) for t in K]
        assert shift[0]==0 and sum(shift)==expected
        total['projected']+=expected
        spec = 0j
        for l in range(1,q):
            s,r = defaultdict(complex),defaultdict(complex)
            for Y in F[X]:
                s[label(Y)] += phase[l][Y[i]]
            for Y in G[X]:
                r[label(Y)] += phase[l][Y[i]]
            spec += sum(z*r[j].conjugate() for j,z in s.items())
        assert abs(spec+expected)<1e-7
        cells = defaultdict(list)
        for Y,pair in unique[X].items():
            cells[label(Y)].append(pair)
        for pairs in cells.values():
            a,b = Counter(i for i,j in pairs),Counter(j for i,j in pairs)
            for idx,counts in enumerate([a,b]):
                assert sum(t*t for t in counts.values())==sum(u[idx]==v[idx] for u,v in product(pairs,repeat=2))
            assert sum(bool(set(u)&set(v)) for u,v in product(pairs,repeat=2)) <= sum(t*t for t in (a+b).values())
            total['unique']+=len(pairs)
    if method=='overlap':
        assert total['projected']>0
    print(f"GF({q}) maximize={method} lines={len(lines)} directions={len(dirs)} starts={len(paths)} "
          f"unique={total['unique']} ambiguous={ambiguous} red-blue={sum(map(len,F.values()))} "
          f"adaptive projected matches={total['projected']} exact=0")


if __name__ == '__main__':
    for q in (3,4,5):
        for method in ("imbalance","overlap"):
            check(q,method)
