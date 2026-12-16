"""Check the quadratic parameter-line decomposition from actual points."""
from collections import defaultdict
from itertools import combinations, product
from random import Random
from verify_b3_local import field


def check(q):
    add, mul = field(q)
    r = range(q)
    rng = Random(77 + q)
    neg = [next(y for y in r if add(x, y) == 0) for x in r]
    sub = lambda x, y: add(x, neg[y])
    sq = lambda x: mul(x, x)
    twice = lambda x: add(x, x)
    params = list(product(r, repeat=4))
    tests = [(0, 0, 0, 0, 1, 1), (0, 0, 0, 0, 1, 0)]
    tests += [tuple(rng.choices(r, k=6)) for _ in range(2)]
    edge_count = squares = accepted = 0
    for p0, pa, pk, paa, pak, pkk in tests:
        def f(a, k):
            return add(p0, add(mul(a, add(pa, mul(paa,a))),
                               mul(k, add(pk, add(mul(pak,a),mul(pkk,k))))))

        by_point = defaultdict(list)
        groups = defaultdict(lambda: defaultdict(dict))
        for i, (a,k,u,e) in enumerate(params):
            b = f(a,k)
            for x in r:
                y = add(mul(a,x),u)
                z = add(mul(sq(a),x),add(twice(mul(a,u)),k))
                by_point[x,y,z,add(mul(b,x),e)].append(i)
            for t in r:
                k0 = sub(k,mul(t,a))
                B = add(add(pa,mul(pk,t)),mul(k0,add(pak,twice(mul(t,pkk)))))
                C = add(paa,add(mul(pak,t),mul(pkk,sq(t))))
                assert b == add(f(0,k0),mul(a,add(B,mul(C,a))))
                j = sub(sub(e,mul(B,u)),mul(mul(C,a),add(twice(u),t)))
                bucket = groups[t,k0,j][u]
                assert a not in bucket
                bucket[a] = i
        meet = {}
        for point, labels in by_point.items():
            for i, j in combinations(labels, 2):
                assert (i,j) not in meet
                meet[i,j] = point
        edge_count += len(meet)
        def key(i, j):
            return (min(i,j), max(i,j))
        predicted = set()
        for (t,k0,j), parts in groups.items():
            for u, lhs in parts.items():
                v = neg[add(t,u)]
                if v < u:
                    continue
                rhs = parts[v]
                if u == v:
                    records = combinations(lhs.values(),2)
                else:
                    records = ((i,j) for a,i in lhs.items() for c,j in rhs.items() if a != c)
                    if q >= 4:
                        corner = [meet[key(lhs[i],rhs[j])] for i in (0,1) for j in (2,3)]
                        assert len(set(corner)) == 4
                        squares += 1
                for i,j in records:
                    ij = key(i,j)
                    assert ij not in predicted
                    predicted.add(ij)
        assert predicted == meet.keys()

        # Greedy genuine C4-free family. Common points are allowed.
        adj = defaultdict(dict)
        kept = []
        sample = rng.sample(range(len(params)), min(300,len(params)))
        for i in sample:
            neighbors = {j:meet[key(i,j)] for j in kept if key(i,j) in meet}
            bad = any(len({neighbors[j],neighbors[k],adj[j][l],adj[k][l]}) == 4
                      for j,k in combinations(neighbors,2) for l in adj[j].keys() & adj[k].keys())
            if not bad:
                kept.append(i)
                for j,p in neighbors.items():
                    adj[i][j] = adj[j][i] = p
        accepted += len(kept)
        assert sum(map(len,adj.values())) <= 3*(q-1)*len(kept)
    print(f'q={q}: {edge_count} actual intersections, {squares} four-row squares, {accepted} greedy lines')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for size in (3,4,5,7,8,9):
        check(size)
