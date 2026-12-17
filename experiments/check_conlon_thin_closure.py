"""Exact local counts on finite no-quadrilateral families, including a near pencil."""
from collections import Counter, defaultdict
from itertools import combinations
from lines_fq4 import LineSpace, greedy_search


def check(space, family, label):
    F = set(family)
    q = space.p
    n = space.n_points
    pts = space.line_pts
    join = {}
    adj = [dict() for _ in range(n)]
    for line, row in enumerate(pts):
        for x,y in combinations(row,2):
            join[x,y] = join[y,x] = line
            if line in F:
                adj[x][y] = adj[y][x] = line

    r = Counter()
    for x in range(n):
        for p,L in adj[x].items():
            for z,B in adj[p].items():
                if L!=B:
                    r[x,z]+=1
    # Split walks with >=3 bends according to their common first or last line.
    for x in range(n):
        first_pairs = set()
        last_pairs = set()
        for y in range(n):
            if r[x,y]<3:
                continue
            routes = [(L,adj[p][y]) for p,L in adj[x].items()
                      if y in adj[p] and adj[p][y]!=L]
            assert len(routes)==r[x,y]
            if len({L for L,B in routes})==1:
                for pair in routes:
                    assert pair not in first_pairs
                    first_pairs.add(pair)
            else:
                assert len({B for L,B in routes})==1
                for pair in combinations(sorted(L for L,B in routes),2):
                    last_pairs.add((pair,routes[0][1]))
        assert len({pair for pair,B in last_pairs})==len(last_pairs)

    stats = defaultdict(list)
    discarded = 0
    for x in range(n):
        for p,L in adj[x].items():
            for z,B in adj[p].items():
                if L==B:
                    continue
                for y,N in adj[z].items():
                    if y==x:
                        continue
                    M = join[x,y]
                    if len({M,L,B,N})!=4 or len({x,p,z,y})!=4:
                        continue
                    assert M not in F
                    if max(r[x,z],r[p,y])>2:
                        discarded+=1
                        continue
                    stats[M].append((L,B,N,x,p,z,y))
    for M,rows in stats.items():
        mult = Counter(tuple(sorted(row[:3])) for row in rows)
        assert max(mult.values())<=6
        assert max(Counter((B,x,y) for L,B,N,x,p,z,y in rows).values())<=6
        for i in range(3):
            assert max(Counter(row[i] for row in rows).values())<=(6 if i==1 else 2)*q*q
        for i,j in combinations(range(3),2):
            assert max(Counter((row[i],row[j]) for row in rows).values())<=2*q
    print(f'{label} F_{q}^{space.dim} lines={len(F)} max_bends={max(r.values())} '
          f'closures={sum(map(len,stats.values()))} discarded={discarded} targets={len(stats)}')
    return discarded


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for q,dim in [(2,4),(3,4),(5,3)]:
        space=LineSpace.build(q,dim)
        for seed in (1,12):
            _,family=greedy_search(space,trials=1,seed=seed)
            check(space,family,'greedy')
    # Six lines through 0 in one plane, one transversal and one out-of-plane line.
    family=[i for i,(base,d) in enumerate(space.lines)
            if (base==(0,0,0) and d[-1]==0) or
               (base==(1,0,0) and d==(0,1,0)) or
               (base==(0,0,0) and d==(0,0,1))]
    assert check(space,family,'pencil')>0
