"""Compare actual four-line cycles to the matrix criterion, including char 2."""
from itertools import product, combinations
from random import Random
from verify_b3_local import field


def check(q):
    add, mul = field(q)
    K = range(q)
    neg = [next(y for y in K if add(x,y)==0) for x in K]
    inv = [0]+[next(y for y in K if mul(x,y)==1) for x in range(1,q)]
    sub = lambda a,b: add(a,neg[b])
    div = lambda a,b: mul(a,inv[b])
    rng = Random(908+q)
    rand = lambda: rng.randrange(q)
    attempts = classified = full_cycles = mask_checks = 0
    for _ in range(10):
        lam = rng.choice([l for l in K if l not in (0,1,neg[1])])
        dirs = range(1,q)
        off = [rand() for _ in K]
        def value(j, p, v, w, r):
            return sub(add(mul(mul(lam,p),mul(j,j)), r),mul(j,add(v,mul(lam,w))))
        def label(j, p, v, w, r):
            return sub(add(mul(p,mul(j,j)), r),mul(j,add(v,w)))
        lines = {(j,h):set() for j in dirs for h in K}
        for p,v,r in product(K, repeat=3):
            for j in dirs:
                if value(j,p,v,v,r) == off[j]:
                    lines[j,label(j,p,v,v,r)].add((p,v,r))
        assert all(len(P)==q for P in lines.values())
        # Actual quadrilaterals are enumerated by pairs of opposite lines.
        cycles = set()
        for a,b in combinations(lines,2):
            mid = [m for m in lines if m!=a and m!=b
                   and lines[a]&lines[m] and lines[b]&lines[m]]
            for c,d in combinations(mid,2):
                pts = [(lines[h]&lines[g]) for h in (a,b) for g in (c,d)]
                if len(set.union(*pts))==4:
                    cycles.add(frozenset([a,b,c,d]))
        predicted = set()
        for p,v,w,r in product(K,repeat=4):
            if v==w:
                continue
            u, up = add(v,mul(lam,w)),add(w,mul(lam,v))
            assert u!=up
            left, right = [], []
            for j in dirs:
                f, ft = value(j,p,v,w,r), value(j,p,w,v,r)
                assert ft == add(f,mul(sub(w,v),sub(mul(lam,j),j)))
                g = sub(add(mul(mul(lam,p),j),div(r,j)),div(off[j],j))
                h = label(j,p,v,w,r)
                assert h == sub(add(mul(p,mul(j,j)),r),div(mul(j,add(u,up)),add(1,lam)))
                assert (f==off[j])==(g==u) and (ft==off[j])==(g==up)
                if f==off[j]:
                    left.append((j,h))
                if ft==off[j]:
                    right.append((j,h))
            attempts += 1
            for pair in combinations(left,2):
                for pair2 in combinations(right,2):
                    predicted.add(frozenset(pair+pair2))
        assert predicted == cycles
        classified += len(predicted)
        full_cycles += bool(cycles)
        for _ in range(30):
            keep = {a for a in lines if rand()<q//2}
            assert any(c <= keep for c in predicted) == any(c <= keep for c in cycles)
            mask_checks += 1
    print(f"q={q}: nonsymmetric matrices={attempts}, distinct cycle sets={classified}, "
          f"nonempty hosts={full_cycles}/10, masks={mask_checks}")
    return classified


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert sum(check(q) for q in (4,5,7,8,9)) > 0
