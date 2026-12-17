"""Referee A: check Sec.1 block structure. For a pair of times (t,u), join the time-t point and
time-u point of every line of F_alpha; if (1) holds the bipartite graph should be q^2 disjoint K_{q,q}."""
import sys
from gf import GF

def comps(K, alpha, t, u):
    q = K.q; A, M = K.add, K.mul
    parent = {}
    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    edges = 0
    for a in range(q):
        for b in range(q):
            for e in range(q):
                al = alpha(K, a, b, e)
                for d in range(q):
                    pt = ('L', A[M[a, t], b], A[M[al, t], d], A[M[b, t], e])
                    pu = ('R', A[M[a, u], b], A[M[al, u], d], A[M[b, u], e])
                    parent[find(pt)] = find(pu); edges += 1
    sizes = {}
    for x in list(parent):
        r = find(x); sizes[r] = sizes.get(r, 0) + 1
    return sorted(set(sizes.values())), len(sizes)

if __name__ == "__main__":
    for q in (5, 7, 9):
        K = GF(q); A, M = K.add, K.mul
        tests = {
            "ab (B=1,A=0): t+u=0": (lambda K, a, b, e: K.mul[a, b], 1, K.neg[1]),
            "b^2-ae+c a^2, 2c=1 square: P=1-(t-u)^2, t-u=1": (lambda K, a, b, e: K.add[K.sub(K.mul[b, b], K.mul[a, e]), K.mul[K.inv[2], K.mul[a, a]]], 0, 1),
            "a^2+e (P=2, test fails), t=0,u=1": (lambda K, a, b, e: K.add[K.mul[a, a], e], 0, 1),
            "2ab+b^2+3e (C!=0)": None,
        }
        for name, val in tests.items():
            if val is None: continue
            f, t, u = val
            sz, nc = comps(K, f, t, u)
            print(f"q={q} {name}: component sizes {sz}, #components {nc} (expect [2q]={2*q} and q^2={q*q} if (1) holds)")
