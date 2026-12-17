"""Referee E: K^4 check of the half-density counterexample to LS (conlon_c_review_half.md §1).
alpha = a^2 - (b^2/e)^2 if b e != 0, else a^2.  At the origin the star label is b0(s)=s^2 and the
second-line label equals s^2 - 2rs/u, i.e. lambda = 2s/u.  U = vertices with u in a half-set T
(one representative of each {u,-u}).  Check: no edge of G_X (built from K^4 far points, both
clique and four-time edges) inside U, and |U| = |V|/2."""
import sys
from gf import GF
from local_k4 import build_local

class Half:
    def __init__(self, K): self.K = K
    def ev(self, a, b, e):
        K = self.K
        base = K.m(a, a)
        if b and e:
            w = K.d(K.m(b, b), e)
            return K.s(base, K.m(w, w))
        return base

for q in map(int, sys.argv[1:]):
    K = GF(q)
    T, seen = [], set()
    for u in range(1, q):
        if u not in seen:
            T.append(u); seen.update({u, int(K.neg[u])})
    al = Half(K)
    verts, idx, edges, badq = build_local(al, (0, 0, 0, 0))
    inU = [v[0] in T for v in verts]
    inside = sum(1 for (i, j, two) in edges if inU[i] and inU[j])
    # also check label: B(v) = alpha(second line) vs s^2 - 2 r s / u
    print(f'q={q}: |V|={len(verts)} |U|={sum(inU)} (ratio {sum(inU)/len(verts):.3f}); edges of G_X total={len(edges)} '
          f'(two-time {sum(1 for e in edges if e[2])}); edges inside U = {inside}; degenerate quads={badq}', flush=True)
