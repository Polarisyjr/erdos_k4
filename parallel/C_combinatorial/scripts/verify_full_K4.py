# Independent K^4 verification of a full labelling found by ls2_test.py:
# realise it as a global alpha (other lines random), check with round11a_core that NO quadrilateral of F_alpha
# passes through the origin (all q lifts), that b0 = s^2 is an arc, and that every star point P has an arc star.
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from local_model import Local, EXP
sys.path.insert(0, EXP)
from round11a_core import Geometry

q = int(sys.argv[1]); f = sys.argv[2]
lam = np.load(f)
L = Local(q); F = L.F
b0 = np.array([s * s % q for s in range(q)])
rng = np.random.default_rng(7)
T = rng.integers(0, q, size=(q, q, q))
for s in range(q):
    T[s, 0, 0] = b0[s]
for (u, r) in L.cliques:
    for s in range(q):
        m = (s - r * F.inv[u]) % q
        B = (b0[s] - r * lam[L.vid(u, r, s)]) % q
        T[m, r, (-r * u) % q] = B
# retained edges in the label model
print("label-model retained edges:", len(L.retained_edges(b0, lam)))
G = Geometry(q)
(groups, types), = G.collision_data(T, which=[0])
print("K^4: collision groups (= quadrilaterals through origin lifts):", len(groups))

def collinear3(pts):
    for (a1, c1), (a2, c2), (a3, c3) in itertools.combinations(pts, 3):
        if ((a2 - a1) * (c3 - c1) - (a3 - a1) * (c2 - c1)) % q == 0:
            return True
    return False
print("origin star b0=s^2 has 3 collinear:", collinear3([(s, b0[s]) for s in range(q)]))
bad = 0
for u in range(1, q):
    for s in range(q):
        pts = []
        for a in range(q):
            b = (s - a) * u % q
            e = (-b * u) % q
            pts.append((a, T[a, b, e]))
        bad += collinear3(pts)
print("star points P with 3 collinear lines in their star:", bad, "of", q * (q - 1))
# also: stars of ALL Wenger points (global alpha has random elsewhere) - not required
