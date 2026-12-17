# Heuristic (exploration only) clique-level search for the clique-constant quadratic-star problem CC:
# b0=s^2, lambda=2s/u+tau(x,R) (x=1/u, R=1/(ur)); cliques (x,R); cliques a,b conflict iff matched
# (x!=x', R!=R', x/R!=x'/R') and (R'-R)(tau'-tau) = -(x'-x)^2 (x+x').
# Column x = fold star table (same for all s up to the affine shift 2sx): points (R,tau) in K^2.
# Cap L = max number of points of a column on one line (L=q: no cap; L=2: arcs).
import sys, time, numpy as np
q = int(sys.argv[1]); L = int(sys.argv[2]); secs = float(sys.argv[3]); seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rng = np.random.default_rng(seed)
inv = [0] + [pow(a, q - 2, q) for a in range(1, q)]
cl = [(x, R) for x in range(1, q) for R in range(1, q)]; N = len(cl)
X = np.array([c[0] for c in cl]); Rr = np.array([c[1] for c in cl])
Xa, Xb = X[:, None], X[None, :]; Ra, Rb = Rr[:, None], Rr[None, :]
invv = np.array(inv)
match = (Xa != Xb) & (Ra != Rb) & ((Xa * invv[Ra] - Xb * invv[Rb]) % q != 0)
kap = (-(Xb - Xa) ** 2 * (Xa + Xb)) % q
f = (kap * invv[(Rb - Ra) % q]) % q
tau = -np.ones(N, np.int64)
col = {x: [] for x in range(1, q)}
def collinear_ok(a, v):
    x, R = cl[a]
    pts = [(cl[b][1], tau[b]) for b in col[x] if b != a]
    if len(pts) < L: return True
    cnt = {}
    for (R2, t2) in pts:
        s = (t2 - v) * inv[(R2 - R) % q] % q
        cnt[s] = cnt.get(s, 0) + 1
        if cnt[s] + 1 > L: return False
    return True
best = 0; bestt = None; t0 = time.time(); it = 0
while time.time() - t0 < secs:
    it += 1
    a = int(rng.integers(N))
    pres = np.where((tau >= 0) & match[a])[0]
    vals = (tau[pres] - f[a, pres]) % q
    h = np.bincount(vals, minlength=q)
    order = rng.permutation(q); order = order[np.argsort(h[order], kind='stable')]
    for v in order:
        if h[v] > 1: break
        if not collinear_ok(a, v): continue
        if h[v] == 1:
            if tau[a] >= 0 or rng.random() > 0.3: break
            b = int(pres[vals == v][0]); col[cl[b][0]].remove(b); tau[b] = -1
        if tau[a] < 0: col[cl[a][0]].append(a)
        tau[a] = v
        break
    n = int((tau >= 0).sum())
    if n > best: best = n; bestt = tau.copy()
# verify and measure
pres = np.where(bestt >= 0)[0]; bad = 0
for i in pres:
    for j in pres:
        if i < j and match[i, j] and (bestt[j] - bestt[i] - f[i, j]) % q == 0: bad += 1
maxcol = 0
for x in range(1, q):
    pts = [(cl[b][1], bestt[b]) for b in pres if cl[b][0] == x]
    for i in range(len(pts)):
        cnt = {}
        for j in range(len(pts)):
            if j == i: continue
            s = (pts[j][1] - pts[i][1]) * inv[(pts[j][0] - pts[i][0]) % q] % q
            cnt[s] = cnt.get(s, 0) + 1
        if cnt: maxcol = max(maxcol, max(cnt.values()) + 1)
print(f"q={q} cap L={L} seed={seed}: best |C|={best} of {N} ({best/N:.3f}); conflicts={bad}; max collinear in a column={maxcol}; iters={it}")
np.save(f"checks/cc_best_q{q}_L{L}_s{seed}.npy", bestt)
