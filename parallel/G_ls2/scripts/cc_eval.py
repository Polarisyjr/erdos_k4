# re-evaluate saved CC search results: size, conflicts (recomputed from scratch), max collinear per column
import sys, glob, re, numpy as np
for fn in sorted(glob.glob("checks/cc_best_q*_L*_s*.npy"), key=lambda s: [int(t) for t in re.findall(r'\d+', s)]):
    q, L, sd = map(int, re.findall(r'q(\d+)_L(\d+)_s(\d+)', fn)[0])
    tau = np.load(fn); inv = [0] + [pow(a, q - 2, q) for a in range(1, q)]
    cl = [(x, R) for x in range(1, q) for R in range(1, q)]
    P = [(cl[i][0], cl[i][1], int(tau[i])) for i in range(len(cl)) if tau[i] >= 0]
    bad = 0
    for i in range(len(P)):
        x, R, t = P[i]
        for j in range(i + 1, len(P)):
            x2, R2, t2 = P[j]
            if x == x2 or R == R2 or (x * inv[R] - x2 * inv[R2]) % q == 0: continue
            if ((R2 - R) * (t2 - t) + (x2 - x) ** 2 * (x + x2)) % q == 0: bad += 1
    mc = 0; colsz = []
    for x in range(1, q):
        pts = [(R, t) for (xx, R, t) in P if xx == x]; colsz.append(len(pts))
        for i in range(len(pts)):
            cnt = {}
            for j in range(len(pts)):
                if j != i:
                    s = (pts[j][1] - pts[i][1]) * inv[(pts[j][0] - pts[i][0]) % q] % q
                    cnt[s] = cnt.get(s, 0) + 1
            if cnt: mc = max(mc, max(cnt.values()) + 1)
    dens = len(P) / len(cl)
    print(f"q={q:3d} cap={L:3d}: density={dens:.3f} (density*sqrt(q)={dens*q**0.5:.2f}) conflicts={bad} max-collinear/column={mc} mean column={np.mean(colsz):.1f}")
