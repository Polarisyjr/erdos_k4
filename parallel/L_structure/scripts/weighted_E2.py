import sys, random
from weighted_E import anneal, rvec, K_of
p = int(sys.argv[1]); eta = float(sys.argv[2]); steps = int(sys.argv[3])
for gamma in (0.0, 0.25, 0.5):
    if gamma == 0.0:
        # gamma=0 means threshold 0 -> K counts r<0 = nothing; use tiny threshold to emulate K_0
        pass
    g = gamma if gamma > 0 else 1e-9 * p / (eta * p) ** 2
    res = [anneal(p, eta, g, steps, s)[0] for s in range(2)]
    print(f"p={p} eta={eta} gamma={gamma}: annealed max K_gamma={res} sqrt(p)={p**0.5:.1f} thr={g*(eta*p)**2/p:.2f}", flush=True)
