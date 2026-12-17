# Large-p evaluation of the Gaussian-conjugation construction via difference set (FFT autocorrelation).
import numpy as np, sys, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from gauss import build, isprime
def V_fft(A, B, p):
    r = int(max(np.abs(A).max(), np.abs(B).max()))
    N = 4 * r + 3
    G = np.zeros((N, N)); G[A + r, B + r] = 1
    F = np.fft.rfft2(G); C = np.fft.irfft2(F * np.conj(F), s=(N, N))
    da, db = np.nonzero(C > 0.5)
    da = np.where(da > N // 2, da - N, da); db = np.where(db > N // 2, db - N, db)
    v = (da.astype(np.int64) ** 2 + db.astype(np.int64) ** 2) % p
    return np.unique(v[v != 0]).size
for p in [int(a) for a in sys.argv[1:]]:
    while not (isprime(p) and p % 4 == 1): p += 1
    for shape in ('disk', 'full'):
        A, B, x, y = build(p, shape); n = len(x); K = V_fft(A, B, p)
        print(f"p={p} {shape}: |D|/p={n/p:.3f} |V\\0|/p={K/p:.4f} |V|/|D|={K/n:.4f} |V|*sqrt(ln p)/p={K*math.sqrt(math.log(p))/p:.3f}", flush=True)
