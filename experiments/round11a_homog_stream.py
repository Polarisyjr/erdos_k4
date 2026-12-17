# Round 11a: exhaustive max of alpha(G_O) over a homogeneous family at q = 7, streaming progress.
#   fam = "h":   alpha = h(a)               (h(0)=h(1)=0, first nonzero of h(2..) equal to 1)
#   fam = "hQ":  alpha = h(a) + (b^2 - ae)  (h(0)=h(1)=0)
#   fam = "he":  alpha = h(a) + e           (h(0)=h(1)=0)
# Usage: python round11a_homog_stream.py q fam nproc
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import Geometry, mis_exact, check_independent  # noqa: E402
from round11a_homog import table  # noqa: E402
_G = None
def _init(q):
    global _G
    _G = Geometry(q)
def _solve(args):
    f, c, c2 = args
    T = table(_G, np.array(f), c, c2)
    (g, t), = _G.collision_data(T, which=[0])
    val, opt, ch = mis_exact(_G.nV, g, time_limit=300, workers=1)
    return f, val, opt and check_independent(g, ch)
if __name__ == "__main__":
    q, fam, nproc = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
    c, c2 = {"h": (0, 0), "hQ": (1, 0), "he": (0, 1)}[fam]
    fs = []
    for rest in itertools.product(range(q), repeat=q - 2):
        if fam == "h":
            nz = [v for v in rest if v]
            if nz and nz[0] != 1:
                continue
        fs.append((0, 0) + rest)
    t0 = time.time(); best = (None, -1); allok = True; done = 0; hist = {}
    with Pool(nproc, initializer=_init, initargs=(q,)) as P:
        for f, val, ok in P.imap_unordered(_solve, [(f, c, c2) for f in fs], chunksize=8):
            done += 1; allok &= ok; hist[val] = hist.get(val, 0) + 1
            if val > best[1]:
                best = (f, val)
            if done % 1000 == 0 or done == len(fs):
                nV = q * (q - 1) ** 2
                print(f"  q={q} fam={fam}: {done}/{len(fs)} done, exact&checked={allok}, max alpha(G_O)={best[1]} = "
                      f"{best[1] / (q - 1) ** 2:.3f}(q-1)^2 = {best[1] / nV:.3f}|V| at h={list(best[0])} [{time.time() - t0:.0f}s]", flush=True)
    print(f"  q={q} fam={fam}: FINAL histogram {dict(sorted(hist.items()))}", flush=True)
