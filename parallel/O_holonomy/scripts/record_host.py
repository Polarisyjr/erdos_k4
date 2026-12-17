"""Extract the surface host of a small-q record (classes with lines spanning one hyperplane),
then classify the triangle holonomies of that host and test which host normals are in a pencil."""
import sys, random, collections, itertools
import numpy as np
sys.path.insert(0, '/mnt/raid0/Jirong/icml/erdos-girth-k4/parallel/F_p4/scripts')
from fam import read_family, unpid
from general_family import line_dir
from hosts import Host, rank_mod, norm_dir
from triangle_hol import tri, classify, mu_formula

def extract(p, lines, minsize):
    dirs = collections.defaultdict(list)
    for L in lines: dirs[line_dir(p, L)].append(L)
    D, N, K, sizes = [], [], [], []
    for d, Ls in dirs.items():
        if len(Ls) < minsize: continue
        pts = [unpid(p, L[0]) for L in Ls]
        best = None
        for nv in itertools.product(range(p), repeat=4):
            if not any(nv) or norm_dir(nv, p) != tuple(nv): continue
            if sum(a*b for a, b in zip(nv, d)) % p: continue
            c = collections.Counter(sum(a*b for a, b in zip(nv, P)) % p for P in pts)
            val, cnt = c.most_common(1)[0]
            if best is None or cnt > best[0]: best = (cnt, nv, val)
        if best[0] == len(Ls):
            D.append(d); N.append(best[1]); K.append(best[2]); sizes.append(len(Ls))
    return D, N, K, sizes

if __name__ == "__main__":
    base = '/mnt/raid0/Jirong/icml/erdos-girth-k4/parallel/D_counterexample/checks/'
    rng = random.Random(1)
    for f in ('q5_cpsat_pool.txt', 'q7_cpsat_pool.txt'):
        p, lines = read_family(base + f)
        D, N, K, sizes = extract(p, lines, p + 2)
        H = Host(p, D, N, K, f); H.all_T()
        rN = rank_mod(np.array(N), p)
        cnt = collections.Counter()
        for a, g, h in itertools.permutations(range(H.m), 3):
            M = tri(H, a, g, h)
            if M is None: cnt['nontransversal'] += 1; continue
            cnt[classify(M, p)[0]] += 1
        print(f"{f}: host classes={H.m} (lines covered {sum(sizes)}/{len(lines)}), rank of normal span={rN}, "
              f"triangle holonomy types={dict(cnt)}", flush=True)
