"""Host-free statistics of a line family in AG(4,p): is there any 'surface host' structure on which the
transport maps T_ac would be single-valued and dense?
 - direction-class sizes; per class, max #lines in one hyperplane containing the direction
 - meeting sets E_ab: distribution of |E_ab| over direction pairs, weighted by intersecting pairs
 - for each direction pair (a,c) the meeting relation a-lines x c-lines: is it a partial matching?
Families: random dense, records (cpsat pools), greedy maximal, plus a K_q F_alpha subfamily for contrast."""
import sys, random, itertools, collections
import numpy as np
sys.path.insert(0, '/mnt/raid0/Jirong/icml/erdos-girth-k4/parallel/F_p4/scripts')
from fam import read_family, unpid, norm_dir, all_lines

def line_dir(p, L):
    P = unpid(p, L[0]); Q = unpid(p, L[1])
    return norm_dir(p, [(Q[i]-P[i]) % p for i in range(4)])

def analyse(p, lines, label):
    dirs = collections.defaultdict(list)
    for L in lines: dirs[line_dir(p, L)].append(L)
    sizes = sorted((len(v) for v in dirs.values()), reverse=True)
    n = len(lines)
    # hyperplane concentration per class: max over hyperplanes H containing direction a of #lines in H
    def hyp_conc(d, Ls):
        best = 0
        # hyperplanes containing direction d: normals n with n.d = 0 (projective, q^2+q+1), offset by a point
        pts = [unpid(p, L[0]) for L in Ls]
        normals = set()
        for nv in itertools.product(range(p), repeat=4):
            if any(nv) and sum(a*b for a, b in zip(nv, d)) % p == 0:
                normals.add(norm_dir(p, nv))
        for nv in normals:
            c = collections.Counter(sum(a*b for a, b in zip(nv, P)) % p for P in pts)
            best = max(best, max(c.values()))
        return best
    top = sorted(dirs.items(), key=lambda kv: -len(kv[1]))[:8]
    hc = [(len(Ls), hyp_conc(d, Ls)) for d, Ls in top]
    # meeting sets
    ptlines = collections.defaultdict(list)
    for idx, L in enumerate(lines):
        for x in L: ptlines[x].append(idx)
    ldir = [line_dir(p, L) for L in lines]
    E = collections.Counter()
    for x, ls in ptlines.items():
        for i, j in itertools.combinations(ls, 2):
            a, b = sorted((ldir[i], ldir[j]))
            E[(a, b)] += 1
    I = sum(E.values())
    Ehist = collections.Counter(E.values())
    w_ge = {t: sum(v for v in E.values() if v >= t) / max(I, 1) for t in (2, 3, p, 2*p)}
    # meeting relation between classes: max degree of an a-line toward a single class c
    maxdeg = 0
    for idx, L in enumerate(lines):
        c = collections.Counter()
        for x in L:
            for j in ptlines[x]:
                if j != idx: c[ldir[j]] += 1
        if c: maxdeg = max(maxdeg, max(c.values()))
    print(f"[{label}] p={p} lines={n} ({n/p**4:.3f} q^4) dirs_used={len(dirs)}/{p**3+p**2+p+1} "
          f"class sizes top={sizes[:6]} median={sizes[len(sizes)//2]} | top-class (size, max in one hyperplane)={hc} | "
          f"intersecting pairs I={I}, dir-pairs with E>0: {len(E)}, max|E_ab|={max(E.values()) if E else 0}, "
          f"frac of I in pairs with |E_ab|>=t: {w_ge} | max #c-lines met by one a-line={maxdeg}", flush=True)

if __name__ == "__main__":
    rng = random.Random(0)
    base = '/mnt/raid0/Jirong/icml/erdos-girth-k4/parallel/'
    for path, lab in [(base+'D_counterexample/checks/q5_cpsat_pool.txt', 'record q5'),
                      (base+'D_counterexample/checks/q7_cpsat_pool.txt', 'record q7'),
                      (base+'F_p4/checks/fams/g_all_q7_s1.txt', 'greedy-maximal q7'),
                      (base+'F_p4/checks/fams/g_hostA_A_q7_s1.txt', 'greedy in type-A complex q7')]:
        q, L = read_family(path); analyse(q, L, lab)
    for p in (5, 7):
        allL = all_lines(p)
        sub = rng.sample(allL, p**4 // 2)
        analyse(p, sub, f'random 0.5q^4 lines')
