"""Tasks 2 and 3: crossing-collision statistics of the tangent-hyperplane quadric hosts and of the
type-A (linear complex) hosts, via the generic tool host_tool.analyze_host.

  python run_spectra.py selfcheck
  python run_spectra.py quadric <q,q,..> <hyp|ell> <random,zero,Bc,01> [--seeds 0,1,..]
  python run_spectra.py typeA   <q,q,..> <random,g_random,a^2+b^2,a*b,a^2,a^3+b^2,zero> [--seeds ..] [--origin keep|drop|both]

typeA: every line lies in the hyperplane v^perp through the origin; '--origin keep' keeps the q^2 lines
through the origin (one per direction), 'drop' removes them, 'both' (default) reports both.
"""
import sys
import numpy as np
from host_tool import analyze_host, selfcheck
from hosts import quadric_host, typeA_host, hyperplane_host


def opt(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def pair_label(cls, D, N, q):
    """label of a crossing {l, l'}: 0 if n_{v'}(v) = 0 ("tangent pair": the two classes are not in
    bijection, the lines lie in H_v ∩ H_v'), 1 if n_{v'}(v) != 0 ("transversal pair")."""
    def f(ci, cj):
        return ((D[cls[ci]] * N[cls[cj]]).sum(1) % q != 0).astype(np.int64)
    return f


LABELS = ['n_v\'(v)=0', 'n_v\'(v)!=0']


def row(r, tag):
    q = r['q']
    sd = 2 * np.sqrt(r['deg_mean']) if r['deg_mean'] > 0 else float('nan')
    return (f"{tag:34s} {r['lines']:6d} {r['lpp_min']:3d}/{r['lpp_max']:<4d} {r['quads']:10d} {r['crossings']:8d} "
            f"{r['deg_min']:5d}/{r['deg_mean']:8.2f}/{r['deg_max']:<5d} {r['isolated']:6d} {r['lam_min']:9.3f} {r['lam_max']:9.3f} "
            f"{r['hoffman']:7.4f} {r['hoffman']*q:6.3f} {-r['lam_min']/q:6.3f} {-r['lam_min']/sd:6.3f} {r['deg_mean']/q/q:6.3f} "
            f"{r['mu_min']:7.4f} {r['vol_hoffman']:7.4f}")


HEAD = (f"{'host':34s} {'lines':>6s} {'l/pt':>8s} {'quads':>10s} {'cross':>8s} {'deg min/mean/max':>20s} {'isol':>6s} "
        f"{'lam_min':>9s} {'lam_max':>9s} {'hoffman':>7s} {'hof*q':>6s} {'|lm|/q':>6s} {'|lm|/2sD':>6s} {'D/q^2':>6s} {'mu_min':>7s} {'volHof':>7s}")

mode = sys.argv[1]
rows = []
if mode == 'selfcheck':
    ok = True
    for q, kind, k_of in [(3, 'hyp', 'random'), (3, 'hyp', 'zero'), (3, 'ell', 'random'), (5, 'hyp', 'random'),
                          (5, 'hyp', 'zero'), (5, 'ell', 'random')]:
        D, N, ks = quadric_host(q, kind, k_of, seed=1)
        lines, _, _ = hyperplane_host(q, D, N, ks)
        ok &= selfcheck(lines, f'quadric {kind} q={q} k={k_of}')
    for q, kind in [(3, 'random'), (3, 'g_random'), (5, 'random'), (5, 'g_random'), (5, 'a^2+b^2'), (5, 'zero')]:
        for drop in (False, True):
            D, N, ks = typeA_host(q, kind, seed=1)
            lines, _, _ = hyperplane_host(q, D, N, ks, drop_origin_lines=drop)
            ok &= selfcheck(lines, f'typeA {kind} q={q} origin_lines={"dropped" if drop else "kept"}')
    print('ALL SELFCHECKS PASSED' if ok else 'SOME SELFCHECKS FAILED')
elif mode == 'quadric':
    qs = [int(s) for s in sys.argv[2].split(',')]
    kind = sys.argv[3]
    kofs = sys.argv[4].split(',')
    seeds = [int(s) for s in opt('--seeds', '0').split(',')]
    for q in qs:
        for k_of in kofs:
            for seed in (seeds if k_of != 'zero' else seeds[:1]):
                D, N, ks = quadric_host(q, kind, k_of, seed=seed)
                assert len(D) == ((q + 1) ** 2 if kind == 'hyp' else q * q + 1)
                lines, cls, _ = hyperplane_host(q, D, N, ks)
                assert len(lines) == len(D) * q * q
                tag = f'quadric {kind} q={q} k={k_of} seed={seed}'
                r = analyze_host(lines, name=tag + f' dirs={len(D)}', q=q, crossing_label=pair_label(cls, D, N, q), label_names=LABELS)
                rows.append(row(r, tag))
elif mode == 'typeA':
    qs = [int(s) for s in sys.argv[2].split(',')]
    kinds = sys.argv[3].split(',')
    seeds = [int(s) for s in opt('--seeds', '0').split(',')]
    origin = opt('--origin', 'both')
    structured = ('a^2+b^2', 'a*b', 'a^2', 'a^3+b^2', 'zero')
    for q in qs:
        for kind in kinds:
            for seed in (seeds[:1] if kind in structured else seeds):
                D, N, ks = typeA_host(q, kind, seed=seed)
                assert len(D) == q * q and len({tuple(v) for v in D.tolist()}) == q * q
                for drop in {'keep': [False], 'drop': [True], 'both': [False, True]}[origin]:
                    lines, cls, _ = hyperplane_host(q, D, N, ks, drop_origin_lines=drop)
                    assert len(lines) == q ** 4 - (q * q if drop else 0)
                    tag = f'typeA q={q} D={kind} s={seed} {"drop0" if drop else "keep0"}'
                    r = analyze_host(lines, name=tag, q=q, crossing_label=pair_label(cls, D, N, q), label_names=LABELS)
                    rows.append(row(r, tag))
if rows:
    print('\nSUMMARY TABLE  (l/pt = lines per covered point min/max; D = mean degree of C; |lm|/2sD = |lam_min|/(2 sqrt(D));\n   hoffman = -lam_min/(lam_max-lam_min); mu_min = min eigenvalue of D^-1/2 A D^-1/2; volHof = -mu_min/(1-mu_min))')
    print(HEAD)
    for s in rows:
        print(s)
