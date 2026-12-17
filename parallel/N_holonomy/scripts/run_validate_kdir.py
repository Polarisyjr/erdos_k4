"""Task 1 validation: generic host tool vs the Fourier block code (kdir_collision_spectrum.py)
on the host L(a,b,d,e) = {(x, a x+b, alpha(a,b) x+d, b x+e)}, looping over ALL xi in K^2.

usage: python run_validate_kdir.py 5,7 [--ref]     (--ref: also run the pure-Python reference, q=5 only)
"""
import sys, time
import numpy as np
from kdir_collision_spectrum import build, block
from host_tool import analyze_host, reference_analyze
from hosts import kdir_lines, kdir_as_hyperplane_host, hyperplane_host

qs = [int(s) for s in sys.argv[1].split(',')]
use_ref = '--ref' in sys.argv
allok = True
for q in qs:
    rng = np.random.default_rng(1000 + q)
    a = np.repeat(np.arange(q), q)
    for name, al in [('random', rng.integers(0, q, q * q)), ('a^2', (a * a) % q)]:
        # --- Fourier side, all q^2 frequencies
        T, rows, cols, t1, t2 = build(q, al)
        fspec = []
        per_xi = {}
        for x1 in range(q):
            for x2 in range(q):
                M = block(q, T, rows, cols, t1, t2, (x1, x2)).toarray()
                assert abs(M - M.conj().T).max() < 1e-12
                w = np.linalg.eigvalsh(M)
                per_xi[(x1, x2)] = (w[0], w[-1])
                fspec.append(w)
        fspec = np.sort(np.concatenate(fspec))
        f_min = min(v[0] for v in per_xi.values()); f_max = max(v[1] for v in per_xi.values())
        xi_min = min(per_xi, key=lambda k: per_xi[k][0]); xi_max = max(per_xi, key=lambda k: per_xi[k][1])
        f_quads = len(rows) // 8 * q * q
        f_deg = len(rows) / 2 / T
        print(f'q={q} alpha={name}: FOURIER types={T} crossings={T*q*q} quads={f_quads} mean deg={f_deg:.4f} '
              f'lam_min={f_min:.6f} at xi={xi_min}  lam_max={f_max:.6f} at xi={xi_max}', flush=True)
        # --- generic side
        lines = kdir_lines(q, al)
        full = (T * q * q <= 7000)
        r = analyze_host(lines, name=f'kdir q={q} alpha={name}', q=q, full=full)
        checks = {
            'lines=q^4': r['lines'] == q ** 4,
            'crossings': r['crossings'] == T * q * q,
            'quads': r['quads'] == f_quads,
            'mean degree': abs(r['deg_mean'] - f_deg) < 1e-9,
            'lam_min': abs(r['lam_min'] - f_min) < 1e-4,
            'lam_max': abs(r['lam_max'] - f_max) < 1e-4,
        }
        if full:
            checks['full spectrum (all %d eigenvalues)' % len(fspec)] = \
                len(fspec) == len(r['spectrum']) and abs(fspec - r['spectrum']).max() < 1e-7
        # the same host through the hyperplane-host builder used for Tasks 2-4
        D, N, ks = kdir_as_hyperplane_host(q, al)
        l2, _, _ = hyperplane_host(q, D, N, ks)
        checks['hyperplane_host builder gives same line set'] = \
            {tuple(sorted(x)) for x in lines.tolist()} == {tuple(sorted(x)) for x in l2.tolist()}
        if use_ref and q == 5:
            t0 = time.time()
            ref = reference_analyze(lines)
            checks['pure-Python reference: quads'] = ref['quads'] == r['quads']
            checks['pure-Python reference: crossings'] = ref['crossings'] == r['crossings']
            checks['pure-Python reference: full spectrum'] = abs(ref['spectrum'] - r['spectrum']).max() < 1e-7
            print(f'    reference took {time.time()-t0:.0f}s')
        print(f'    generic lam_min={r["lam_min"]:.6f} fourier lam_min={f_min:.6f} diff={abs(r["lam_min"]-f_min):.2e}; '
              f'generic lam_max={r["lam_max"]:.6f} fourier lam_max={f_max:.6f} diff={abs(r["lam_max"]-f_max):.2e}')
        for k, v in checks.items():
            print(f'    CHECK {k}: {"PASS" if v else "FAIL"}')
            allok &= bool(v)
print('ALL CHECKS PASSED' if allok else 'SOME CHECKS FAILED')
