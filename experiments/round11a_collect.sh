#!/bin/sh
# Round 11a: collect run logs into notes/checks/2026-12-17-round11a.txt
R=$(cd "$(dirname "$0")" && pwd)/round11a_runs; export R11A_R=$R
O=$(dirname "$0")/../notes/checks/2026-12-17-round11a.txt
{
echo "=== Round 11a checks (2026-12-17) — scripts experiments/round11a_*, raw logs experiments/round11a_runs/ ==="
echo; echo "--- C: exact CL, all base points (q=5,7), homogeneous/origin and q=9,11 ---"
/tmp/r11a_venv/bin/python - <<'PY'
import numpy as np, glob, os
R = os.environ.get("R11A_R")
for q in [5, 7]:
    nV = q * (q - 1) ** 2
    for f in sorted(glob.glob(f"{R}/cl_{q}_*.npz")):
        d = np.load(f); v = d["vals"]; e = d["ec"] + d["em"]
        print(f"  q={q} {os.path.basename(f)[5:-4]:24s} n_bp={len(v)} CL={v.mean():.2f} = {v.mean()/(q-1)**2:.3f}(q-1)^2 = {v.mean()/nV:.3f}|V|; "
              f"min/max alpha={v.min()}/{v.max()}; #alpha>=.75|V|={int((v>=.75*nV).sum())}; #e<=|V|/4={int((e<=nV/4).sum())}; "
              f"mean e/|V|={e.mean()/nV:.3f} (clique {d['ec'].mean()/nV:.3f}); CV(e)={e.std()/max(e.mean(),1e-9):.3f}")
PY
cat $R/cl9.log $R/cl9_pencil.log $R/cl11_homog.log 2>/dev/null
echo; echo "--- C2: q=9 random / alpha0 sampled base points (CP-SAT 240 s each; '<=' = not proven optimal) ---"; cat $R/sample9.log
echo; echo "--- M: alpha_1 = -ab per time slice ---"; cat $R/xslice_mab_9.log $R/xslice_mab_11.log
echo; echo "--- A: global annealing, exact re-evaluation ---"; cat $R/cl5_adv.log $R/cl7_adv.log
for f in $R/anneal_*.log; do echo "  $(basename $f): $(head -n1 $f | cut -c1-80) ... $(tail -n1 $f)"; done
echo; echo "--- H: homogeneous class ---"; cat $R/homog_*.log
echo; echo "--- I: identity, flat-star dimension, trace formula ---"; cat $R/identity.log $R/trace.log
echo; echo "--- E: empty local graphs ---"; cat $R/empty.log $R/e1_7.log 2>/dev/null
echo; echo "--- P: coupled pair graph (q=5) ---"; cat $R/pairgraph5.log
} > "$O"
echo written "$O"
