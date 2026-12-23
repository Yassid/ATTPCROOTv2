#!/bin/bash
# after the global-fit toys: goodness of fit of the 7.5 MeV shapes from toys with the BW templates (2 x 100 per shape)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PY=$HOME/Spyral/venv/bin/python; cd ~/a1954_Be12_reco_fb/ang_bw; mkdir -p cal
until [ -e ../ana_bw/toys/done ]; do sleep 10; done
for s in 1 2; do for c in "3-" "2+" "iso"; do echo "$c|$s"; done; done | xargs -P 6 -I{} sh -c 'a="{}"; c=${a%|*}; s=${a#*|}; nice $PY mix75.py emb emb n /dev/null 100 "$c" $s > "cal/$c.$s.log" 2>&1'
$PY - <<'P' > summary.txt
import glob,re,numpy as np
from scipy.stats import norm
q=float(re.search(r'without 9.5: q = ([0-9.]+)',open('../ana_bw/R_known.log').read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob('../ana_bw/toys/s*.log') for l in open(f) if l.startswith('TOY')]); n=(t>=q).sum(); p=n/len(t)
print(f'TOYS BW 9.5: q_obs {q}, {len(t)} toys, {n} at or above, p {p:.4f} +- {np.sqrt(n)/len(t):.4f} = {norm.isf(p) if n else float("inf"):.1f} sigma, min {t.min():.2f} max {t.max():.1f}')
for f in sorted(glob.glob('cal/*.log')): print(f, *[l.strip() for l in open(f) if 'MIX' in l])
P
echo done > cal/done
