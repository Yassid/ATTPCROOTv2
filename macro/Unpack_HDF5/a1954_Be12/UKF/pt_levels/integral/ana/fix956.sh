#!/bin/bash
# 9.5 MeV at the KNOWN 9.56 MeV 2+ (position fixed, no look-elsewhere), new templates, theta > 10; runs after the toys.
cd ~/a1954_Be12_reco_int/ana; PY=~/Spyral/venv/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while pgrep -f '[r]efit.sh' > /dev/null; do sleep 30; done; echo "$(date +%H:%M) start"
nice $PY gfit4.py intsim --th 10 --fix95 9.56 --out X_fix956.json > X_fix956.log 2>&1 &
nice $PY gfit4.py intsim --th 10 --klo 16 --fix95 9.56 --out X_fix956_16.json > X_fix956_16.log 2>&1 &
nice $PY gfit4.py intsim --th 10 --fix95 9.56 --bg csv/data_int_he.csv --out X_fix956_bg.json > X_fix956_bg.log 2>&1 & wait
grep -E "===|^  (7.5|9.5) |without 9.5" X_fix956*.log
mkdir -p toys_fix; { for s in 1 2 3 4 5 6; do echo "toys_fix/k10_s$s.log intsim --th 10 --fix95 9.56 --only 9.5 --toys 100 --seed $s"; done; for s in 7 8; do echo "toys_fix/k16_s$s.log intsim --th 10 --klo 16 --fix95 9.56 --only 9.5 --toys 100 --seed $s"; done; } | xargs -P 4 -L1 sh -c 'o=$1; shift; nice '$PY' gfit4.py "$@" > $o 2>&1 || echo "FAILED $o"' _
$PY - <<'P'
import glob,re,numpy as np
from scipy.stats import norm, chi2
for k,ref in (('k10','X_fix956.log'),('k16','X_fix956_16.log')):
    q=float(re.search(r'without 9.5: q = ([0-9.]+)',open(ref).read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob(f'toys_fix/{k}_s*.log') for l in open(f) if l.startswith('TOY')])
    n=(t>=q).sum(); p=n/len(t); pa=chi2.sf(q,1)/2
    print(f"FIXED 9.56 {k}: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} ({norm.isf(p) if p>0 else float('inf'):.1f} sigma) | asymptotic 1 dof half-chi2: p {pa:.4f} = {norm.isf(pa):.1f} sigma")
P
echo "FIX956 DONE $(date +%H:%M)"
