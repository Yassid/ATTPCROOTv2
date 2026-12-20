#!/bin/bash
# new templates -> global fits (same jobs as ana/run_ana.sh, chain intsim) and the old-template numbers beside them
cd ~/a1954_Be12_reco_int/ana; PY=~/Spyral/venv/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
$PY ~/a1954_Be12_sim_int/export.py || exit 1; [ "$(ls csv/sim_*_intsim.csv | wc -l)" = 17 ] || { echo "EXPECTED 17 TEMPLATES"; exit 1; }
for v in intsim intsim_vz0; do :; done; ln -sfn data_int.csv csv/data_intsim.csv; ln -sfn data_int_vz0.csv csv/data_intsim_vz0.csv
for f in csv/sim_*_intsim.csv; do ln -sfn $(basename $f) ${f/_intsim/_intsim_vz0}; done
cat > jobs_sim.txt <<'J'
intsim --th 10 --out S_G_th10.json
intsim --th 10 --bg csv/data_int_he.csv --out S_B10_bg.json
intsim --th 10 --klo 16 --out S_H_th10_16.json
intsim_vz0 --th 10 --bg csv/data_int_he.csv --out S_E10_vz0bg.json
intsim --out S_A_base.json
J
xargs -a jobs_sim.txt -P 5 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
for f in S_*.log; do echo "## $f   (old templates: ${f#S_})"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5|9Be|6He|8Be|He-side|flat) |without" $f; echo "   old: $(grep -E 'without 9.5' ${f#S_})  $(grep -E '^  9.5 ' ${f#S_})"; done

# ADOPTED theta > 10 (Yassid 2026-12-20): toys for 9.5 with the NEW templates, 6 x 100 (KE 10-30) + 2 x 100 (KE 16-30)
mkdir -p toys_sim; { for s in 1 2 3 4 5 6; do echo "toys_sim/th10_s$s.log intsim --th 10 --only 9.5 --toys 100 --seed $s"; done; for s in 7 8; do echo "toys_sim/th10ke16_s$s.log intsim --th 10 --klo 16 --only 9.5 --toys 100 --seed $s"; done; } | xargs -P 8 -L1 sh -c 'o=$1; shift; nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FAILED $o"' _
$PY - <<'P'
import glob,re,numpy as np
from scipy.stats import norm
for k,ref in (('th10','S_G_th10.log'),('th10ke16','S_H_th10_16.log')):
    q=float(re.search(r'without 9.5: q = ([0-9.]+)',open(ref).read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob(f'toys_sim/{k}_s*.log') for l in open(f) if l.startswith('TOY')])
    n=(t>=q).sum(); p=n/len(t); print(f"TOYS {k}: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.3f} +- {np.sqrt(max(n,1))/len(t):.3f} = {norm.isf(p) if p>0 else float('inf'):.1f} sigma")
P
