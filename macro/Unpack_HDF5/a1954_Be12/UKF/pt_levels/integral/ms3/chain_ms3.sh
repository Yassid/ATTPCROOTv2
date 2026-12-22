#!/bin/bash
# after prod_ms3.sh: data ntuples + csv, simulation with ms 3, templates, global fits, toys, fixed 9.56, angular distributions.
# Same recipes as ~/a1954_Be12_reco_int (ana/run_ana.sh, sim_int/refit.sh, ang/run_ana.sh), min samples 3 everywhere.
M=$HOME/a1954_Be12_reco_ms3; W=$HOME/fair_install/ATTPCROOTv2-OpenKF; PY=~/Spyral/venv/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until grep -q "PRODUCTION FINISHED" $M/prod.log; do sleep 300; done
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $W/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH="$W/build/include:$HOME/fair_install/FairRootInstall/include"
echo "$(date +%H:%M) production: $(tail -1 $M/prod.log)"
[ "$(ls $M/fit_t/*.ok | wc -l)" -ge 60 ] || { echo "TOO FEW FITS"; exit 1; }
cd $M/ana
for s in t he; do root -l -b -q "dm.C(\"$M/fit_$s/\",\"$s.root\")" 2>&1 | tail -1
 root -l -b -q -e "TFile f(\"$s.root\"); auto*t=(TTree*)f.Get(\"t\"); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"$s.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1; echo "$s rows $(wc -l < $s.txt)"; done
$PY mkcsv.py > mkcsv.log 2>&1 || { echo "MKCSV FAIL"; cat mkcsv.log; exit 1; }; cat mkcsv.log
echo "$(date +%H:%M) simulation"; $HOME/a1954_Be12_sim_ms3/sim_ms3.sh 7 > $HOME/a1954_Be12_sim_ms3/sim_ms3.log 2>&1; tail -3 $HOME/a1954_Be12_sim_ms3/sim_ms3.log
grep -q "SIM INT DONE" $HOME/a1954_Be12_sim_ms3/sim_ms3.log || { echo "SIM FAIL"; exit 1; }
$PY $HOME/a1954_Be12_sim_ms3/export.py || exit 1; [ "$(ls csv/sim_*_intsim.csv | wc -l)" = 17 ] || { echo "EXPECTED 17 TEMPLATES"; exit 1; }
ln -sfn data_int.csv csv/data_intsim.csv; ln -sfn data_int_vz0.csv csv/data_intsim_vz0.csv; for f in csv/sim_*_intsim.csv; do ln -sfn $(basename $f) ${f/_intsim/_intsim_vz0}; done
cat > jobs.txt <<'J'
intsim --th 10 --out S_G_th10.json
intsim --th 10 --bg csv/data_int_he.csv --out S_B10_bg.json
intsim --th 10 --klo 16 --out S_H_th10_16.json
intsim_vz0 --th 10 --bg csv/data_int_he.csv --out S_E10_vz0bg.json
intsim --out S_A_base.json
J
xargs -a jobs.txt -P 5 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
nice $PY gfit4.py intsim --th 10 --fix95 9.56 --out X_fix956.json > X_fix956.log 2>&1
for f in S_*.log X_*.log; do echo "## $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5|9Be|He-side|flat) |without" $f; done
{ for s in 1 2 3 4 5 6; do echo "toys_sim/th10_s$s.log gfit3.py intsim --th 10 --only 9.5 --toys 100 --seed $s"; done; echo "toys_sim/fix_s7.log gfit4.py intsim --th 10 --fix95 9.56 --only 9.5 --toys 100 --seed 7"; echo "toys_sim/fix_s8.log gfit4.py intsim --th 10 --fix95 9.56 --only 9.5 --toys 100 --seed 8"; } | xargs -P 8 -L1 sh -c 'o=$1; shift; nice '$PY' "$@" > $o 2>&1 || echo "FAILED $o"' _
$PY - <<'P'
import glob,re,numpy as np
from scipy.stats import norm
for k,ref in (('th10','S_G_th10.log'),('fix','X_fix956.log')):
    q=float(re.search(r'without 9.5: q = ([0-9.]+)',open(ref).read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob(f'toys_sim/{k}_s*.log') for l in open(f) if l.startswith('TOY')])
    n=(t>=q).sum(); p=n/len(t); print(f"TOYS {k}: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} = {norm.isf(p) if p>0 else float('inf'):.1f} sigma")
P
echo "$(date +%H:%M) angular"; cd $M/ang; $PY mkacc.py
$PY angfit_int.py int intsim n int_n.json > int_n.log 2>&1 & $PY angfit_int.py int intsim n,a,2n int_3.json > int_3.log 2>&1 & wait
for j in int_n.json int_3.json; do $PY j2ang.py $j > /dev/null; done; root -l -b -q pang.C > /dev/null 2>&1; grep -E "===|shape" int_n.log
echo "CHAIN MS3 DONE $(date +%H:%M)"
