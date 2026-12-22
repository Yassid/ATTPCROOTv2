#!/bin/bash
# after prod_s1.sh: data ntuples + csv, simulation (single cluster off, v2 gate), templates, global fits, toys, fixed 9.56,
# angular distributions, comparison with the adopted production (single on). Same recipes as the v2 chain (~/a1954_Be12_v2/regate.sh).
M=$HOME/a1954_Be12_reco_s1; W=$HOME/fair_install/ATTPCROOTv2-OpenKF; PY=~/Spyral/venv/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until grep -q "PRODUCTION FINISHED" $M/prod.log 2>/dev/null; do sleep 300; done
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $W/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH="$W/build/include:$HOME/fair_install/FairRootInstall/include"
echo "$(date +%H:%M) production: $(tail -1 $M/prod.log)"
[ "$(ls $M/fit_t/*.ok | wc -l)" -ge 60 ] || { echo "TOO FEW FITS"; exit 1; }
cd $M/ana
for s in t he; do root -l -b -q "dm.C(\"$M/fit_$s/\",\"$s.root\")" 2>&1 | tail -1
 root -l -b -q -e "TFile f(\"$s.root\"); auto*t=(TTree*)f.Get(\"t\"); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"$s.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1; echo "$s rows $(wc -l < $s.txt)"; done
$PY mkcsv.py > mkcsv.log 2>&1 || { echo "MKCSV FAIL"; cat mkcsv.log; exit 1; }; ln -sfn data_int.csv csv/data_s1.csv
$PY - <<'P'
import numpy as np
a=np.loadtxt('csv/data_s1.csv',delimiter=',',skiprows=1); b=np.loadtxt('/home/yassid/a1954_Be12_reco_int/ana/csv/data_v2sim.csv',delimiter=',',skiprows=1)
W=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
for n,x in (("single ON (adopted)",b),("single OFF",a)):
    c=(x[:,1]>10)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30); e=x[c,0]; print(f"{n:20s} in cuts {c.sum():4d} "+" ".join(f"{w[0]} {((e>w[1])&(e<w[2])).sum():3d}" for w in W))
P
echo "$(date +%H:%M) simulation"; $HOME/a1954_Be12_sim_s1/sim_s1.sh 8 > $HOME/a1954_Be12_sim_s1/sim_s1.log 2>&1; tail -3 $HOME/a1954_Be12_sim_s1/sim_s1.log
grep -q "SIM INT DONE" $HOME/a1954_Be12_sim_s1/sim_s1.log || { echo "SIM FAIL"; exit 1; }
$PY $HOME/a1954_Be12_sim_s1/export.py || exit 1; [ "$(ls csv/sim_*_s1.csv | wc -l)" = 17 ] || { echo "EXPECTED 17 TEMPLATES"; exit 1; }
cat > jobs.txt <<'J'
s1 --th 10 --out S1_th10.json
s1 --th 10 --bg csv/data_int_he.csv --out S1_th10_bg.json
s1 --th 10 --klo 16 --out S1_th10_16.json
J
xargs -a jobs.txt -P 3 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
nice $PY gfit4.py s1 --th 10 --fix95 9.56 --out S1_fix956.json > S1_fix956.log 2>&1
for f in S1_*.log; do echo "## $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5|He-side) |without" $f; done
$PY -c "
import json; j=json.load(open('S1_th10.json')); c=j['comps']
with open('S1_th10.txt','w') as o:
    for i,d in enumerate(j['data']): print(j['lo']+(i+.5)*j['w'],d,sum(x[i] for x in c),sum(x[i] for x in c[5:]),*[c[k][i] for k in range(5)],file=o)"
root -l -b -q "gfplot_v2.C(\"$HOME/a1954_Be12_reco_int/ana/V_th10.txt\",\"S1_th10.txt\",\"global_fit_s1.png\")" > /dev/null 2>&1; cp global_fit_s1.png /mnt/c/Users/Yassid/Desktop/a1954_Be12/current/a1954_Be12_global_fit_single_off.png
mkdir -p toys; for s in 1 2 3 4 5 6; do echo "toys/s$s.log gfit3.py s1 --th 10 --only 9.5 --toys 100 --seed $s"; done | xargs -P 6 -L1 sh -c 'o=$1; shift; nice '$PY' "$@" > $o 2>&1 || echo "FAILED $o"' _
$PY -c "
import glob,re,numpy as np
from scipy.stats import norm
q=float(re.search(r'without 9.5: q = ([0-9.]+)',open('S1_th10.log').read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob('toys/s*.log') for l in open(f) if l.startswith('TOY')]); n=(t>=q).sum(); p=n/len(t)
print(f'TOYS s1: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} = {norm.isf(p) if p>0 else float(\"inf\"):.1f} sigma, max {t.max():.1f}')"
echo "$(date +%H:%M) angular"; cd $M/ang; $PY mkacc.py > mkacc.log 2>&1
$PY angfit_int.py s1 s1 n int_n.json > int_n.log 2>&1 & $PY angfit_int.py s1 s1 n,a,2n int_3.json > int_3.log 2>&1 & wait
for j in int_n.json int_3.json; do $PY j2ang.py $j > /dev/null; done; root -l -b -q pang.C > /dev/null 2>&1; grep -E "===|shape" int_n.log
for f in angdist_int_log angdist_int_log_3ps fits_int_n fits_int_3; do cp $f.png /mnt/c/Users/Yassid/Desktop/a1954_Be12/current/a1954_Be12_single_off_$f.png 2>/dev/null; done
echo "CHAIN S1 DONE $(date +%H:%M)"
