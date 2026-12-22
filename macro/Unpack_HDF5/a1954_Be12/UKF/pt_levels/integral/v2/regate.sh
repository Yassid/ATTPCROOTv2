#!/bin/bash
# Yassid's v2 triton gate (2026-12-21: lower edge at 0.88 of the triton line below Brho 1.0) on both productions
# (int = min samples 8, ms3 = min samples 3) and on both simulations, then templates, global fits, 9.5 toys.
# Same calls as fit_int.sh / sim_int.sh gate(), outputs in <prod>/fit_v2 and <sim>/{gated_v2,ana_v2}.
V=$HOME/a1954_Be12_v2; R=$HOME/fair_install/ATTPCROOTv2-OpenKF; PY=~/Spyral/venv/bin/python; export V R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline H=$R/macro/Simulation/ATTPC/12Be_pt G=$V/gate_v2.json
data(){ D=$1; r=$2; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); F=$D/fit_v2; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && return
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$F/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$G\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  [ -s $F/${r}_genfit.root ] && grep -q "Done" $L && touch $F/$r.ok && echo "$(date +%H:%M) $(basename $D) $r $(grep -o '[0-9]* gated-proton events' $L)" || echo "FAIL $D $r"; }
ex(){ case $1 in EX*) echo "$(echo ${1#EX} | sed 's/^0*//;s/^$/0/') / 1000" | bc -l;; pt_gs*) echo 0;; pt_ex3368*) echo 3.368;; esac; }
sim(){ S=$1; n=$2; f=$3; k=$(cat $S/xscale.txt); Gd=$S/gated_v2/; mkdir -p $Gd $S/ana_v2; [ -e $S/ana_v2/$n.ok ] && return; cd $H
  nice root -b -q -l "gate_sim_Be12pt.C(\"$S/reco/${n}_reco.root\",\"$Gd\",\"$n\",\"pid\",\"$G\",30,0.6,4,kTRUE,$k)" > $S/logs/${n}_gate_v2.log 2>&1
  nice root -b -q -l "$P/fitGenfit_Be12.C(\"$n\",-1,\"$Gd\",\"\",\"$Gd\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $S/logs/${n}_genfit_v2.log 2>&1
  nice root -b -q -l "ana_sim_Be12pt.C(\"$f\",\"$Gd\",\"$n\",\"genfit\",$(ex $n),\"$S/ana_v2/${n}_genfit.root\")" > $S/logs/${n}_ana_v2.log 2>&1
  grep -q "reactions" $S/logs/${n}_ana_v2.log && touch $S/ana_v2/$n.ok && echo "$(date +%H:%M) $(basename $S) $n $(grep -o 'truth tritons inside.*' $S/logs/${n}_gate_v2.log)" || echo "FAIL $S $n"; }
export -f data sim ex
L(){ for f in ~/a1954_Be12_pt_exgrid/chunks/EX*.root ~/a1954_Be12_pt_sim/chunks/pt_*_c?.root; do echo "$(basename $f .root) $f"; done; }
R63=$(grep -v '^#' $R/macro/Unpack_HDF5/a1954_Be12/UKF/pt_levels/integral/runs_63.txt | tr -s ' \n' '\n' | grep . | while read r; do printf "run_%04d\n" $r; done)
{ for p in reco_int reco_ms3; do for r in $R63; do echo "data $HOME/a1954_Be12_$p $r"; done; done
  for s in sim_int sim_ms3; do L | while read n f; do echo "sim $HOME/a1954_Be12_$s $n $f"; done; done; } | xargs -P 8 -L1 bash -c '"$@"' _
for p in int ms3; do S=$HOME/a1954_Be12_sim_$p; for s in pt_gs pt_ex3368; do hadd -f $S/ana_v2/${s}_genfit.root $S/ana_v2/${s}_c?_genfit.root > /dev/null; done
  A=$HOME/a1954_Be12_reco_$p/ana; cd $A
  root -l -b -q "dm.C(\"$HOME/a1954_Be12_reco_$p/fit_v2/\",\"v2.root\")" 2>&1 | tail -1
  root -l -b -q -e "TFile f(\"v2.root\"); auto*t=(TTree*)f.Get(\"t\"); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"v2.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1
  $PY -c "
import numpy as np, mkcsv
x,d=mkcsv.get('v2'); R=set(list(range(142,160))+list(range(162,177))+list(range(195,225))); k=np.array([int(r) in R for r in d[:,0]])
np.savetxt('csv/data_v2sim.csv',x[k],delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')"
  sed -e "s#/ana/\*_genfit.root#/ana_v2/*_genfit.root#" -e "s#_intsim.csv#_v2sim.csv#" $S/export.py > $S/export_v2.py; [ $p = int ] && sed -i "s#a1954_Be12_reco_ms3#a1954_Be12_reco_int#" $S/export_v2.py
  $PY $S/export_v2.py > /dev/null; echo "$p templates $(ls csv/sim_*_v2sim.csv | wc -l)"
  for j in "--th 10 --out V_th10.json" "--th 10 --bg csv/data_int_he.csv --out V_th10_bg.json" "--th 10 --klo 16 --out V_th10_16.json"; do echo "$j"; done | xargs -P 3 -I{} sh -c 'o=$(echo "{}" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py v2sim {} > $o 2>&1 || echo "FIT FAILED $o"'
  nice $PY gfit4.py v2sim --th 10 --fix95 9.56 --out V_fix956.json > V_fix956.log 2>&1
  for f in V_*.log; do echo "## $p $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5|He-side) |without" $f; done
  mkdir -p toys_v2; for s in 1 2 3 4 5 6; do echo "toys_v2/s$s.log gfit3.py v2sim --th 10 --only 9.5 --toys 100 --seed $s"; done | xargs -P 6 -L1 sh -c 'o=$1; shift; nice '$PY' "$@" > $o 2>&1' _
  $PY -c "
import glob,re,numpy as np
from scipy.stats import norm
q=float(re.search(r'without 9.5: q = ([0-9.]+)',open('V_th10.log').read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob('toys_v2/s*.log') for l in open(f) if l.startswith('TOY')]); n=(t>=q).sum(); p=n/len(t)
print(f'TOYS $p v2: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} = {norm.isf(p) if p>0 else float(\"inf\"):.1f} sigma')"
done
echo "REGATE V2 DONE $(date +%H:%M)"
