#!/bin/bash
# after chain_ms3.sh: strip88 (0.88 of the triton line -> gate edge) on the ms3 production, then the KE<18 extension
# (tritons fall below the gate edge at low Brho, 2026-12-21) fitted with the ms3 templates, plus 9.5 toys.
M=$HOME/a1954_Be12_reco_ms3; R=$HOME/fair_install/ATTPCROOTv2-OpenKF; PY=~/Spyral/venv/bin/python; export M R OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until grep -q "CHAIN MS3 DONE" $M/chain.log 2>/dev/null; do sleep 300; done; echo "$(date +%H:%M) start"
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
one(){ r=$1; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); g=$M/strip88.json; F=$M/fit_s88; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && return
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$M/in_links/\",\"$F/in/\",\"$M/${r}_reco.root\",500,800,1050,1250,2.85,\"$g\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  [ -s $F/${r}_genfit.root ] && grep -q "Done" $L && touch $F/$r.ok || echo "FAIL $r s88"; }
export -f one; cd $M; ls run_*.done | sed 's/.done//' | xargs -P 7 -I{} bash -c 'one {}'
cd ana; root -l -b -q "dm.C(\"$M/fit_s88/\",\"s88.root\")" 2>&1 | tail -1
root -l -b -q -e "TFile f(\"s88.root\"); auto*t=(TTree*)f.Get(\"t\"); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"s88.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1
$PY -c "
import numpy as np, mkcsv
a=mkcsv.get('t')[0]; b=mkcsv.get('s88')[0]
np.savetxt('csv/data_intsim_k18.csv',np.r_[a,b[b[:,2]<18]],delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
np.savetxt('csv/data_intsim_e88.csv',np.r_[a,b],delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')"
for n in k18 e88; do for f in csv/sim_*_intsim.csv; do ln -sfn $(basename $f) ${f/_intsim/_intsim_$n}; done; done
nice $PY gfit3.py intsim_k18 --th 10 --out E_k18.json > E_k18.log 2>&1 & nice $PY gfit3.py intsim_e88 --th 10 --out E_e88.json > E_e88.log 2>&1 & wait
for f in E_k18.log E_e88.log; do echo "## $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5) |without" $f; done
mkdir -p toys_k18; for s in 1 2 3 4 5 6; do echo "toys_k18/s$s.log intsim_k18 --th 10 --only 9.5 --toys 100 --seed $s"; done | xargs -P 6 -L1 sh -c 'o=$1; shift; nice '$PY' gfit3.py "$@" > $o 2>&1' _
$PY -c "
import glob,re,numpy as np
from scipy.stats import norm
q=float(re.search(r'without 9.5: q = ([0-9.]+)',open('E_k18.log').read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob('toys_k18/s*.log') for l in open(f) if l.startswith('TOY')]); n=(t>=q).sum(); p=n/len(t)
print(f'TOYS k18: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} = {norm.isf(p) if p>0 else float(\"inf\"):.1f} sigma')"
echo "STRIP MS3 DONE $(date +%H:%M)"
