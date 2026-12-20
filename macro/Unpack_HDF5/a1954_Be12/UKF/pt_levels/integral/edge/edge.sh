#!/bin/bash
# Lower-edge test of the triton gate (2026-12-21): gate + GENFIT the two strips just below the gate's low-dE/dx edge
# (strip88: ratio 0.88 -> gate edge, strip83: 0.83 -> 0.88, ratio = sqrt(dE/dx) / (0.86 x triton Bethe line)),
# then refit at theta > 10 with the NEW templates: base, +strip88, +strip88+strip83, and each strip alone.
cd ~/a1954_Be12_reco_int || exit 1; export D=$PWD R=$HOME/fair_install/ATTPCROOTv2-OpenKF
while pgrep -f '[s]im_int.sh|[r]efit.sh' > /dev/null; do sleep 60; done; echo "$(date +%H:%M) start"
[ "$(ls ana/csv/sim_*_intsim.csv 2>/dev/null | wc -l)" = 17 ] || { echo "NO NEW TEMPLATES"; exit 1; }
set +u; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
one(){ r=$1; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt)
 for s in strip88 strip83; do g=$D/edge/$s.json; F=$D/edge/fit_$s; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && continue
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$F/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$g\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  [ -s $F/${r}_genfit.root ] && grep -q "Done" $L && touch $F/$r.ok || echo "FAIL $r $s"; done; }
export -f one; ls run_*_reco.root | sed 's/_reco.root//' | xargs -P 4 -I{} bash -c 'one {}'
for s in strip88 strip83; do echo "$s ok $(ls edge/fit_$s/*.ok | wc -l)/75"; done
cd ana; for s in strip88 strip83; do root -l -b -q "dm.C(\"$D/edge/fit_$s/\",\"$s.root\")" 2>&1 | tail -1
 root -l -b -q -e "TFile f(\"$s.root\"); auto*t=(TTree*)f.Get(\"t\"); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"$s.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1; done
PY=~/Spyral/venv/bin/python; $PY - <<'P'
import numpy as np, mkcsv
x0=mkcsv.get('t')[0]; a=mkcsv.get('strip88')[0]; b=mkcsv.get('strip83')[0]
for n,x in (('e88',np.r_[x0,a]),('e83',np.r_[x0,a,b]),('s88',a),('s83',b)): np.savetxt(f'csv/data_intsim_{n}.csv',x,delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
W=[("g.s.",-.6,.6),("3.37",2.7,4),("~6",5.6,6.8),("7.5",7.25,8),("9.5",9.25,10),("10-12",10,12)]
print("theta 10-42, KE 10-30        n | "+" ".join(f"{w[0]:>5s}" for w in W))
for n,x in (('triton gate',x0),('strip 0.88-edge',a),('strip 0.83-0.88',b)):
    s=(x[:,1]>10)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30); e=x[s,0]; print(f"{n:22s} {s.sum():5d} | "+" ".join(f"{((e>l)&(e<h)).sum():5d}" for _,l,h in W))
P
for n in e88 e83 s88 s83; do for f in csv/sim_*_intsim.csv; do ln -sfn $(basename $f) ${f/_intsim/_intsim_$n}; done; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat > jobs_edge.txt <<'J'
intsim --th 10 --out E_base.json
intsim_e88 --th 10 --out E_e88.json
intsim_e83 --th 10 --out E_e83.json
intsim_e88 --th 10 --bg csv/data_int_he.csv --out E_e88_bg.json
intsim_e83 --th 10 --bg csv/data_int_he.csv --out E_e83_bg.json
intsim_s88 --th 10 --out E_s88.json
intsim_s83 --th 10 --out E_s83.json
J
xargs -a jobs_edge.txt -P 4 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
for f in E_*.log; do echo "## $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5|He-side|flat) |without" $f; done
echo "EDGE TEST DONE $(date +%H:%M)"
