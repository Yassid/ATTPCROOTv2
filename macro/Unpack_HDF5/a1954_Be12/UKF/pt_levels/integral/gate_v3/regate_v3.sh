#!/bin/bash
# Apply a new triton gate to the baseline data and both embedded simulations. ./regate_v3.sh <gate json> <tag> [nproc]
# Outputs: reco_s1/fit_<tag>, sim_emb/{gated,ana}_<tag>, sim_embB/{gated,ana}_<tag>. Resumable, .ok holds the md5 of the gate.
export D=$HOME/a1954_Be12_reco_s1 R=$HOME/fair_install/ATTPCROOTv2-OpenKF G=$1 T=$2; [ -s "$G" ] && [ -n "$T" ] || exit 1; export MD=$(md5sum < $G)
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline H=$R/macro/Simulation/ATTPC/12Be_pt
data(){ r=$1; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); F=$D/fit_$T; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && [ "$(cat $F/$r.ok)" = "$MD $z" ] && return
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$F/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$G\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  grep -q "gated-proton events" $L || { echo "FAIL $r gate"; return; }
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  if [ -s $F/${r}_genfit.root ] && grep -q "Done" $L; then echo "$MD $z" > $F/$r.ok; echo "$(date +%H:%M) ok $r $(grep -o '[0-9]* gated-proton events, [0-9]* tracks' $L)"; else echo "FAIL $r fit"; fi; }
ex(){ case $1 in EX*) echo "$(echo ${1#EX} | sed 's/^0*//;s/^$/0/') / 1000" | bc -l;; pt_gs*) echo 0;; pt_ex3368*) echo 3.368;; esac; }
sim(){ S=$HOME/a1954_Be12_sim_$1; n=$2; f=$3; k=$(cat $S/xscale.txt); Gd=$S/gated_$T/; A=$S/ana_$T; mkdir -p $Gd $A; [ -e $A/$n.ok ] && [ "$(cat $A/$n.ok)" = "$MD" ] && return; cd $H
  nice root -b -q -l "gate_sim_Be12pt.C(\"$S/reco/${n}_reco.root\",\"$Gd\",\"$n\",\"pid\",\"$G\",30,0.6,4,kTRUE,$k)" > $S/logs/${n}_gate_$T.log 2>&1
  nice root -b -q -l "$P/fitGenfit_Be12.C(\"$n\",-1,\"$Gd\",\"\",\"$Gd\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $S/logs/${n}_genfit_$T.log 2>&1
  nice root -b -q -l "ana_sim_Be12pt.C(\"$f\",\"$Gd\",\"$n\",\"genfit\",$(ex $n),\"$A/${n}_genfit.root\")" > $S/logs/${n}_ana_$T.log 2>&1
  grep -q "reactions" $S/logs/${n}_ana_$T.log && ! grep -q WARNING $S/logs/${n}_ana_$T.log && echo "$MD" > $A/$n.ok && echo "$(date +%H:%M) $1 $n $(grep -o 'tritons inside.*' $S/logs/${n}_gate_$T.log)" || echo "FAIL $1 $n"; }
export -f data sim ex
R63=$(grep -v '^#' $R/macro/Unpack_HDF5/a1954_Be12/UKF/pt_levels/integral/runs_63.txt | tr -s ' \n' '\n' | grep . | while read r; do printf "run_%04d\n" $((10#$r)); done)
NP=${3:-7}; { for s in emb embB; do for f in ~/a1954_Be12_pt_exgrid/chunks/EX*.root ~/a1954_Be12_pt_sim/chunks/pt_*_c?.root; do echo "sim $s $(basename $f .root) $f"; done; done; } | xargs -P $((NP-3)) -L1 bash -c '"$@"' _ &
for r in $R63; do echo "data $r"; done | xargs -P 3 -L1 bash -c '"$@"' _; wait
for s in emb embB; do S=$HOME/a1954_Be12_sim_$s; for q in pt_gs pt_ex3368; do hadd -f $S/ana_$T/${q}_genfit.root $S/ana_$T/${q}_c?_genfit.root > /dev/null; done; done
echo "REGATE $T DONE $(date +%H:%M) data $(ls $D/fit_$T/*.ok | wc -l)/63 emb $(ls ~/a1954_Be12_sim_emb/ana_$T/*.ok | wc -l) embB $(ls ~/a1954_Be12_sim_embB/ana_$T/*.ok | wc -l)"
