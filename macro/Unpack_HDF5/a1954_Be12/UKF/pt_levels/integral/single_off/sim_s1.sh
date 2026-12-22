#!/bin/bash
# 12Be(p,t) sim templates, HDBSCAN AllowSingleCluster OFF (2026-12-22, copy of sim_int.sh: single cluster off, v2 gate, paths). Reuses the generated+filtered chunks.
#  1 reco: float-tau PSA (as the data), HDBSCAN        2 calibrate: sim triton sqrt(dE/dx) scale -> data units
#  3 gate: triton_12Be_int.json, GENFIT (data call, zPad 1000 = truth frame), ana_sim truth join   4 hadd gs/3.368 chunks
set -u; D=$HOME/a1954_Be12_sim_s1; NP=${1:-7}; R=$HOME/fair_install/ATTPCROOTv2-OpenKF; H=$R/macro/Simulation/ATTPC/12Be_pt; P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
set +u; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; set -u; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export D H P GATE=$HOME/a1954_Be12_reco_int/triton_12Be_int_v2.json PAR=ATTPC.a1954_Be12_sim.par
L(){ for f in ~/a1954_Be12_pt_exgrid/chunks/EX*.root ~/a1954_Be12_pt_sim/chunks/pt_*_c?.root; do echo "$(basename $f .root) $f"; done; }; export -f L
# chunk -> Ex
ex(){ case $1 in EX*) echo "$(echo ${1#EX} | sed 's/^0*//;s/^$/0/') / 1000" | bc -l;; pt_gs*) echo 0;; pt_ex3368*) echo 3.368;; esac; }; export -f ex
reco(){ n=$1; f=$2; [ -e $D/reco/$n.ok ] && return; cd $H; nice root -b -q -l "run_reco_Be12pt.C(\"$f\",\"$D/reco/${n}_reco.root\",\"$PAR\",\"hdbscan\",20,20,8,0,30.0,\"mover\",-1.0,500.0,kFALSE,kFALSE,10,-1,0.1,kFALSE)" > $D/logs/${n}_reco.log 2>&1
  grep -q "sim reco done" $D/logs/${n}_reco.log && grep -q "float-tau" $D/logs/${n}_reco.log && grep -q "single 0" $D/logs/${n}_reco.log && touch $D/reco/$n.ok && echo "$(date +%H:%M) reco ok $n" || echo "$(date +%H:%M) RECO FAIL $n"; }
gate(){ n=$1; f=$2; k=$(cat $D/xscale.txt); cd $H; G=$D/gated/
  nice root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/${n}_reco.root\",\"$G\",\"$n\",\"pid\",\"$GATE\",30,0.6,4,kTRUE,$k)" > $D/logs/${n}_gate.log 2>&1
  nice root -b -q -l "$P/fitGenfit_Be12.C(\"$n\",-1,\"$G\",\"\",\"$G\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $D/logs/${n}_genfit.log 2>&1
  nice root -b -q -l "ana_sim_Be12pt.C(\"$f\",\"$G\",\"$n\",\"genfit\",$(ex $n),\"$D/ana/${n}_genfit.root\")" > $D/logs/${n}_ana.log 2>&1
  grep -q "reactions" $D/logs/${n}_ana.log && ! grep -q WARNING $D/logs/${n}_ana.log && echo "$(date +%H:%M) ok $n: $(grep -o 'truth tritons inside.*' $D/logs/${n}_gate.log) | $(grep -o 'chi2/ndf<5.*%)' $D/logs/${n}_ana.log)" || echo "$(date +%H:%M) FAIL $n"; }
export -f reco gate
L | xargs -P $NP -L1 bash -c 'reco "$@"' _
[ "$(ls $D/reco/*.ok | wc -l)" = 23 ] || { echo "RECO INCOMPLETE"; exit 1; }
# calibration: unscaled pass over every reco file, truth tritons -> median sqrt(dE/dx)/triton line at Brho 1.4-2.2
L | xargs -P $NP -L1 bash -c 'cd $H; nice root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/$1_reco.root\",\"$D/calib/\",\"$1\",\"pid\",\"$GATE\",30,0.6,4,kTRUE,1.0)" > $D/logs/$1_calib.log 2>&1' _
nice ~/Spyral/venv/bin/python $D/calib.py > $D/calib.log 2>&1 || { echo "CALIB FAIL"; cat $D/calib.log; exit 1; }; cat $D/calib.log
L | xargs -P $NP -L1 bash -c 'gate "$@"' _
for s in pt_gs pt_ex3368; do hadd -f $D/ana/${s}_genfit.root $D/ana/${s}_c?_genfit.root > /dev/null; done
echo "SIM INT DONE $(date +%H:%M)"
