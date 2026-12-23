#!/bin/bash
# runemb.sh <outdir> <mode> <nproc>: embed all chunks, then gate + GENFIT + truth join exactly as sim_fb.sh
export D=$1 MODE=$2; NP=$3; export HD=${4:-hosts} OLD=${5:-false}; E=$HOME/spyral_be12/embed; cd $E; source env.sh; mkdir -p $D/{reco,gated,ana,logs}; cp $HOME/a1954_Be12_sim_fb/xscale.txt $D/
H=$R/macro/Simulation/ATTPC/12Be_pt; P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline; export E H P GATE=$HOME/a1954_Be12_reco_int/triton_12Be_int_v2.json
L(){ for f in ~/a1954_Be12_pt_exgrid/chunks/EX*.root ~/a1954_Be12_pt_sim/chunks/pt_*_c?.root; do echo "$(basename $f .root) $f"; done; }
ex(){ case $1 in EX*) echo "$(echo ${1#EX} | sed 's/^0*//;s/^$/0/') / 1000" | bc -l;; pt_gs*) echo 0;; pt_ex3368*) echo 3.368;; esac; }
one(){ n=$1; f=$2; x=$(ex $n); k=$(cat $D/xscale.txt); cd $E
  nice root -l -b -q load_embed.C -e "embed(\"$HOME/a1954_Be12_sim_int/reco/${n}_reco.root\",\"$f\",\"$D/reco/${n}_reco.root\",$x,$MODE,$(echo $n | cksum | cut -c1-6),\"$HD\",$OLD)" > $D/logs/${n}_embed.log 2>&1; grep -q "EMBED OK" $D/logs/${n}_embed.log || { echo "EMBED FAIL $n"; return; }
  cd $H; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
  nice root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/${n}_reco.root\",\"$D/gated/\",\"$n\",\"pid\",\"$GATE\",30,0.6,4,kTRUE,$k)" > $D/logs/${n}_gate.log 2>&1
  nice root -b -q -l "$P/fitGenfit_Be12.C(\"$n\",-1,\"$D/gated/\",\"\",\"$D/gated/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $D/logs/${n}_genfit.log 2>&1
  nice root -b -q -l "ana_sim_Be12pt.C(\"$f\",\"$D/gated/\",\"$n\",\"genfit\",$x,\"$D/ana/${n}_genfit.root\")" > $D/logs/${n}_ana.log 2>&1
  grep -q "reactions" $D/logs/${n}_ana.log && ! grep -q WARNING $D/logs/${n}_ana.log && echo "ok $n $(grep -o 'EMBED OK.*' $D/logs/${n}_embed.log) | $(grep -o 'tritons inside.*' $D/logs/${n}_gate.log) | $(grep -o 'chi2/ndf<5.*%)' $D/logs/${n}_ana.log)" || echo "FAIL $n"; }
export -f ex one; export R; L | xargs -P $NP -L1 bash -c 'one "$@"' _
for s in pt_gs pt_ex3368; do hadd -f $D/ana/${s}_genfit.root $D/ana/${s}_c?_genfit.root > /dev/null; done; echo "RUNEMB DONE $(date +%H:%M)"
