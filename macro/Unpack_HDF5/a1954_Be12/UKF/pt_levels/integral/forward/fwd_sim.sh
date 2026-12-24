#!/bin/bash
# forward-angle 12Be(p,t) templates (theta_cm 2-26 only): generate, filter, reco (float tau), embed in real hosts (mode 1, own tritons), v2 gate, GENFIT, truth join. Same calls as ex_grid_Be12pt.sh, sim_int.sh and runemb.sh.
export D=$HOME/a1954_Be12_sim_fwd NP=${1:-7} NGEN=${2:-1600}; source ~/spyral_be12/embed/env.sh; mkdir -p $D/{gen,chunks,reco0,reco,gated,ana,logs}; cp ~/a1954_Be12_sim_emb/xscale.txt $D/
export R H=$R/macro/Simulation/ATTPC/12Be_pt P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline E=$HOME/spyral_be12/embed GATE=$HOME/a1954_Be12_reco_int/triton_12Be_int_v2.json EMBINC=$ROOT_INCLUDE_PATH
one(){ T=$1; x=$2; s=$3; W=$D/gen/$T; mkdir -p $W/data; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include; [ -e $D/$T.done ] && return
  (cd $W && nice root -b -q -l "$H/Be12_pt_sim.C($NGEN,2.,26.,\"TGeant4\",-28.5,\"./data/s.root\",$x,$s)" > $D/logs/${T}_gen.log 2>&1); grep -q 'Macro finished' $D/logs/${T}_gen.log || { echo "GEN FAIL $T"; return; }
  cd $H; nice root -b -q -l "filter_reactions_Be12pt.C(\"$W/data/s.root\",\"$D/chunks/$T.root\")" > $D/logs/${T}_filt.log 2>&1; grep -q 'reaction events' $D/logs/${T}_filt.log || { echo "FILTER FAIL $T"; return; }
  nice root -b -q -l "run_reco_Be12pt.C(\"$D/chunks/$T.root\",\"$D/reco0/${T}_reco.root\",\"ATTPC.a1954_Be12_sim.par\",\"hdbscan\",20,20,8,0,30.0,\"mover\",-1.0,500.0,kFALSE,kFALSE,10,-1,0.1)" > $D/logs/${T}_reco.log 2>&1; grep -q "sim reco done" $D/logs/${T}_reco.log && grep -q "float-tau" $D/logs/${T}_reco.log || { echo "RECO FAIL $T"; return; }
  cd $E; ROOT_INCLUDE_PATH=$EMBINC nice root -l -b -q load_embed.C -e "embed(\"$D/reco0/${T}_reco.root\",\"$D/chunks/$T.root\",\"$D/reco/${T}_reco.root\",$x,1,$s,\"hosts\",false)" > $D/logs/${T}_embed.log 2>&1; grep -q "EMBED OK" $D/logs/${T}_embed.log || { echo "EMBED FAIL $T"; return; }
  cd $H; nice root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/${T}_reco.root\",\"$D/gated/\",\"$T\",\"pid\",\"$GATE\",30,0.6,4,kTRUE,$(cat $D/xscale.txt))" > $D/logs/${T}_gate.log 2>&1
  nice root -b -q -l "$P/fitGenfit_Be12.C(\"$T\",-1,\"$D/gated/\",\"\",\"$D/gated/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $D/logs/${T}_genfit.log 2>&1
  nice root -b -q -l "ana_sim_Be12pt.C(\"$D/chunks/$T.root\",\"$D/gated/\",\"$T\",\"genfit\",$x,\"$D/ana/${T}_genfit.root\")" > $D/logs/${T}_ana.log 2>&1
  grep -q reactions $D/logs/${T}_ana.log && ! grep -q WARNING $D/logs/${T}_ana.log && touch $D/$T.done && rm -f $W/data/s.root && echo "$(date +%H:%M) ok $T $(grep -o 'EMBED OK.*' $D/logs/${T}_embed.log) | $(grep -o 'reactions.*%)' $D/logs/${T}_ana.log)" || echo "ANA FAIL $T"; }
export -f one; k=41000; for x in 0 3.368 6.0 7.542 7.371 9.56 7.0 8.0 8.5 9.0 10.0 10.5 11.0 11.5 12.0 13.0 14.0; do k=$((k+1)); echo "EX$(printf %05.0f $(echo "$x*1000"|bc)) $x $k"; done | xargs -P $NP -L1 bash -c 'one "$@"' _
echo "FWD DONE $(date +%H:%M) $(ls $D/*.done | wc -l)/17"
