#!/bin/bash
# 12Be(p,p) elastic, theta_cm 10-100, protons embedded in the same real hosts as the (p,t) templates (mode 1) and alone (mode 0); same chain as fwd_sim.sh
export D=$HOME/a1954_Be12_pp/sim NGEN=${2:-1600}; source ~/spyral_be12/embed/env.sh; mkdir -p $D/{gen,chunks,reco0,reco,gated,ana,logs}
export R H=$R/macro/Simulation/ATTPC/12Be_pt P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline E=$HOME/a1954_Be12_pp/embed GATE=$HOME/a1954_Be12_pp/proton_loose.json XS=$(cat ~/a1954_Be12_sim_emb/xscale.txt) EMBINC=$ROOT_INCLUDE_PATH
one(){ T=pp$1; s=$((52000+$1)); W=$D/gen/$T; mkdir -p $W/data; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include; [ -e $D/$T.done ] && return
  (cd $W && nice root -b -q -l "$H/Be12_pt_sim.C($NGEN,10.,100.,\"TGeant4\",-28.5,\"./data/s.root\",0.0,$s,159.5,\"pp\")" > $D/logs/${T}_gen.log 2>&1); grep -q 'Macro finished' $D/logs/${T}_gen.log || { echo "GEN FAIL $T"; return; }
  cd $H; nice root -b -q -l "filter_reactions_Be12pt.C(\"$W/data/s.root\",\"$D/chunks/$T.root\",2212)" > $D/logs/${T}_filt.log 2>&1; grep -q 'reaction events' $D/logs/${T}_filt.log || { echo "FILTER FAIL"; return; }
  nice root -b -q -l "run_reco_Be12pt.C(\"$D/chunks/$T.root\",\"$D/reco0/${T}_reco.root\",\"ATTPC.a1954_Be12_sim.par\",\"hdbscan\",20,20,8,0,30.0,\"mover\",-1.0,500.0,kFALSE,kFALSE,10,-1,0.1)" > $D/logs/${T}_reco.log 2>&1; grep -q "sim reco done" $D/logs/${T}_reco.log || { echo "RECO FAIL $T"; return; }
  for m in 1 0; do N=${T}_m$m; cd $E; ROOT_INCLUDE_PATH=$EMBINC nice root -l -b -q load_embed.C -e "embed(\"$D/reco0/${T}_reco.root\",\"$D/chunks/$T.root\",\"$D/reco/${N}_reco.root\",0,$m,$s,\"/home/yassid/spyral_be12/embed/hosts\",false)" > $D/logs/${N}_embed.log 2>&1; grep -q "EMBED OK" $D/logs/${N}_embed.log || { echo "EMBED FAIL $N"; return; }
   cd $H; nice root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/${N}_reco.root\",\"$D/gated/\",\"$N\",\"pid\",\"$GATE\",30,0.6,4,kTRUE,$XS)" > $D/logs/${N}_gate.log 2>&1
   nice root -b -q -l "$P/fitGenfit_Be12.C(\"$N\",-1,\"$D/gated/\",\"\",\"$D/gated/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"proton\",\"ATTPC_H600torr\")" > $D/logs/${N}_genfit.log 2>&1
   nice root -b -q -l "$HOME/a1954_Be12_pp/ana_pp.C(\"$D/chunks/$T.root\",\"$D/gated/\",\"$N\",\"$D/ana/${N}.root\")" > $D/logs/${N}_ana.log 2>&1; echo "$(date +%H:%M) $N $(grep -o 'EMBED OK.*' $D/logs/${N}_embed.log) $(grep -E 'reactions|WARNING' $D/logs/${N}_ana.log)"; done; touch $D/$T.done; }
export -f one; seq 1 9 | xargs -P 3 -I{} bash -c 'one {}'; echo "SIM DONE $(ls $D/*.done | wc -l)"
