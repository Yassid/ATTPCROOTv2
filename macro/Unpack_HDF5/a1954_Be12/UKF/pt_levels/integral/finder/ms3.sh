#!/bin/bash
# HDBSCAN min-samples test (2026-12-21): runs 216-218 re-reconstructed with min samples 3 (Spyral) instead of 8, join "mover" as production,
# everything else as reco_int.sh. Then triton gate + GENFIT (same calls as fit_int.sh), and the Spyral-track trace.
J=$HOME/a1954_Be12_ms3; R=$HOME/fair_install/ATTPCROOTv2-OpenKF; A=$HOME/a1954_Be12_reco_int; cd $J
set +u; source $HOME/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export J R A P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
reco(){ r=$1; cd $J; [ -e $r.done ] && return
 root -l -b -q "$P/unpackReco_Be12.C(\"$r\",0,false,\"$J/\",\"/mnt/h/a1954_remerged/\",false,false,\"multifit\",0,20,\"hdbscan\",20,3,-1,0.1,\"../../../a1954_Be12_dv/par/ATTPC.a1954_Be12_${r#run_}.par\",kTRUE,kTRUE,30,0.0,\"mover\")" > logs/$r.log 2>&1
 grep -q "Real time" logs/$r.log && grep -q "join mover" logs/$r.log && touch $r.done && echo "$(date +%H:%M) reco $r" || echo "RECO FAIL $r"; }
fit(){ r=$1; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); cd $J; ln -sfn $J/${r}_reco.root in_links/${r}_slim.root; ln -sfn $(readlink $A/in_links/${r}_FRIB.root) in_links/${r}_FRIB.root
 for s in t s88; do g=$A/triton_12Be_int.json; [ $s = s88 ] && g=$A/edge/strip88.json; F=$J/fit_$s; mkdir -p $F/in
  root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$J/in_links/\",\"$F/in/\",\"$J/${r}_reco.root\",500,800,1050,1250,2.85,\"$g\",0,200,800,1500,30,0.0,true)" > logs/${r}_$s.log 2>&1
  root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> logs/${r}_$s.log 2>&1
  echo "$(date +%H:%M) fit $r $s: $(grep -o '[0-9]* gated-proton events, [0-9]* tracks' logs/${r}_$s.log)"; done; }
export -f reco fit
printf "run_0216\nrun_0217\nrun_0218\n" | xargs -P 3 -I{} bash -c 'reco {}'
[ "$(ls *.done | wc -l)" = 3 ] || exit 1
printf "run_0216\nrun_0217\nrun_0218\n" | xargs -P 3 -I{} bash -c 'fit {}'
# event map (fitted chi2<5 tritons -> slim entry) for both productions, then trace the same Spyral tracks through the overlap production
mkdir -p map/slim; ln -sfn $J/in_links/run_0216_slim.root map/slim/; ln -sfn $J/in_links/run_0217_slim.root map/slim/; ln -sfn $J/in_links/run_0218_slim.root map/slim/; ln -sfn $J/fit_t map/fit
rm -f map_t.csv; for r in 216 217 218; do root -b -l -q "$HOME/spyral_be12/evmap.C($r,\"$J/map_t.csv\",\"$J/map/\")" 2>&1 | grep "^run"; done
TRB=$J/ TRMAP=$J/map_t.csv TRIN=/tmp/claude-1000/s/657620419175/scratchpad/lost/spyral_in_cuts.txt TROUT=$J/trace_ms3.txt root -l -b -q trace.C > /dev/null 2>&1; wc -l < trace_ms3.txt
echo "MS3 TEST DONE $(date +%H:%M)"
