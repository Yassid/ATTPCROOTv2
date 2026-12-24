#!/bin/bash
# forward tritons (theta_cm 2-26, a1954_Be12_sim_fwd chunks) with GET saturation + 20 mm hole, then charge profile and track list
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=~/fair_install/ATTPCROOTv2-OpenKF/build/include:$HOME/fair_install/FairRootInstall/include; export S=$HOME/a1954_Be12_pp/meshsim
one(){ n=$1; o=$S/sat/reco/f$n; l=$S/sat/logs/f$n; [ -e $o.ok ] && return
 nice root -b -q -l "$S/run_reco_sat.C(\"$HOME/a1954_Be12_sim_fwd/chunks/$n.root\",\"${o}_reco.root\",\"ATTPC.a1954_Be12_sim.par\",\"hdbscan\",20,20,8,0,20.0,\"mover\",-1.0,500.0,kFALSE,kFALSE,10,-1,0.1,kFALSE,kFALSE,3660.0)" > $l.log 2>&1; grep -q "^sim reco done" $l.log && grep -q "^ADC ceiling" $l.log || { echo "RECO FAIL $n"; return; }
 nice root -l -b -q "$S/trkq.C(\"${o}_reco.root\",\"$S/sat/wf$n.txt\",\"\",1000000)" 2>&1 | grep -q "^TRKQ OK" || { echo "Q FAIL $n"; return; }
 nice root -l -b -q "$S/profall.C(\"${o}_reco.root\",\"$S/sat/pf$n.txt\",\"\",0)" 2>&1 | grep -q "^PROF OK" && touch $o.ok && echo "$(date +%H:%M) ok $n" || echo "P FAIL $n"; }
export -f one; printf '%s\n' EX03368 EX06000 EX07371 EX07542 EX09560 EX08000 | xargs -P 6 -I{} bash -c 'one {}'; echo "FWD SAT DONE $(ls $S/sat/reco/f*.ok | wc -l)"
