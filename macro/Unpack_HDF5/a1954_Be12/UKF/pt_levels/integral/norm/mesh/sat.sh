#!/bin/bash
# digitization + reco with GET saturation (3660 ADC over baseline) and the beam hole at 20 mm (sX), control sat only with the 30 mm hole (cX)
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=~/fair_install/ATTPCROOTv2-OpenKF/build/include:$HOME/fair_install/FairRootInstall/include; export S=$HOME/a1954_Be12_pp/meshsim
one(){ v=$1; n=$2; hole=20.0; [ $v = c ] && hole=30.0; single=kFALSE; case $n in EX*) f=$HOME/a1954_Be12_pt_exgrid/chunks/$n.root;; pt*) f=$HOME/a1954_Be12_pt_sim/chunks/$n.root;; pp*) f=$HOME/a1954_Be12_pp/sim/chunks/$n.root; single=kTRUE;; esac; o=$S/sat/reco/$v$n; l=$S/sat/logs/$v$n; [ -e $o.ok ] && return
 nice root -b -q -l "$S/run_reco_sat.C(\"$f\",\"${o}_reco.root\",\"ATTPC.a1954_Be12_sim.par\",\"hdbscan\",20,20,8,0,$hole,\"mover\",-1.0,500.0,kFALSE,kFALSE,10,-1,0.1,$single,kFALSE,3660.0)" > $l.log 2>&1
 grep -q "^sim reco done" $l.log && grep -q "^ADC ceiling" $l.log || { echo "RECO FAIL $v$n"; return; }
 nice root -l -b -q "$S/trkq.C(\"${o}_reco.root\",\"$S/sat/w$v$n.txt\",\"\",1000000)" > ${l}_q.log 2>&1; grep -q "^TRKQ OK" ${l}_q.log && touch $o.ok && echo "$(date +%H:%M) ok $v$n" || echo "Q FAIL $v$n"; }
export -f one; printf '%s\n' "s EX06000" "s EX09560" "s EX07371" "c EX07371" "s EX11000" "s pt_gs_c0" "s pt_ex3368_c0" "s pp1" "s pp2" "s pp3" "s pp4" "s pp5" "s pp6" "s pp7" "s pp8" "s pp9" | xargs -P 6 -L1 bash -c 'one "$@"' _; echo "SAT DONE $(ls $S/sat/reco/*.ok | wc -l)"
