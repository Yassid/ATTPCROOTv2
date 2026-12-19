#!/bin/bash
# Reconstruct the 12Be(p,p) tuning sample with each simtune par (gain x CoefT), HDBSCAN production.
REPO=/home/yassid/fair_install/ATTPCROOTv2-OpenKF; HERE=$REPO/macro/Simulation/ATTPC/12Be_pt
T=${T:-/home/yassid/a1954_Be12_pt_sim/tune}
source /home/yassid/fair_install/FairSoft/install/bin/thisroot.sh 2>/dev/null; source $REPO/build/config.sh >/dev/null 2>&1
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"
one(){ local tag=$1; cd $HERE; root -b -q -l "run_reco_Be12pt.C(\"$T/pp_el.root\",\"$T/pp_${tag}_reco.root\",\"ATTPC.a1954_Be12_simtune_${tag}.par\",\"hdbscan\")" > $T/pp_${tag}_reco.log 2>&1; echo "$tag exit $?"; }
export -f one; export HERE T
printf "%s\n" ${TAGS:-g65000_t0.006 g65000_t0.012 g130000_t0.006 g130000_t0.012 g260000_t0.006 g260000_t0.012} | xargs -P 6 -I{} bash -c 'one {}'
