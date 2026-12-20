#!/usr/bin/env bash
# Triton gate drawer on the 75-run TRACE INTEGRAL plane, detached. Writes ~/a1954_Be12_reco_int/triton_12Be_int.json
D=$HOME/a1954_Be12_reco_int; cd ~/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF || exit 1
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ../../../../build/config.sh >/dev/null 2>&1
setsid bash -c "tail -f /dev/null | root -l 'pid/gate_draw_Be12.C(\"$D/triton_12Be_int.json\",\"$D/points_int_mult.root\",\"\",\"\",70,3,500,800,false,155,true,1,3,\"\",\"TRACE INTEGRAL\",0.86)'" >$D/logs/gate_draw_int.log 2>&1 </dev/null &
