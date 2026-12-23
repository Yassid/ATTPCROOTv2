#!/usr/bin/env bash
# Triton gate drawer on the baseline (single cluster off) trace-integral plane, reference gate dashed (default v2). Saves triton_12Be_int_v3.json, v2 is never touched.
# ./open_gate_v3.sh [points file] [reference gate json]   default: all 63 runs, v2
D=$HOME/a1954_Be12_reco_s1; P=${1:-$D/points_s1_mult.root}; REF=${2:-$HOME/a1954_Be12_reco_int/triton_12Be_int_v2.json}; [ -s "$P" ] || { echo "no $P yet"; exit 1; }
cd ~/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF || exit 1
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ../../../../build/config.sh >/dev/null 2>&1
setsid bash -c "tail -f /dev/null | root -l 'pid/gate_draw_Be12.C(\"$D/triton_12Be_int_v3.json\",\"$P\",\"\",\"\",70,3,500,800,false,155,true,1,3,\"$REF\",\"TRACE INTEGRAL\",0.86)'" >$D/logs/gate_draw_v3.log 2>&1 </dev/null &
