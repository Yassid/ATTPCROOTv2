#!/bin/bash
# GENFIT+CATIMA fit of the 15C(d,d') simulation (macro/Simulation/ATTPC/C15_dd, gain 1.5e5) with EXACTLY the data
# production arguments (../fit_batch.sh, deuteron, no truncation), except: par file = the simulation's, gainMatch OFF
# (no run-wise dE/dx table for simulated events; the fit itself does not use dE/dx). Then dump_kine -> *_kin_d.root.
# usage: fit_sim.sh <tag e.g. ex00.00> [nEvents]
tag=$1; N=${2:--1}; H=/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d
IN=/home/yassid/Data/C15dd_sim/; OUT=/home/yassid/Data/C15dd_sim/fit/
source /home/yassid/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
export ROOT_INCLUDE_PATH="/home/yassid/fair_install/ATTPCROOTv2-OpenKF/build/include:/home/yassid/fair_install/FairRootInstall/include"
cd $H
root -b -q "$H/fitGenfit_C15d.C(\"$tag\", $N, \"$IN\", \"\", \"$OUT\", -2.85, 2, 5, \"\", 4.0, 5.0, 178.0, kTRUE, kTRUE, 1000010020, 2.01410178, 1, \"d\", \"_reco\", \"ATTPC_D300torr_v2_geomanager.root\", \"ATTPC.C15d_sim_g150000.par\", 6.5643e-5, 2, kFALSE, kTRUE, kTRUE, kTRUE, kFALSE, kTRUE, kFALSE, kFALSE, kFALSE, \"\", 0, kFALSE, 0, 5.0, 5.0, 80.0, 0)" > $OUT/${tag}_fit.log 2>&1
root -b -q "$H/dump_kine_C15d.C(\"$tag\",\"\",\"$OUT\",\"\",\"d\")" >> $OUT/${tag}_fit.log 2>&1
echo "$tag done $(date +%T)"
