#!/bin/bash
# 12Be(p,t) on the TRACE INTEGRAL reco, 2026-12-20: gate (IC 500-800, one IC pulse) -> GENFIT (and UKF for the main gate).
# Same calls as fitpipe_pt_Be12.sh except: integral charge in the gate, per-run zPad (window at vz = 0).
#   ./fit_int.sh "run_0216 ..."|all [nproc]     sets: t (triton gate), he (helium-side gate)
cd ~/a1954_Be12_reco_int || exit 1; export D=$PWD R=$HOME/fair_install/ATTPCROOTv2-OpenKF
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
one(){ r=$1; z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); [ -n "$z" ] || { echo "FAIL $r no zpad"; return; }
 for s in t he; do g=$D/triton_12Be_int.json; [ $s = he ] && g=$D/triton_12Be_int_wide.json
  F=$D/fit_$s; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && [ "$(cat $F/$r.ok)" = "$(md5sum < $g) $z" ] && continue
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$F/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$g\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  grep -q "gated-proton events" $L || { echo "FAIL $r $s gate"; continue; }
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  [ $s = t ] && nice root -l -b -q "$P/fitUKF_Be12.C(\"$r\",-1,\"triton\",-1,2.85,6.616e-5,\"\",\"$F/in/\",0.5,0.1,1,10,\"$F/\",false,4.0,$z)" >> $L 2>&1
  if [ -s $F/${r}_genfit.root ] && grep -q "Done" $L; then echo "$(md5sum < $g) $z" > $F/$r.ok; echo "ok $r $s $(grep -o '[0-9]* gated-proton events, [0-9]* tracks' $L)"; else echo "FAIL $r $s fit"; fi; done; }
export -f one; if [ "$1" = all ]; then ls -S run_*_reco.root | sed 's/_reco.root//'; else printf '%s\n' $1; fi | xargs -P ${2:-6} -I{} bash -c 'one {}'; echo "FITS FINISHED $(date +%H:%M)"
