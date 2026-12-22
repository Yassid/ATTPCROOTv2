#!/bin/bash
# 12Be production with HDBSCAN AllowSingleCluster OFF (2026-12-22). Identical to ~/a1954_Be12_reco_int (min samples 8, join mover, cleaner on)
# except SetAllowSingleCluster(false): the class default (true) returned the whole event as one cluster in 241 of 322 tritons lost by GENFIT.
# Gates: t = Yassid's v2 triton gate (adopted), he = wide gate (background side). 63-run list. Resumable (.done / .ok).   ./prod_s1.sh [nproc]
export D=$HOME/a1954_Be12_reco_s1 R=$HOME/fair_install/ATTPCROOTv2-OpenKF; cd $D
source $HOME/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1
export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
one(){ r=run_$(printf %04d $((10#$1))); cd $D
 if [ ! -e $r.done ]; then
  nice root -l -b -q "$P/unpackReco_Be12.C(\"$r\",0,false,\"$D/\",\"/mnt/h/a1954_remerged/\",false,false,\"multifit\",0,20,\"hdbscan\",20,8,-1,0.1,\"../../../a1954_Be12_dv/par/ATTPC.a1954_Be12_${r#run_}.par\",kTRUE,kTRUE,30,0.0,\"mover\",kFALSE)" > logs/$r.log 2>&1
  if grep -q "Real time" logs/$r.log && grep -q "single 0" logs/$r.log && ! grep -q "segmentation violation" logs/$r.log; then touch $r.done; echo "$(date +%H:%M) reco $r"; else echo "$(date +%H:%M) RECO FAIL $r"; return; fi; fi
 ln -sfn $D/${r}_reco.root in_links/${r}_slim.root; ln -sfn $(readlink $HOME/a1954_Be12_reco_int/in_links/${r}_FRIB.root) in_links/${r}_FRIB.root
 z=$(awk -v n=$((10#${r#run_})) '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt); [ -n "$z" ] || { echo "FAIL $r no zpad"; return; }
 for s in t he; do g=$D/triton_12Be_int_v2.json; [ $s = he ] && g=$D/triton_12Be_int_wide.json
  F=$D/fit_$s; mkdir -p $F/in $F/logs; L=$F/logs/$r.log; [ -e $F/$r.ok ] && [ "$(cat $F/$r.ok)" = "$(md5sum < $g) $z" ] && continue
  nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$F/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$g\",0,200,800,1500,30,0.0,true)" > $L 2>&1
  grep -q "gated-proton events" $L || { echo "FAIL $r $s gate"; continue; }
  nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$F/in/\",\"\",\"$F/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
  if [ -s $F/${r}_genfit.root ] && grep -q "Done" $L; then echo "$(md5sum < $g) $z" > $F/$r.ok; echo "$(date +%H:%M) ok $r $s $(grep -o '[0-9]* gated-proton events, [0-9]* tracks' $L)"; else echo "FAIL $r $s fit"; fi; done; }
export -f one
grep -v '^#' $R/macro/Unpack_HDF5/a1954_Be12/UKF/pt_levels/integral/runs_63.txt | tr -s ' \n' '\n' | grep . | xargs -P ${1:-7} -I{} bash -c 'one {}'
echo "PRODUCTION FINISHED $(date +%H:%M) reco $(ls run_*.done | wc -l) t $(ls fit_t/*.ok | wc -l) he $(ls fit_he/*.ok | wc -l)"
