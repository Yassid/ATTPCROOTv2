#!/bin/bash
# 12Be(p,p): baseline reco (reco_s1), IC gate as (p,t), loose proton band on the integral plane, GENFIT proton. Same calls as prod_s1.sh.
export D=$HOME/a1954_Be12_reco_s1 O=$HOME/a1954_Be12_pp/data G=$HOME/a1954_Be12_pp/proton_loose.json R=$HOME/fair_install/ATTPCROOTv2-OpenKF; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1
export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include P=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
one(){ r=run_$(printf %04d $1); L=$O/logs/$r.log; [ -e $O/$r.ok ] && return; z=$(awk -v n=$1 '$1==n{print $2}' ~/a1954_Be12_dv/zpad.txt)
 nice root -l -b -q "$P/gate_events_Be12.C(\"$r\",\"$D/in_links/\",\"$O/in/\",\"$D/${r}_reco.root\",500,800,1050,1250,2.85,\"$G\",0,200,800,1500,30,0.0,true)" > $L 2>&1
 nice root -l -b -q "$P/fitGenfit_Be12.C(\"$r\",-1,\"$O/in/\",\"\",\"$O/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"proton\",\"ATTPC_H600torr\",kTRUE,kFALSE,kFALSE,kFALSE,kFALSE,\"\",0,kFALSE,$z)" >> $L 2>&1
 [ -s $O/${r}_genfit.root ] && grep -q Done $L && touch $O/$r.ok && echo "$(date +%H:%M) ok $r $(grep -o '[0-9]* gated-proton events, [0-9]* tracks' $L)" || echo "FAIL $r"; }
export -f one; { seq 195 224; seq 142 159; seq 162 176; } | xargs -P 4 -I{} bash -c 'one {}'; echo "DATA DONE $(ls $O/*.ok | wc -l)"
