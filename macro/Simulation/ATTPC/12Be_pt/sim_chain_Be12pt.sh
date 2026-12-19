#!/bin/bash
# 12Be(p,t) simulation through the DATA chain, per chunk:
#   digitise + PSA + clean + HDBSCAN (production)  ->  clean + TC on the SAME PSA hits
#   -> production triton gate (gate_sim_Be12pt.C, mode pid) and a truth-triton gate (mode truth)
#   -> UKF + GENFIT with the exact data calls of fitpipe_pt_Be12.sh (600 torr, field -1 / -2.85)
#   -> truth join (ana_sim_Be12pt.C)
# Every stage is skipped when its product exists (delete it to redo).
#
#   ./sim_chain_Be12pt.sh CHUNK [NEV]      CHUNK = pt_gs_c0 etc. in $D/chunks/, NEV = 0 (all)
#   D=/home/yassid/a1954_Be12_pt_sim  PAR=ATTPC.a1954_Be12_sim.par  RESEX=0.0
set -u
C=$1; NEV=${2:-0}
D=${D:-/home/yassid/a1954_Be12_pt_sim}; PAR=${PAR:-ATTPC.a1954_Be12_sim.par}; RESEX=${RESEX:-0.0}
REPO=/home/yassid/fair_install/ATTPCROOTv2-OpenKF; HERE=$REPO/macro/Simulation/ATTPC/12Be_pt
UKF=$REPO/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
set +u; source /home/yassid/fair_install/FairSoft/install/bin/thisroot.sh 2>/dev/null; source $REPO/build/config.sh >/dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"
R=$D/reco; G=$D/gated; A=$D/ana; L=$D/logs; mkdir -p $R $G $A $L
cd $HERE
log(){ echo "[$(date +%H:%M:%S)] $C $*"; }

[ -s $R/${C}_hdb_reco.root ] || { log "digi+hdb"; root -b -q -l "run_reco_Be12pt.C(\"$D/chunks/$C.root\",\"$R/${C}_hdb_reco.root\",\"$PAR\",\"hdbscan\",20,20,8,$NEV)" > $L/${C}_hdb.log 2>&1; }
[ -s $R/${C}_tc_reco.root ]  || { log "tc";       root -b -q -l "run_pra_Be12pt.C(\"$R/${C}_hdb_reco.root\",\"$R/${C}_tc_reco.root\",\"tc\",\"$PAR\")" > $L/${C}_tc.log 2>&1; }
for F in hdb tc; do for M in pid truth; do
  N=${C}_${F}_${M}
  [ -s $G/${N}_reco.root ] || root -b -q -l "gate_sim_Be12pt.C(\"$R/${C}_${F}_reco.root\",\"$G/\",\"$N\",\"$M\")" > $L/${N}_gate.log 2>&1
  [ -s $G/${N}_ukf.root ] || root -b -q -l "$UKF/fitUKF_Be12.C(\"$N\",-1,\"triton\",-1,2.85,6.616e-5,\"\",\"$G/\",0.5,0.1,1,10,\"$G/\")" > $L/${N}_ukf.log 2>&1
  [ -s $G/${N}_genfit.root ] || root -b -q -l "$UKF/fitGenfit_Be12.C(\"$N\",-1,\"$G/\",\"\",\"$G/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $L/${N}_genfit.log 2>&1
  for FT in ukf genfit; do
    root -b -q -l "ana_sim_Be12pt.C(\"$D/chunks/$C.root\",\"$G/\",\"$N\",\"$FT\",$RESEX,\"$A/${N}_${FT}.root\")" 2>&1 | grep -E 'reactions|WARNING'
  done
done; done
log "CHAIN DONE"
