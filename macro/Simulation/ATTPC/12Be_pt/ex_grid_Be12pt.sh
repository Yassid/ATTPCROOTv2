#!/bin/bash
# 12Be(p,t)10Be*(Ex) on a grid of fixed Ex through the DATA chain (gate pid, UKF + GENFIT, HDBSCAN and TC). Any
# continuum (9Be+n, 6He+a, 8Be+2n phase space) is then a WEIGHTED SUM of grid points: the triton only sees Ex.
#   ./ex_grid_Be12pt.sh EX [NGEN]     (half of NGEN react)   -> $D/ana/EX<ex>_{hdb,tc}_{ukf,genfit}.root
set -u
EX=$1; NGEN=${2:-4000}; D=${D:-/home/yassid/a1954_Be12_pt_exgrid}; PAR=ATTPC.a1954_Be12_sim.par
REPO=/home/yassid/fair_install/ATTPCROOTv2-OpenKF; HERE=$REPO/macro/Simulation/ATTPC/12Be_pt; UKF=$REPO/macro/Unpack_HDF5/a1954_Be12/UKF/pipeline
set +u; source /home/yassid/fair_install/FairSoft/install/bin/thisroot.sh 2>/dev/null; source $REPO/build/config.sh >/dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"
T=EX$(printf %05.0f "$(echo "$EX*1000" | bc)"); W=$D/gen/$T; L=$D/logs; mkdir -p $W/data $D/chunks $D/reco $D/gated $D/ana $L
fail(){ echo "[$(date +%H:%M:%S)] FAILED $T $1"; exit 1; }
[ -f $W/ok ] || { (cd $W && root -b -q -l "$HERE/Be12_pt_sim.C($NGEN,2.,178.,\"TGeant4\",-28.5,\"./data/s.root\",$EX,$((6000 + 10#${T#EX} % 10000)))" > $L/${T}_gen.log 2>&1); grep -q 'Macro finished' $L/${T}_gen.log || fail gen
  (cd $HERE && root -b -q -l "filter_reactions_Be12pt.C(\"$W/data/s.root\",\"$D/chunks/$T.root\")" > $L/${T}_filt.log 2>&1); grep -q 'reaction events' $L/${T}_filt.log || fail filter; rm -f $W/data/s.root; touch $W/ok; }
cd $HERE
[ -f $D/reco/${T}.ok ] || { root -b -q -l "run_reco_Be12pt.C(\"$D/chunks/$T.root\",\"$D/reco/${T}_hdb_reco.root\",\"$PAR\",\"hdbscan\",20,20,8,0)" > $L/${T}_hdb.log 2>&1
  root -b -q -l "run_pra_Be12pt.C(\"$D/reco/${T}_hdb_reco.root\",\"$D/reco/${T}_tc_reco.root\",\"tc\",\"$PAR\")" > $L/${T}_tc.log 2>&1
  [ -s $D/reco/${T}_hdb_reco.root ] && [ -s $D/reco/${T}_tc_reco.root ] || fail reco; touch $D/reco/${T}.ok; }
for F in hdb tc; do N=${T}_$F
  root -b -q -l "gate_sim_Be12pt.C(\"$D/reco/${N}_reco.root\",\"$D/gated/\",\"$N\",\"pid\")" > $L/${N}_gate.log 2>&1
  root -b -q -l "$UKF/fitUKF_Be12.C(\"$N\",-1,\"triton\",-1,2.85,6.616e-5,\"\",\"$D/gated/\",0.5,0.1,1,10,\"$D/gated/\")" > $L/${N}_ukf.log 2>&1
  root -b -q -l "$UKF/fitGenfit_Be12.C(\"$N\",-1,\"$D/gated/\",\"\",\"$D/gated/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"ATTPC_H600torr\")" > $L/${N}_genfit.log 2>&1
  for FT in ukf genfit; do root -b -q -l "ana_sim_Be12pt.C(\"$D/chunks/$T.root\",\"$D/gated/\",\"$N\",\"$FT\",$EX,\"$D/ana/${N}_$FT.root\")" 2>&1 | grep -E 'reactions|WARNING' || fail "ana $F $FT"; done
done
echo "[$(date +%H:%M:%S)] DONE $T"
