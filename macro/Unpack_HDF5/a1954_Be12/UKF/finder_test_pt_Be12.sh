#!/bin/bash
# 12Be(p,t) FINDER TEST (2026-12-19): does the track finder change the sloped Ex-vs-theta ridge?
# Same runs, current code, three finder configs; everything downstream identical to
# fitpipe_pt_Be12.sh (IC 500-800, triton_12Be.json at mp30, UKF + GENFIT triton, 600 torr).
#   ctrl  = HDBSCAN mover mcs 20 ms 8  (production settings, re-run on TODAY's code = the reference)
#   hdb03 = HDBSCAN mover mcs 0  ms 3  (a1975 (d,t) clustering)
#   tc    = AtTrackFinderTC (radius 15, distance 7.5)
#   ./finder_test_pt_Be12.sh "run_0143 run_0144" "ctrl hdb03 tc" 6
RUNS="${1:-run_0143 run_0144 run_0145 run_0146 run_0147 run_0148}"
CFGS="${2:-ctrl hdb03 tc}"; NPAR="${3:-6}"
REPO="/home/yassid/fair_install/ATTPCROOTv2-OpenKF"
HERE="$REPO/macro/Unpack_HDF5/a1954_Be12/UKF"
H5="/mnt/h/a1954_remerged/"
FRIBSRC="/home/yassid/a1954_Be12_reco_hdb_slim/"
BASE="${BASE:-/home/yassid/a1954_Be12_finder_test}"
TGATE="$HERE/pid/triton_12Be.json"
GASDENS=6.616e-5; GEONAME=ATTPC_H600torr; MP=30
source /home/yassid/fair_install/FairSoft/install/bin/thisroot.sh 2>/dev/null
source "$REPO/build/config.sh" >/dev/null 2>&1
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"

one(){ local r="$1" c="$2"; local D="$BASE/$c"; mkdir -p "$D/reco" "$D/slim" "$D/fit/in" "$D/logs"
  local L="$D/logs/${r}.log"
  case "$c" in
    ctrl)  PRA='"hdbscan",20,8';;
    hdb03) PRA='"hdbscan",0,3';;
    tc)    PRA='"tc",20,8';;
    *) echo "unknown cfg $c"; return;;
  esac
  echo "[$(date +%H:%M:%S)] start $c $r"
  if [ ! -f "$D/reco/${r}_reco.root.done" ]; then
    root -b -q -l "$HERE/pipeline/unpackReco_Be12.C(\"$r\",0,false,\"$D/reco/\",\"$H5\",false,false,\"multifit\",0,20,$PRA)" > "$L" 2>&1 \
      && [ -f "$D/reco/${r}_reco.root" ] && touch "$D/reco/${r}_reco.root.done"
  fi
  [ -f "$D/reco/${r}_reco.root.done" ] || { echo "RECO FAILED $c $r"; return; }
  grep -m1 'PRA   :' "$L" > "$D/logs/${r}.pra" 2>/dev/null
  root -b -q -l "$HERE/pipeline/slim_cache_Be12.C(\"$r\",\"$D/reco/\",\"$D/slim/\")" >> "$L" 2>&1
  ln -sf "$FRIBSRC/${r}_FRIB.root" "$D/slim/${r}_FRIB.root"
  root -b -q -l "$HERE/pipeline/gate_events_Be12.C(\"$r\",\"$D/slim/\",\"$D/fit/in/\",\"$D/reco/${r}_reco.root\",500,800,1050,1250,2.85,\"$TGATE\",0,200,800,1500,$MP,0.0)" >> "$L" 2>&1
  [ -f "$D/fit/in/${r}_reco.root" ] || { echo "GATE FAILED $c $r"; return; }
  root -b -q -l "$HERE/pipeline/fitUKF_Be12.C(\"$r\",-1,\"triton\",-1,2.85,$GASDENS,\"\",\"$D/fit/in/\",0.5,0.1,1,10,\"$D/fit/\")" >> "$L" 2>&1
  root -b -q -l "$HERE/pipeline/fitGenfit_Be12.C(\"$r\",-1,\"$D/fit/in/\",\"\",\"$D/fit/\",-2.85,2,5,\"\",4.0,3.0,170.0,kTRUE,kFALSE,\"triton\",\"$GEONAME\")" >> "$L" 2>&1
  echo "[$(date +%H:%M:%S)] done  $c $r  ukf=$([ -f $D/fit/${r}_ukf.root ]&&echo ok||echo FAIL) genfit=$([ -f $D/fit/${r}_genfit.root ]&&echo ok||echo FAIL)"
}
export -f one; export HERE H5 FRIBSRC BASE TGATE GASDENS GEONAME MP
mkdir -p "$BASE"
for r in $RUNS; do for c in $CFGS; do echo "$r $c"; done; done | xargs -P "$NPAR" -L1 bash -c 'one "$0" "$1"'
echo "[$(date +%H:%M:%S)] FINDER TEST DONE -> $BASE"
