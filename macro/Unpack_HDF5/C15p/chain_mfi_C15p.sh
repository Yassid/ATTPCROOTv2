#!/usr/bin/env bash
# Unattended continuation of the C15p integral (mfi) re-analysis, 2026-11-24:
#   1  re-reconstruct run_0140 cleanly (its first output had TWO concurrent writers -- an orphaned
#      xargs worker from a killed driver picked it up at the same time as the real one)
#   2  rerun the post-reco chain so run_0140 is in the gain table and the plane
#   3  wait for the hand-drawn gates pid/{proton,deuteron}_mfi_C15p.json
#   4  gated GENFIT+CATIMA fits, deuteron then proton, into ~/Data/a2091_C15p_fit_mfi
# Each gate is fitted as soon as it exists; a missing gate never blocks the other species.
# Stops before any Ebeam calibration: that needs the corrections ON and a human eye.
set -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$HERE"
RECO=/home/yassid/Data/a2091_C15p_reco_mfi
FIT=/home/yassid/Data/a2091_C15p_fit_mfi
say(){ echo "[$(date '+%d %H:%M:%S')] $*"; }

say "stage 1: clean re-reco of run_0140"
rm -f "$RECO/run_0140_reco.root" "$RECO/run_0140_pid.root" "$RECO/logs/run_0140.log" "$RECO/logs/run_0140_pid.log"
RUNLIST=runs_pp_pass2_0140.txt ./rereco_mfi_C15p.sh 16 250
grep -aq 'Hit last event at: 31799' "$RECO/logs/run_0140.log" && say "run_0140 OK" || say "run_0140 FAILED -- continuing without it"

say "stage 2: post-reco (gain table + plane) on all complete runs"
./postreco_mfi_C15p.sh 12 | grep -E 'complete runs|PID caches present|measured|factor range|tracks|ERROR|FAILED'

fitone(){ local sp="$1" gate="$2"
  say "fit $sp with $gate"
  C15P_RECO=$RECO C15P_FIT=$FIT C15P_LOGS=$FIT/logs C15P_GAIN=gainmatch_mfi_C15p.csv \
    ./fit_batch.sh 16 "$sp" "$HERE/runs_pp_mfi.txt" -1 "$gate" 2>&1 | grep -vE 'fit OK|kin OK'
  say "fit $sp finished: $(ls -1 "$FIT"/*_kin_"$sp".root 2>/dev/null | wc -l) kin ntuples"
}
mkdir -p "$FIT/logs"
say "stage 3: waiting for gates (deuteron_mfi_C15p.json, proton_mfi_C15p.json)"
doneD=0; doneP=0
while [ $doneD -eq 0 ] || [ $doneP -eq 0 ]; do
  # a gate is ready once the file exists and has not changed for 2 minutes (the drawer may still be saving)
  if [ $doneD -eq 0 ] && [ -s pid/deuteron_mfi_C15p.json ] && [ $(( $(date +%s) - $(stat -c %Y pid/deuteron_mfi_C15p.json) )) -gt 120 ]; then
    fitone d pid/deuteron_mfi_C15p.json; doneD=1; fi
  if [ $doneP -eq 0 ] && [ -s pid/proton_mfi_C15p.json ] && [ $(( $(date +%s) - $(stat -c %Y pid/proton_mfi_C15p.json) )) -gt 120 ]; then
    fitone p pid/proton_mfi_C15p.json; doneP=1; fi
  sleep 60
done
say "ALL DONE"
