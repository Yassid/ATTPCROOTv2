#!/bin/bash
# a1954 12Be Spyral, all 75 runs (2026-12-21 night). Waits for the sim/refit/toys chain, then:
# Pointcloud+Cluster+Estimation -> GENFIT event map -> provisional gate -> solver -> Ex vs GENFIT.
# Gate: ~/spyral_be12/pid/triton_pt.json if Yassid drew it, else the provisional one built from the GENFIT tritons.
set -u; O=$HOME/spyral_be12/overnight; PY=$HOME/Spyral/venv/bin/python; cd $O
log(){ echo "$(date '+%m-%d %H:%M') $*"; }
while pgrep -f '[s]im_int.sh|[r]efit.sh|[g]fit3.py|[s]olver_be12.py' > /dev/null; do sleep 60; done; log "sim chain idle, starting Spyral"
date > phase123.stamp
for rr in "142 215" "219 224"; do nice $PY $HOME/Spyral/a1954_be12.py $rr 8 > spyral_${rr/ /_}.log 2>&1; log "Spyral $rr exit $?"; done
n=$(ls $HOME/spyral_be12/workspace/Estimation/run_*.parquet | wc -l); log "estimation files: $n"
set +u; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH=~/fair_install/ATTPCROOTv2-OpenKF/build/include:$HOME/fair_install/FairRootInstall/include
rm -f map.csv; for r in $(cat ~/a1954_Be12_second/pid/runs.txt); do nice root -b -l -q "$HOME/spyral_be12/evmap.C($r,\"$O/map.csv\",\"$O/map/\")" 2>&1 | grep "^run"; done > evmap.log; log "event map: $(wc -l < map.csv) GENFIT tritons, unmatched events $(awk '{s+=$NF} END{print s}' evmap.log)"
$PY gate_auto.py 10 > gate_auto.log 2>&1; root -l -b -q pidplot.C > /dev/null 2>&1; head -1 gate_auto.log; grep inside gate_auto.log
PID=$HOME/spyral_be12/pid/triton_pt.json; [ -s $PID ] || PID=$HOME/spyral_be12/pid/triton_pt_provisional.json; log "solver gate: $PID"
date > solver.stamp; nice $PY solver_be12.py 142 224 8 $PID > solver_all.log 2>&1; log "solver exit $?, files $(ls $HOME/spyral_be12/workspace/InterpSolver/*.parquet | wc -l)"
$PY ex_spyral.py 2>&1 | grep -v Warn | tee ex_spyral.log; root -l -b -q explot.C > /dev/null 2>&1
cp spyral_pid_all.png /mnt/c/Users/Yassid/Desktop/a1954_Be12_spyral_pid_all.png; cp spyral_vs_genfit_ex.png /mnt/c/Users/Yassid/Desktop/a1954_Be12_spyral_vs_genfit_ex.png
log "SPYRAL OVERNIGHT DONE"
