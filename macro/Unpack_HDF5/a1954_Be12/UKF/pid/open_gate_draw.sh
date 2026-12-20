#!/usr/bin/env bash
# Open the a1954 12Be gate drawer, detached:  pid/open_gate_draw.sh [proton|deuteron|triton|3he|alpha]
# Writes pid/<species>_12Be_new.json, so an adopted gate is never replaced.
cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
sp="${1:-triton}"; case "$sp" in proton) z=1 a=1;; deuteron) z=1 a=2;; triton) z=1 a=3;; 3he) z=2 a=3;; alpha) z=2 a=4;; *) echo "unknown species $sp"; exit 1;; esac
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ../../../../build/config.sh >/dev/null 2>&1
log="${TMPDIR:-/tmp}/gate_draw_Be12_$sp.log"
# stdin must stay open or ROOT exits at once
setsid bash -c "tail -f /dev/null | root -l 'pid/gate_draw_Be12.C(\"pid/${sp}_12Be_new.json\",\"pid/plots/points_Be12_mp30.root\",\"pid/proton_12Be.json\",\"pid/deuteron_12Be.json\",30,3,500,800,false,155,true,$z,$a)'" >"$log" 2>&1 </dev/null &
echo "log: $log"
