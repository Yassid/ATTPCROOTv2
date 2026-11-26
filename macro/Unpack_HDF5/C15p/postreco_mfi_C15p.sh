#!/usr/bin/env bash
# C15p POST-RECO chain for the INTEGRAL-dE/dx reconstruction in ~/Data/a2091_C15p_reco_mfi
# (built by rereco_mfi_C15p.sh). Stops at the PID plane: the gates must be redrawn by hand.
#
#   ./postreco_mfi_C15p.sh [nparallel]
#
# Stages:
#   1  pidntuple_C15p.C per run       -> <run>_pid.root beside each reco
#   2  measure_gain_C15p.C            -> gainmatch_mfi_C15p.csv   (NEW table: the old one is peak-plane)
#   3  pid/make_points_C15p.C         -> pid/points_mfi_C15p.root (the gate GUI's plane, gain applied)
#   4  mkpid_C15p.C                   -> plots_mfi/                (overview PNG)
#
# Only runs whose reco log carries the end-of-run marker are used, so a run still being
# reconstructed (a half-written _reco.root) is never flattened. Re-running is idempotent for
# stage 1; stages 2-4 always rebuild, so run it again once late runs (run_0140) finish.
#
# The IC summaries are NOT rebuilt: they come from the raw /frib data, which the reco never
# touches. They are joined from ~/Data/a2091_C15p_ic_evtid (the evtid join).
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../.." && pwd)"
RECO="${C15P_RECO:-/home/yassid/Data/a2091_C15p_reco_mfi}"
IC="${C15P_IC:-/home/yassid/Data/a2091_C15p_ic_evtid}"
NPAR="${1:-12}"
GAINCSV="${C15P_GAINCSV:-gainmatch_mfi_C15p.csv}"
POINTS="${C15P_POINTS:-pid/points_mfi_C15p.root}"
PLOTS="${C15P_PLOTS:-plots_mfi/}"
set +u; source "$REPO/build/config.sh" >/dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"
cd "$HERE"; mkdir -p "$RECO/logs" "$PLOTS"

mapfile -t RUNS < <(for f in "$RECO"/run_*_reco.root; do r=$(basename "$f" _reco.root)
  grep -aq 'Hit last event at' "$RECO/logs/$r.log" 2>/dev/null && echo "$r"; done || true)
echo "=== post-reco on $RECO : ${#RUNS[@]} complete runs ==="
[ ${#RUNS[@]} -gt 0 ] || { echo "nothing to do"; exit 1; }

# ---- stage 1: per-run PID caches
pidone(){ local r="$1"
  [ -s "$RECO/${r}_pid.root" ] && return 0
  root -b -q "$HERE/pidntuple_C15p.C(\"$r\",\"$RECO/\",\"$RECO/\")" >"$RECO/logs/${r}_pid.log" 2>&1 || true
  [ -s "$RECO/${r}_pid.root" ] && echo "  $r pid cache ok" || echo "  $r PID CACHE FAILED"
}
export -f pidone; export RECO HERE
echo "--- stage 1: PID caches ($NPAR parallel)"
printf '%s\n' "${RUNS[@]}" | xargs -P "$NPAR" -I{} bash -c 'pidone "$@"' _ {}
echo "--- $(ls -1 "$RECO"/*_pid.root 2>/dev/null | wc -l) PID caches present"

# ---- stage 2: per-run gain measured on THIS reco
echo "--- stage 2: gain match -> $GAINCSV"
root -b -q "measure_gain_C15p.C(0.30,0.60,\"$RECO/\",\"$GAINCSV\",200,200,0,0,0,0,-1,\"$PLOTS\")" 2>&1 \
  | grep -vE '^Warning|^Processing|libGL' | tail -25
[ -s "$GAINCSV" ] || { echo "ERROR: $GAINCSV not written"; exit 1; }

# ---- stage 3: the points file the gate GUI reads
echo "--- stage 3: points file -> $POINTS"
root -b -q "pid/make_points_C15p.C(\"$RECO/\",\"$POINTS\",\"$GAINCSV\",\"$IC/\")" 2>&1 \
  | grep -vE '^Warning|^Processing|libGL' | tail -30
[ -s "$POINTS" ] || { echo "ERROR: $POINTS not written"; exit 1; }

# ---- stage 4: overview plane. sqrt(dE/dx) runs ~1.36x higher on the integral plane, so the
# x range is 0-120 rather than the peak plane's 0-85.
echo "--- stage 4: overview plane -> $PLOTS"
root -b -q "mkpid_C15p.C(\"$RECO/\",\"$PLOTS\",400,0,120,300,0,2.5,\"\",0,-1,\"$GAINCSV\")" 2>&1 \
  | grep -vE '^Warning|^Processing|libGL' | tail -10

cat <<MSG

=== STOPPING HERE ON PURPOSE: draw the gates on the INTEGRAL plane ===
    cd $HERE && POINTS=$POINTS OUT=pid/proton_mfi_C15p.json   ./pid/open_gate_draw.sh proton
    cd $HERE && POINTS=$POINTS OUT=pid/deuteron_mfi_C15p.json ./pid/open_gate_draw.sh deuteron
⚠ The drawer takes the plane from \$POINTS (default = the old HDBSCAN plane) and writes
  pid/<species>_C15p.json unless OUT is set -- that would OVERWRITE the existing peak-plane gates.
MSG
