#!/usr/bin/env bash
# C15p re-reco with the JULY track finding restored: MultiFit + AtDirDeDxCleaner + HDBSCAN(mover),
# integral dE/dx kept. Everything else is the mfi recipe (rereco_mfi_C15p.sh).
#
# WHY (2026-11-25, run_0175, same events, same CATIMA fitter): TriplClust splits or truncates long
# protons (428 hits -> 168+159), and the (p,p) elastic came out ~2x wider than the July analysis.
# July's reco was cleaner + HDBSCAN; it reproduces July's stored tracks hit for hit, and in the
# current code it brings the elastic from 0.72 to 0.54 MeV FWHM (0.44 -> 0.30 at theta 80-85).
#
#   ./rereco_hdbcl_C15p.sh [nparallel]
#
# Reads the LOCAL raw copies in ~/Data/a2091 IN PLACE. Unlike rereco_mfi_C15p.sh there is NO staging
# and NOTHING is ever deleted from the raw directory -- do not "unify" this with the staging driver,
# whose worker removes $STAGE/<run>.h5 when it finishes.
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../.." && pwd)"
RAW=/home/yassid/Data/a2091
OUT="${C15P_RECO:-/home/yassid/Data/a2091_C15p_reco_hdbcl}"
LOG=$OUT/logs
NPAR="${1:-24}"
set +u; source "$REPO/build/config.sh" >/dev/null 2>&1; set -u
export ROOT_INCLUDE_PATH="$REPO/build/include:/home/yassid/fair_install/FairRootInstall/include"
mkdir -p "$OUT" "$LOG"; cd "$HERE"
# comments on their own lines only (the integer grep would turn an inline comment into run numbers)
mapfile -t RUNS < <(grep -vE '^\s*(#|$)' "${RUNLIST:-runs_pp_mfi.txt}" | grep -oE '[0-9]+' | sed 's/^0*//' \
  | while read -r i; do r=$(printf run_%04d "$i"); echo "$(stat -c%s "$RAW/$r.h5" 2>/dev/null || echo 0) $r"; done \
  | sort -rn | awk '{print $2}')   # largest first, so the longest runs do not start last

done_already(){ [ -s "$OUT/$1_reco.root" ] && grep -aq 'Hit last event at' "$LOG/$1.log" 2>/dev/null; }
one(){ local r="$1"
  done_already "$r" && { echo "[$(date +%H:%M:%S)] $r done already"; return 0; }
  [ -s "$RAW/$r.h5" ] || { echo "[$(date +%H:%M:%S)] $r NO RAW FILE"; return 0; }
  local t0=$SECONDS
  # args: ... firstEvent, psa, pra, doSC, psaFloatTau, pidUseIntegral, doClean, psaMinSep
  root -b -q "$HERE/../C15d/unpackReco_C15d.C(\"$r\",0,false,\"$OUT/\",\"$RAW/\",\"ATTPC.a2091_C15.par\",\"ATTPC_H300torr_RT_geomanager.root\",20.0,15.0,7.5,true,false,\"\",30,0.0,2.85,0,\"multifit\",\"hdbscan\",false,false,true,true,4)" >"$LOG/$r.log" 2>&1 || true
  local n; n=$(grep -aoE 'Hit last event at: [0-9]+' "$LOG/$r.log" | tail -1 | grep -oE '[0-9]+$')
  if [ -s "$OUT/${r}_reco.root" ] && [ -n "$n" ]; then
    echo "[$(date +%H:%M:%S)] $r OK  $(du -h "$OUT/${r}_reco.root"|cut -f1)  ${n} ev  $(( (SECONDS-t0)/60 )) min"
  else
    echo "[$(date +%H:%M:%S)] $r FAILED  (see $LOG/$r.log)"
  fi
}
export -f one done_already; export OUT RAW LOG HERE
echo "=== C15p re-reco MF+cleaner+HDBSCAN: ${#RUNS[@]} runs, $NPAR workers -> $OUT ($(date)) ==="
printf '%s\n' "${RUNS[@]}" | xargs -P "$NPAR" -I{} bash -c 'one "$@"' _ {}
echo "=== DONE $(date): $(for r in "${RUNS[@]}"; do done_already "$r" && echo x; done | wc -l)/${#RUNS[@]} complete ==="
