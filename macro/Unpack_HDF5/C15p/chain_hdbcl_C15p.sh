#!/usr/bin/env bash
# Unattended C15p chain with the July track finding restored (cleaner + HDBSCAN), 2026-11-25:
#   1  rereco_hdbcl_C15p.sh             -> ~/Data/a2091_C15p_reco_hdbcl
#   2  postreco (gain table + plane)    -> gainmatch_hdbcl_C15p.csv, pid/points_hdbcl_C15p.root, plots_hdbcl/
#   3  gated GENFIT+CATIMA proton fits  -> ~/Data/a2091_C15p_fit_hdbcl   (SAME fitter config as mfi)
#   4  kinematics + Ex                  -> pp/plots_hdbcl/
# Gate = the user's pid/proton_mfi_C15p.json (drawn on the TC integral plane). The HDBSCAN plane should
# sit in the same place (dE/dx per track), but CHECK the gate against plots_hdbcl before trusting yields.
# Nothing from the mfi analysis is touched.
set -o pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$HERE"
RECO=/home/yassid/Data/a2091_C15p_reco_hdbcl
FIT=/home/yassid/Data/a2091_C15p_fit_hdbcl
GATE=pid/proton_mfi_C15p.json
say(){ echo "[$(date '+%d %H:%M:%S')] $*"; }

say "stage 1: re-reco (cleaner + HDBSCAN)"
C15P_RECO=$RECO ./rereco_hdbcl_C15p.sh 20 | grep -vE 'done already'

say "stage 2: post-reco"
C15P_RECO=$RECO C15P_GAINCSV=gainmatch_hdbcl_C15p.csv C15P_POINTS=pid/points_hdbcl_C15p.root C15P_PLOTS=plots_hdbcl/ \
  ./postreco_mfi_C15p.sh 16 | grep -E 'complete runs|PID caches present|measured|factor range|tracks|ERROR|FAILED'

say "stage 3: gated proton fits with $GATE"
mkdir -p "$FIT/logs"
C15P_RECO=$RECO C15P_FIT=$FIT C15P_LOGS=$FIT/logs C15P_GAIN=gainmatch_hdbcl_C15p.csv \
  ./fit_batch.sh 20 p "$HERE/runs_pp_mfi.txt" -1 "$GATE" 2>&1 | grep -vE 'fit OK|kin OK'
say "fits finished: $(ls -1 "$FIT"/*_kin_p.root 2>/dev/null | wc -l) kin ntuples"

say "stage 4: kinematics + Ex"
set +u; source ../../../build/config.sh >/dev/null 2>&1; set -u
mkdir -p pp/plots_hdbcl
root -b -q "pp/kin_pp_C15p.C(\"$FIT/\",\"\",\"pp/plots_hdbcl/\",5,60,\"pid/points_hdbcl_C15p.root\",\"p\")" 2>&1 | grep -vE '^Warning|^Processing|libGL' | tail -15
# pile-up veto: needs IC summaries WITH oowmax (icsum_C15p.C >= 2026-11-26), built by
#   C15P_RAW=/home/yassid/Data/a2091/ C15P_IC=/home/yassid/Data/a2091_C15p_ic_full ./ic_batch_C15p.sh 14 runs_pp_hdb.txt
root -b -q "pp/pileup_veto_C15p.C(\"pp/plots_hdbcl/pp_kin_C15p.root\",\"/home/yassid/Data/a2091_C15p_ic_full/\",\"pp/plots_hdbcl/pp_kin_C15p_pu.root\")" 2>&1 | grep -E 'pile-up|wrote|run '
root -b -q -l -e '.L pp/ex_pp_C15p.C' -e 'ex_pp("pp/plots_hdbcl/pp_kin_C15p_pu.root","pp/plots_hdbcl/ex_pp_C15p.png")' 2>&1 | grep -vE '^Warning|^Processing|libGL'
say "ALL DONE"
