#!/usr/bin/env bash
# Full FIND pass (c2Max 1.0, ladder 95->10 step 5, mode 0) over runs_a2091_have.txt, reusing the gated inputs of
# C15d_fit_mfi (gating is FIND-independent). Output ~/Data/C15d_fit_mfi_find10. NPAR = $1 (default 7).
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; C15D="$(dirname "$HERE")"
OUT=/home/yassid/Data/C15d_fit_mfi_find10; LOGS=/home/yassid/Data/C15d_logs_find10; mkdir -p $OUT/in_d $LOGS
for f in /home/yassid/Data/C15d_fit_mfi/in_d/run_*_reco.root; do ln -sf $f $OUT/in_d/; done
# the 4 test runs are already done
for r in run_0050 run_0070 run_0100 run_0120 run_0020; do cp -n /home/yassid/Data/C15d_fit_mfi_findtest/c2_1.0/${r}_{genfit,kin}_d.root $OUT/ 2>/dev/null; done
cd $C15D && FIND=1 FIND_C2MAX=1.0 FIND_MAX=95 FIND_MIN=10 FIND_STEP=5 FIND_MODE=0 MIN_FREE_GB=20 \
  C15D_RECO=/home/yassid/Data/C15d_reco_mfi C15D_FIT=$OUT C15D_GAIN=gainmatch_mfi_C15d.csv C15D_IC=/home/yassid/C15d_ic \
  C15D_LOGS=$LOGS ./fit_batch.sh ${1:-7} d runs_a2091_have.txt -1 pid/deuteron_C15d.json > $LOGS/batch.log 2>&1
echo ALLDONE >> $LOGS/batch.log
