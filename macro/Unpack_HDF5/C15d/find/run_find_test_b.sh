#!/usr/bin/env bash
# FIND test on 5 runs, two thresholds, reusing the already-gated inputs (gating is FIND-independent).
# Output: ~/Data/C15d_fit_mfi_findtest/c2_<C2MAX>/   NPAR per threshold = $1 (default 4)
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; C15D="$(dirname "$HERE")"
NP="${1:-4}"
for C in 0.2 1.0; do
  OUT=/home/yassid/Data/C15d_fit_mfi_findtest/c2_$C; mkdir -p $OUT/in_d /home/yassid/Data/C15d_logs_findtest/c2_$C
  while read r; do ln -sf /home/yassid/Data/C15d_fit_mfi/in_d/${r}_reco.root $OUT/in_d/${r}_reco.root; done < $HERE/test2.txt
  ( cd $C15D && FIND=1 FIND_C2MAX=$C FIND_MAX=95 FIND_MIN=10 FIND_STEP=5 FIND_MODE=0 MIN_FREE_GB=10 \
    C15D_RECO=/home/yassid/Data/C15d_reco_mfi C15D_FIT=$OUT C15D_GAIN=gainmatch_mfi_C15d.csv C15D_IC=/home/yassid/C15d_ic \
    C15D_LOGS=/home/yassid/Data/C15d_logs_findtest/c2_$C ./fit_batch.sh $NP d $HERE/test2.txt -1 pid/deuteron_C15d.json \
    > /home/yassid/Data/C15d_logs_findtest/c2_${C}_b.log 2>&1 ) &
done
wait
echo ALLDONE >> /home/yassid/Data/C15d_logs_findtest/c2_1.0_b.log
