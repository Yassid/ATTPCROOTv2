#!/bin/bash
cd "$(dirname "$0")"; export LC_ALL=C; source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
ls lists | sed 's/run_0*\([0-9]*\).txt/\1/' | xargs -P 4 -I{} sh -c '[ -s prof/run_$(printf %04d {}).bin ] && exit 0; root -l -b -q "hitprof.C({})" 2>&1 | grep -E "PROF|NOTREE"' > prof.log 2>&1
echo DONE >> prof.log
