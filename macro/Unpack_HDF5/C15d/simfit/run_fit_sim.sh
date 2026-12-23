#!/bin/bash
# all 11 simulated Ex points, 6 parallel (machine shared with another job)
cd "$(dirname "$0")"
ls /home/yassid/Data/C15dd_sim/ex*_reco.root | xargs -n1 basename | sed 's/_reco.root//' | LC_ALL=C xargs -P 6 -I{} ./fit_sim.sh {} > run_fit_sim.log 2>&1
echo "ALL DONE $(date)" >> run_fit_sim.log
