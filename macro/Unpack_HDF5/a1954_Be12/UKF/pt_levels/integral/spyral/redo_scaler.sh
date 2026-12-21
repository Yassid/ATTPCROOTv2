#!/bin/bash
# runs 142 and 143: malformed scaler entry stops Spyral after Pointcloud. The script uses spawn, so the skip is
# installed through scalerpatch/sitecustomize.py (PYTHONPATH), which every worker imports.
cd ~/spyral_be12/overnight; export PYTHONPATH=$HOME/spyral_be12/overnight/scalerpatch
for r in 142 143; do echo $r; done | xargs -P 2 -I{} sh -c 'nice ~/Spyral/venv/bin/python ~/Spyral/a1954_be12.py {} {} 1 > redo4_{}.log 2>&1; echo "$(date +%H:%M) run {} exit $? est $(ls ~/spyral_be12/workspace/Estimation/run_0{}.parquet 2>/dev/null | wc -l)"'
echo "REDO4 DONE $(date +%H:%M)"
