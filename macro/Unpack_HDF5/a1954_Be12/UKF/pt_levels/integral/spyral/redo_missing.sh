#!/bin/bash
# runs whose Spyral worker died overnight (one stack lost after run 143's Pointcloud): one run per process, 4 at a time
cd ~/spyral_be12/overnight; for r in 143 145 200 153 168 207 174 142 188 191 193; do echo $r; done | xargs -P 4 -I{} sh -c 'nice ~/Spyral/venv/bin/python ~/Spyral/a1954_be12.py {} {} 1 > redo_{}.log 2>&1; echo "$(date +%H:%M) run {} exit $? est $(ls ~/spyral_be12/workspace/Estimation/run_0{}.parquet 2>/dev/null | wc -l)"'
echo "REDO DONE $(date +%H:%M)"
