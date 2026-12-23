#!/bin/bash
# mesh_dd.py over every run present in dd_events.txt, 2 workers (USB disk)
cd "$(dirname "$0")"; mkdir -p logs
awk '!/^#/{print $1}' dd_events.txt | sort -un | xargs -P 2 -I{} sh -c '[ -s mesh/run_$(printf %04d {}).npz ] && exit 0; ~/attpc_spyral_0.13.0/.venv/bin/python mesh_dd.py {} > logs/mesh_{}.log 2>&1 && echo "{} OK" || echo "{} FAILED"' > run_mesh.log 2>&1
echo "ALL DONE $(date)" >> run_mesh.log
