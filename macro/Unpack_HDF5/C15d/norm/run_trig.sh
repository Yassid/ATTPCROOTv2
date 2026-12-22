#!/bin/bash
# step 1 over every a2091 D2 run, 2 workers (USB disk; metadata-only reads, ~45 s/run)
cd "$(dirname "$0")"
grep -vE '^\s*(#|$)' ../runs_a2091_d2.txt | xargs -P 2 -I{} sh -c 'f="/media/yassid/Seagate Hub/ATTPC/Data/a2091/{}.h5"; [ -s out/{}_trig.npz ] && exit 0; ~/attpc_spyral_0.13.0/.venv/bin/python trig_scalers.py "$f" out > logs/{}.log 2>&1 && echo "{} OK" || echo "{} FAILED"' > run_trig.log 2>&1
echo "ALL DONE $(date)" >> run_trig.log
