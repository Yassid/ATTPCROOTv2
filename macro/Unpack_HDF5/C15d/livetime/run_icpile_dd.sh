#!/bin/bash
cd "$(dirname "$0")"; export LC_ALL=C
seq 37 133 | grep -vx 39 | xargs -P 2 -I{} sh -c '[ -s icpile/run_$(printf %04d {}).npy ] && exit 0; [ -f ../norm/out/run_$(printf %04d {})_trig.npz ] || exit 0; ~/attpc_spyral_0.13.0/.venv/bin/python icpile_dd.py {}' > icpile_dd.log 2>&1
echo DONE >> icpile_dd.log
