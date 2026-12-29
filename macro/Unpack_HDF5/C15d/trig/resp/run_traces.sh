#!/bin/bash
cd "$(dirname "$0")"; export LC_ALL=C
awk '!/^#/{print $1}' ../dd_events.txt | sort -un | xargs -P 2 -I{} sh -c '[ -s tr/run_$(printf %04d {}).npz ] && exit 0; ~/attpc_spyral_0.13.0/.venv/bin/python traces.py {}' > traces.log 2>&1
echo DONE >> traces.log
