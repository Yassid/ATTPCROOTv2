#!/bin/bash
cd "$(dirname "$0")"; export LC_ALL=C
until grep -q DONE traces.log; do sleep 20; done
ls lists | sed 's/run_0*\([0-9]*\).txt/\1/' | xargs -P 2 -I{} sh -c '[ -s rawall/run_$(printf %04d {}).npy ] && exit 0; ~/attpc_spyral_0.13.0/.venv/bin/python rawall.py {}' > rawall.log 2>&1
echo DONE >> rawall.log
