#!/bin/bash
cd "$(dirname "$0")"; export LC_ALL=C
printf "%s\n" 14 20 37 42 50 63 71 84 98 110 121 129 | xargs -P 3 -I{} ~/attpc_spyral_0.13.0/.venv/bin/python rawthr.py {} >> rawthr.log 2>&1
echo DONE >> rawthr.log
