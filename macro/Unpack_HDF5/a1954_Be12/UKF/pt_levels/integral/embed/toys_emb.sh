#!/bin/bash
cd ~/a1954_Be12_reco_fb/ana; for s in 1 2 3 4 5 6 7 8; do echo "toys_emb/s$s.log gfit3.py emb --th 10 --only 9.5 --toys 75 --seed $s"; done | xargs -P 8 -L1 sh -c 'o=$1; shift; nice $PY "$@" > $o 2>&1 || echo "FAILED $o"' _
echo "TOYS DONE $(date +%H:%M)"
