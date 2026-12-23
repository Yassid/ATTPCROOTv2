#!/bin/bash
# global fits + toys + angular for single OFF + fallback (data = reco_s1, sim = sim_fb). 2026-12-23
M=$HOME/a1954_Be12_reco_fb; PY=~/Spyral/venv/bin/python; export PY OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; cd $M/ana
{ echo "FB_th10.log gfit3.py fb --th 10 --out FB_th10.json"; echo "FB_th10_bg.log gfit3.py fb --th 10 --bg csv/data_int_he.csv --out FB_th10_bg.json"
  echo "FB_th10_16.log gfit3.py fb --th 10 --klo 16 --out FB_th10_16.json"; echo "FB_fix956.log gfit4.py fb --th 10 --fix95 9.56 --out FB_fix956.json"
  for s in 1 2 3 4 5 6; do echo "toys/s$s.log gfit3.py fb --th 10 --only 9.5 --toys 100 --seed $s"; done; } > jobs.txt
( cd $M/ang; $PY mkacc.py > mkacc.log 2>&1; for c in "n int_n" "n,a,2n int_3"; do set -- $c; nice $PY angfit_int.py fb fb $1 $2.json > $2.log 2>&1 & done; wait; for j in int_n int_3; do $PY j2ang.py $j.json > /dev/null; done; echo "ANG DONE $(date +%H:%M)" ) &
xargs -a jobs.txt -P 6 -L1 sh -c 'o=$1; shift; nice $PY "$@" > $o 2>&1 || echo "FAILED $o"' _
wait; echo "FITS DONE $(date +%H:%M)"
