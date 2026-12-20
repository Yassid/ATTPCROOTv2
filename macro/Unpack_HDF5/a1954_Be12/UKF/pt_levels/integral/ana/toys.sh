#!/bin/bash
# 9.5 MeV significance with the integral triton gate: 6 x 100 toys (KE 10-30) + 2 x 100 (KE 16-30)
cd ~/a1954_Be12_reco_int/ana; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=~/Spyral/venv/bin/python
{ for s in 1 2 3 4 5 6; do echo "toys/ke10_s$s.log int --only 9.5 --toys 100 --seed $s"; done; for s in 7 8; do echo "toys/ke16_s$s.log int --klo 16 --only 9.5 --toys 100 --seed $s"; done; } | xargs -P 8 -L1 sh -c 'o=$1; shift; nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FAILED $o"' _
for k in ke10 ke16; do n=$(cat toys/${k}_s*.log | grep -c '^TOY'); q=$(grep -h 'without 9.5' toys/${k}_s1.log | grep -o 'q = [0-9.]*' | cut -d' ' -f3); e=$(cat toys/${k}_s*.log | awk -v q=$q '/^TOY/{if($3>=q)k++} END{print k+0}'); echo "$k: q_obs $q, toys $n, toys with q >= q_obs: $e"; done
