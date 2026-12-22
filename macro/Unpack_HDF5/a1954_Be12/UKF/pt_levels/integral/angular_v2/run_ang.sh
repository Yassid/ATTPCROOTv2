#!/bin/bash
# angular distributions with Yassid's v2 triton gate (min samples 8 production, 63 runs), templates and acceptance from sim_int/ana_v2
cd ~/a1954_Be12_reco_int/ang_v2; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=~/Spyral/venv/bin/python
$PY mkacc.py
$PY angfit_int.py v2sim v2sim n int_n.json > int_n.log 2>&1 &
$PY angfit_int.py v2sim v2sim n,a,2n int_3.json > int_3.log 2>&1 &
wait; for j in int_n.json int_3.json; do $PY j2ang.py $j > /dev/null; done
source ~/fair_install/FairSoft/install/bin/thisroot.sh; root -l -b -q pang.C > /dev/null 2>&1; echo "ANG V2 DONE $(date +%H:%M)"
