#!/bin/bash
# Lower triton KE cut (Yassid 2026-12-22): global fits with KE > 6 and 8, angular distributions with KE > 6 and 8 (v2 gate, ms8, 63 runs)
cd ~/a1954_Be12_reco_int/ang_ke; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=~/Spyral/venv/bin/python; H=$PWD
( cd ../ana; for k in 6 8; do nice $PY gfit3.py v2sim --th 10 --klo $k --out V_th10_ke$k.json > V_th10_ke$k.log 2>&1 & done; wait )
for k in 6 8; do ( cd k$k; KLO=$k $PY $H/mkacc_ke.py > acc.log
  KLO=$k nice $PY $H/angfit_ke.py v2sim v2sim n int_n.json > int_n.log 2>&1 & KLO=$k nice $PY $H/angfit_ke.py v2sim v2sim n,a,2n int_3.json > int_3.log 2>&1 & wait
  for j in int_n.json int_3.json; do $PY $H/j2ang.py $j > /dev/null; done
  source ~/fair_install/FairSoft/install/bin/thisroot.sh; root -l -b -q pang.C > /dev/null 2>&1 ) & done; wait
echo "KE TEST DONE $(date +%H:%M)"
