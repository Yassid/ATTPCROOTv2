#!/bin/bash
# angular distributions on the integral reconstruction, 63-run data, new simulation templates, 8 theta_cm bins 12-75
cd ~/a1954_Be12_reco_int/ang; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=~/Spyral/venv/bin/python
$PY angfit_int.py int63 intsim n int_n.json > int_n.log 2>&1 &
$PY angfit_int.py int63 intsim n,a,2n int_3.json > int_3.log 2>&1 &
wait; echo "ANG DONE $(date +%H:%M)"
