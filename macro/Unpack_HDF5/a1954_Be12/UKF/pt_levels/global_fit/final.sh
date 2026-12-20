#!/bin/bash
# final global fits with the complete simulation grid; $1 = pid of the grid's xargs
cd ~/a1954_Be12_globalfit; G=~/a1954_Be12_pt_exgrid; tail --pid=$1 -f /dev/null
echo "grid ended $(date), DONE $(grep -c DONE $G/grid.log), problems: $(grep -cE 'FAILED|WARNING' $G/grid.log)"; grep -E 'FAILED|WARNING' $G/grid.log
[ "$(grep -c DONE $G/grid.log)" = 15 ] || { echo "GRID INCOMPLETE, fits not run"; exit 1; }
W=~/fair_install/ATTPCROOTv2-OpenKF; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $W/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH="$W/build/include:$HOME/fair_install/FairRootInstall/include"
root -l -b -q "export_sim.C(\"$G\")" > export.log 2>&1; grep MISSING export.log; echo "templates: $(ls csv/sim_*_hdb_genfit.csv | wc -l) (expect 17)"
for f in csv/sim_*_hdb_genfit.csv; do for n in hdb_ctrl hdb_repo hdb_circ; do ln -sfn $(basename $f) ${f/hdb_genfit/$n}; done; done; for f in csv/sim_*_tc_genfit.csv; do ln -sfn $(basename $f) ${f/tc_genfit/tc_repo}; done
cat > jobs_final.txt <<'J'
hdb_ctrl --th 15 --hi 12 --cont n --out fin_ctrl_n12.json
hdb_ctrl --th 15 --hi 12 --out fin_ctrl_3ps12.json
hdb_ctrl --th 15 --hi 13 --out fin_ctrl_3ps13.json
hdb_ctrl --th 10 --hi 12 --out fin_ctrl_th10.json
hdb_ctrl --th 20 --hi 12 --out fin_ctrl_th20.json
hdb_ctrl --th 15 --klo 12 --hi 12 --out fin_ctrl_klo12.json
hdb_ctrl --th 15 --khi 26 --hi 12 --out fin_ctrl_khi26.json
hdb_repo --th 15 --hi 12 --out fin_repo_3ps12.json
hdb_circ --th 15 --hi 12 --out fin_circ_3ps12.json
hdb_circ --th 15 --hi 13 --out fin_circ_3ps13.json
tc_repo --th 15 --hi 12 --out fin_tc_3ps12.json
hdb_ukf --th 15 --hi 12 --out fin_ukf_3ps12.json
hdb_ctrl --th 15 --hi 13 --extra 10.57,11.76 --out fin_ctrl_ex13.json
J
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
xargs -a jobs_final.txt -P 2 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice -n 5 ~/Spyral/venv/bin/python gfit2.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
for f in fin_*.log; do echo "## $f"; grep -E '===|^  (7.5|9.5|10.57|11.76) |without|Error' $f; done
