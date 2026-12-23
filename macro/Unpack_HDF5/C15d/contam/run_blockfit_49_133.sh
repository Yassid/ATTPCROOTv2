#!/bin/bash
# adopted angfinal (unmodified, via blockfit.C) on runs 49-133 (PID gate pass >= 0.9); protects the user's dd_cmbins.root
set -u
H=$(cd "$(dirname "$0")" && pwd); cd /home/yassid/Data/C15d_statefit
cp -p dd_cmbins.root /home/yassid/Data/C15d_contam/dd_cmbins.root.orig2
source /home/yassid/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
root -l -b -q "$H/blockfit.C(49,133)" > /home/yassid/Data/C15d_contam/blockfit_49_133.log 2>&1
cp -p /home/yassid/Data/C15d_contam/dd_cmbins.root.orig2 dd_cmbins.root
echo ALLDONE > /home/yassid/Data/C15d_contam/blockfit_49_133.done
