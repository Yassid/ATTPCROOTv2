#!/bin/bash
# runs the three blocks sequentially, protecting the user's dd_cmbins.root
set -u
H=$(cd "$(dirname "$0")" && pwd); cd /home/yassid/Data/C15d_statefit
cp -p dd_cmbins.root /home/yassid/Data/C15d_contam/dd_cmbins.root.orig
source /home/yassid/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
for ab in "13,44" "49,87" "99,133"; do root -l -b -q "$H/blockfit.C($ab)" > /home/yassid/Data/C15d_contam/blockfit_${ab/,/_}.log 2>&1; done
cp -p /home/yassid/Data/C15d_contam/dd_cmbins.root.orig dd_cmbins.root
echo ALLDONE > /home/yassid/Data/C15d_contam/blockfit.done
