#!/bin/bash
# angsub.C (constrained g.s. centroid) on: runs 37-133 (main), 49-133 and all runs (controls).
# Sequential: rkPrep reads the ABSOLUTE path ~/Data/C15d_statefit/dd_cmbins.root, which binbuild rewrites in the cwd.
# The user's dd_cmbins.root is backed up first and restored (md5 checked) at the end.

H=$(cd "$(dirname "$0")" && pwd); D=/home/yassid/Data/C15d_contam; cd /home/yassid/Data/C15d_statefit
cp -p dd_cmbins.root $D/dd_cmbins.root.orig3; M0=$(md5sum < dd_cmbins.root)
source /home/yassid/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
for spec in "37_133:$D/dd_runs37_133.root" "49_133:$D/dd_runs49_133.root"; do
  tag=${spec%%:*}; f=${spec#*:}
  root -l -b -q "$H/angsub.C(\"$f\",\"$H/angsub_$tag.txt\")" > $D/angsub_$tag.log 2>&1
done
cp -p $D/dd_cmbins.root.orig3 dd_cmbins.root
[ "$(md5sum < dd_cmbins.root)" == "$M0" ] && echo RESTORED_OK > $D/angsub.done || echo RESTORE_MISMATCH > $D/angsub.done
