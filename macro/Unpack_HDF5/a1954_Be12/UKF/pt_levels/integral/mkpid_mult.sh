#!/bin/bash
# PID csv with track multiplicity (ntrk, npid) for the 75 runs -> all_int_mult.csv, points_int_mult.root.  ./mkpid_mult.sh [nproc] [run]
cd ~/a1954_Be12_reco_int || exit 1; R=$HOME/fair_install/ATTPCROOTv2-OpenKF
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
export M=$R/macro/Unpack_HDF5/a1954_Be12/UKF/pid/dump_pid_Be12.C F=$HOME/a1954_Be12_reco_hdb_slim/ O=$PWD
one(){ r=$1; [ -s pid_mult/$r.csv ] && return 0; nice root -l -b -q "$M(\"$r\",\"$O/\",\"$O/pid_mult/$r.tmp\",\"$F\",-1,-1,1050,1250,2.85,true,30,0.0,true)" > pid_mult/$r.log 2>&1
 # the first seven columns must reproduce the existing PID file exactly
 if grep -q wrote pid_mult/$r.log && cut -d, -f1-7 pid_mult/$r.tmp | cmp -s - pid/$r.csv; then mv pid_mult/$r.tmp pid_mult/$r.csv; echo "ok $r"; else echo "FAIL $r"; return 1; fi; }
export -f one
if [ -n "$2" ]; then one $2; exit; fi
ls -S run_*_reco.root | sed 's/_reco.root//' | xargs -P ${1:-6} -I{} bash -c 'one {}'
n=$(ls pid_mult/run_*.csv | wc -l); echo "csv $n/75"; [ $n -eq 75 ] || exit 1
(echo "sqrtdedx,brho,dedx,polar,arclen,npts,ic,ntrk,npid"; tail -q -n +2 pid_mult/run_*.csv) > all_int_mult.csv
cut -d, -f1-7 all_int_mult.csv | cmp - all_int.csv && echo "matches all_int.csv" || exit 1
root -l -b -q 'mk_mult.C("all_int_mult.csv","points_int_mult.root")' 2>&1 | grep tree
