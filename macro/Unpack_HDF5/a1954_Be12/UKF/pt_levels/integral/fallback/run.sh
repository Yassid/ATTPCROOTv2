#!/bin/bash
R=$HOME/fair_install/ATTPCROOTv2-OpenKF; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1
SRC=$(find $R/AtReconstruction $R/AtData $R/AtTools -name '*.h' -printf '%h\n' | sort -u | tr '\n' ':'); export ROOT_INCLUDE_PATH=$SRC$R/build/include:$HOME/fair_install/FairRootInstall/include
export INC=$(echo $SRC | tr ':' '\n' | sed 's/^/-I/;/^-I$/d' | tr '\n' ' ')
cat > load.C <<E2
{ gSystem->Load("libAtTools.so"); gSystem->Load("libAtReconstruction.so"); gSystem->AddIncludePath("$INC"); gROOT->ProcessLine(".L fb.C+"); }
E2
root -l -b -q load.C > build.log 2>&1; ls fb_C.so || { tail -30 build.log; exit 1; }
I=$HOME/a1954_Be12_reco_int/in_links; S=$HOME/a1954_Be12_sim_int/reco; X=$(cat $HOME/a1954_Be12_sim_int/xscale.txt)
{ for r in $(awk '{print $1}' ../swap/events.txt | sort -un); do echo "$I/run_$(printf %04d $r)_slim.root ../swap/events.txt data_$r $r 1.0"; done
  k=0; for n in pt_gs_c0 pt_ex3368_c0 EX06000 EX07542 EX09560; do echo "$S/${n}_reco.root - sim_$n $k $X"; k=$((k+1)); done; } > jobs.txt
one(){ l=$2; [ "$l" = - ] && l=""; nice root -l -b -q load.C -e "fb(\"$1\",\"$l\",\"$3\",$4,$5)" > out/$3.log 2>&1; }; export -f one
time xargs -a jobs.txt -P 7 -L1 bash -c 'one "$@"' _
