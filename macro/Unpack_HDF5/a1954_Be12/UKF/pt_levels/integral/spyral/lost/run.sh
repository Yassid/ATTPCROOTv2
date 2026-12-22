#!/bin/bash
L=$HOME/spyral_be12/lost2; R=$HOME/fair_install/ATTPCROOTv2-OpenKF; cd $L
set +u; source $HOME/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH=$R/build/include:$HOME/fair_install/FairRootInstall/include
rm -f map_v2.csv; for r in $(awk '{print $1}' in.txt | sort -nu); do root -b -l -q "$HOME/spyral_be12/evmap.C($r,\"$L/map_v2.csv\",\"$L/map2/\")" 2>&1 | grep "^run"; done > evmap.log
TRGATE=$HOME/a1954_Be12_reco_int/triton_12Be_int_v2.json TRB=$HOME/a1954_Be12_reco_int/ TRMAP=$L/map_v2.csv TRIN=$L/in.txt TROUT=$L/trace.txt root -l -b -q trace.C > trace.log 2>&1
echo "TRACE DONE $(date +%H:%M) $(wc -l < trace.txt)" > done2
