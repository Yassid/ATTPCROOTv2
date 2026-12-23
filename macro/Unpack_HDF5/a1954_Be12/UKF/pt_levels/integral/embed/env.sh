R=$HOME/fair_install/ATTPCROOTv2-OpenKF; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $R/build/config.sh >/dev/null 2>&1
SRC=$(find $R/AtReconstruction $R/AtData $R/AtTools $R/AtSimulationData -name '*.h' -printf '%h\n' | sort -u | tr '\n' ':'); export ROOT_INCLUDE_PATH=$SRC$R/build/include:$HOME/fair_install/FairRootInstall/include
