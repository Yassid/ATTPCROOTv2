#!/bin/bash
cd ~/a1954_Be12_reco_int/ana; W=~/fair_install/ATTPCROOTv2-OpenKF; source ~/fair_install/FairSoft/install/bin/thisroot.sh; source $W/build/config.sh >/dev/null 2>&1; export ROOT_INCLUDE_PATH="$W/build/include:$HOME/fair_install/FairRootInstall/include"
[ "$(ls ../fit_t/*.ok | wc -l)" = 75 ] && [ "$(ls ../fit_he/*.ok | wc -l)" = 75 ] || { echo "FITS INCOMPLETE t $(ls ../fit_t/*.ok | wc -l) he $(ls ../fit_he/*.ok | wc -l)"; grep FAIL ../fit_int.log; exit 1; }
for s in t he; do root -l -b -q "dm.C(\"$HOME/a1954_Be12_reco_int/fit_$s/\",\"$s.root\")" 2>&1 | tail -1
 root -l -b -q -e "TFile f(\"$s.root\"); auto*t=(TTree*)f.Get(\"t\"); t->SetScanField(0); float b[9]; const char*n[]={\"run\",\"entry\",\"tid\",\"fitter\",\"ke\",\"theta\",\"c2n\",\"ndf\",\"vz\"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(\"$s.txt\",\"w\"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,\"%g \",b[k]); fprintf(o,\"\\n\");} fclose(o);" >/dev/null 2>&1; echo "$s rows $(wc -l < $s.txt)"; done
PY=~/Spyral/venv/bin/python; $PY mkcsv.py || exit 1; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cat > jobs.txt <<'J'
int --out A_base.json
int --bg csv/data_int_he.csv --out B_bg.json
int --klo 16 --out C_base16.json
int --klo 16 --bg csv/data_int_he.csv --out D_bg16.json
int_vz0 --bg csv/data_int_he.csv --out E_vz0bg.json
int_he --out F_he.json
J
xargs -a jobs.txt -P 6 -L1 sh -c 'o=$(echo "$*" | sed "s/.*--out //;s/json/log/"); nice '$PY' gfit3.py "$@" > $o 2>&1 || echo "FIT FAILED $o"' _
for f in ?_*.log; do echo "## $f"; cat $f; done
