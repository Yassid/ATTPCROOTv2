#!/bin/bash
# After regate_v3.sh <gate> <tag>: data csv, templates (central emb, systematic embB), global fits, toys, angular. ./fits_v3.sh <tag>
T=$1; D=$HOME/a1954_Be12_reco_s1; A=$HOME/a1954_Be12_reco_fb/ana; export PY=~/Spyral/venv/bin/python OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
source ~/fair_install/FairSoft/install/bin/thisroot.sh; source ~/fair_install/ATTPCROOTv2-OpenKF/build/config.sh >/dev/null 2>&1
until grep -q "REGATE $T DONE" $D/regate_$T.log; do sleep 10; done; tail -1 $D/regate_$T.log
grep -q FAIL $D/regate_$T.log && { grep FAIL $D/regate_$T.log; exit 1; }
cat > $D/ana/dump.C <<'C'
void dump(const char*r,const char*o_){ TFile f(r); auto*t=(TTree*)f.Get("t"); float b[9]; const char*n[]={"run","entry","tid","fitter","ke","theta","c2n","ndf","vz"}; for(int i=0;i<9;++i)t->SetBranchAddress(n[i],&b[i]); FILE*o=fopen(o_,"w"); for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); for(int k=0;k<9;++k)fprintf(o,"%g ",b[k]); fprintf(o,"\n");} fclose(o); }
C
cd $D/ana; root -l -b -q "dm.C(\"$D/fit_$T/\",\"$T.root\")" 2>&1 | tail -1; root -l -b -q "dump.C(\"$T.root\",\"$T.txt\")" > /dev/null 2>&1
$PY -c "
import numpy as np,mkcsv; x=mkcsv.get('$T')[0]; np.savetxt('$A/csv/data_$T.csv',x,delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
W=[('g.s.',-.7,.7),('3.37',2.6,4.1),('~6',5.5,6.9),('7.5',7.2,8.1),('9.5',9.2,10.2),('10.2-12',10.2,12)]
for n,y in (('v2',np.loadtxt('$A/csv/data_fb.csv',delimiter=',',skiprows=1)),('$T',x)):
    c=(y[:,1]>10)&(y[:,1]<42)&(y[:,2]>10)&(y[:,2]<30); e=y[c,0]; print(f'{n:5s} in cuts {c.sum()} '+' '.join(f'{w[0]} {((e>w[1])&(e<w[2])).sum()}' for w in W))"
ln -sfn data_$T.csv $A/csv/data_${T}B.csv
for s in emb embB; do o=$T; [ $s = embB ] && o=${T}B; sed -e "s#/ana/\*_genfit.root#/ana_$T/*_genfit.root#" -e "s#_$s\.csv#_$o.csv#" ~/a1954_Be12_sim_$s/export.py > ~/a1954_Be12_sim_$s/export_$T.py; $PY ~/a1954_Be12_sim_$s/export_$T.py > /dev/null; echo "templates $o $(ls $A/csv/sim_*_$o.csv | wc -l)"; done
[ "$2" = csv ] && exit
cd $A; mkdir -p toys_$T
{ echo "${T}_th10.log gfit3.py $T --th 10 --out ${T}_th10.json"; echo "${T}B_th10.log gfit3.py ${T}B --th 10 --out ${T}B_th10.json"; echo "${T}_bg.log gfit3.py $T --th 10 --bg csv/data_int_he.csv --out ${T}_bg.json"
  echo "${T}_16.log gfit3.py $T --th 10 --klo 16 --out ${T}_16.json"; echo "${T}_fix956.log gfit4.py $T --th 10 --fix95 9.56 --out ${T}_fix956.json"; for s in 1 2 3 4 5 6 7 8; do echo "toys_$T/s$s.log gfit3.py $T --th 10 --only 9.5 --toys 75 --seed $s"; done; } | xargs -P 8 -L1 sh -c 'o=$1; shift; nice $PY "$@" > $o 2>&1 || echo "FAILED $o"' _
for f in ${T}*_*.log; do echo "## $f"; grep -E "===|^  (gs|3.37|6.0|7.5|9.5) |without" $f; done
$PY -c "
import glob,re,numpy as np
from scipy.stats import norm
q=float(re.search(r'without 9.5: q = ([0-9.]+)',open('${T}_th10.log').read())[1]); t=np.array([float(l.split()[2]) for f in glob.glob('toys_$T/s*.log') for l in open(f) if l.startswith('TOY')]); n=(t>=q).sum(); p=n/len(t)
print(f'TOYS $T: q_obs {q}, {len(t)} toys, {n} at or above -> p = {p:.4f} +- {np.sqrt(n)/len(t):.4f} = {norm.isf(p) if p>0 else float(\"inf\"):.1f} sigma')"
echo "FITS $T DONE $(date +%H:%M)"
