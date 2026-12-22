// step 3: per-run g.s. (elastic) yield for the flatness test of yield / N_eff. User's saved explorer parameters
// (exlib.h), adopted vz window [300,900], IC [1074,1201] npulse 1, |Ex|<1 MeV, theta_lab 70-85 (forward theta_cm).
#include "../../C15p/levels_15C/scripts/exlib.h"
void yields_gs(double chi2=0.2, double thLo=70, double thHi=85){
  Pars p; p.ebeam=191.25; p.chi2=chi2; p.keLo=0.5; p.keHi=18; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  TFile f("../dd/plots_mfi/dd_kin_C15d.root"); TTree* t=(TTree*)f.Get("dd");
  int run,np; double ke,th,vz,c2; float ic; t->SetBranchAddress("run",&run); t->SetBranchAddress("ke",&ke); t->SetBranchAddress("theta",&th);
  t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2); t->SetBranchAddress("ic",&ic); t->SetBranchAddress("npulse",&np);
  std::map<int,long> Y, Yall;
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
    if(c2>chi2||ke<p.keLo||ke>p.keHi||vz<300||vz>900||ic<1074||ic>1201||np!=1) continue;
    double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); double e=exOf(p,ebAt(p,vz,true),thc,ke);
    if(!std::isfinite(e)) continue; Yall[run]++; if(fabs(e)<1&&thc>=thLo&&thc<thHi) Y[run]++; }
  FILE* o=fopen(Form("yields_gs_chi%g.txt",chi2),"w"); fprintf(o,"# run  Ngs(|Ex|<1, thlab %g-%g)  Nall\n",thLo,thHi);
  for(auto& kv: Yall) fprintf(o,"%d %ld %ld\n",kv.first,Y[kv.first],kv.second); fclose(o); printf("%zu runs\n",Yall.size());
}
