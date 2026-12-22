// per-run counts: Ex(15C) 4-10 at corrected theta_lab 40-60 ("fwd"), 60-70 ("mid"), and |Ex|<0.5 (gs). chi2<5, vz 300-900, IC 1074-1201 np1.
#include "../../C15p/levels_15C/scripts/exlib.h"
void perrun(){
  Pars p; p.ebeam=191.25; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  FILE* o=fopen("perrun.txt","w"); fprintf(o,"# run fwd(4-10,40-60) mid(4-10,60-70) gs(|Ex|<0.5)\n");
  for(int r=13;r<=133;r++){ TString run=Form("run_%04d",r); TString fk="/home/yassid/Data/C15d_fit_mfi/"+run+"_kin_d.root"; if(gSystem->AccessPathName(fk)) continue;
    std::map<int,std::pair<float,int>> ic; {TFile fi("/home/yassid/C15d_ic/"+run+"_ic.root"); TTree* ti=(TTree*)fi.Get("ic"); if(!ti) continue; int e,np; float v;
      ti->SetBranchAddress("evtid",&e); ti->SetBranchAddress("icmax",&v); ti->SetBranchAddress("npulse",&np); for(Long64_t i=0;i<ti->GetEntries();i++){ti->GetEntry(i); ic[e]={v,np};}}
    TFile f(fk); TTree* t=(TTree*)f.Get("kin"); int ev; double ke,th,vz,c2; long a=0,b=0,g=0;
    t->SetBranchAddress("event",&ev); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!(ke>0)||c2>5||ke<0.5||ke>18||vz<300||vz>900) continue;
      auto it=ic.find(ev); if(it==ic.end()||it->second.first<1074||it->second.first>1201||it->second.second!=1) continue;
      double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); double e=exOf(p,ebAt(p,vz,true),thc,ke); if(!std::isfinite(e)) continue;
      if(e>4&&e<10){ if(thc>40&&thc<60) a++; else if(thc>=60&&thc<70) b++; } else if(fabs(e)<0.5) g++; }
    fprintf(o,"%d %ld %ld %ld\n",r,a,b,g); }
  fclose(o);
}
