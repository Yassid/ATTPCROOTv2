// Proton-leak hypothesis: re-read the gated "deuterons" as protons of the same momentum and compute Ex of 16C in
// 15C(d,p)16C. If the run-dependent Ex(15C) 4-10 excess at theta_lab 40-60 is leaked protons, Ex(16C) peaks at 0 / 1.766.
#include "../../C15p/levels_15C/scripts/exlib.h"
void pphyp(int a=14,int b=30){
  Pars p; p.ebeam=191.25; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  Pars q=p; q.mTarg=1.007825; q.mEject=1.007825; q.mResid=15.010599;
  const double md=2.014102*U_AMU, mp=1.007825*U_AMU;
  TH1D hx("hx","",60,-6,12), hg("hg","",60,-6,12);
  long n=0;
  for(int r=a;r<=b;r++){ TString run=Form("run_%04d",r); TString fk="/home/yassid/Data/C15d_fit_mfi/"+run+"_kin_d.root"; if(gSystem->AccessPathName(fk)) continue;
    std::map<int,std::pair<float,int>> ic; {TFile fi("/home/yassid/C15d_ic/"+run+"_ic.root"); TTree* ti=(TTree*)fi.Get("ic"); if(!ti) continue; int e,np; float v;
      ti->SetBranchAddress("evtid",&e); ti->SetBranchAddress("icmax",&v); ti->SetBranchAddress("npulse",&np); for(Long64_t i=0;i<ti->GetEntries();i++){ti->GetEntry(i); ic[e]={v,np};}}
    TFile f(fk); TTree* t=(TTree*)f.Get("kin"); int ev; double ke,th,vz,c2;
    t->SetBranchAddress("event",&ev); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!(ke>0)||c2>5||ke<0.5||ke>18||vz<300||vz>900) continue;
      auto it=ic.find(ev); if(it==ic.end()||it->second.first<1074||it->second.first>1201||it->second.second!=1) continue;
      double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); if(thc<40||thc>60) continue;
      double e=exOf(p,ebAt(p,vz,true),thc,ke); if(!std::isfinite(e)) continue;
      double pm=sqrt(ke*ke+2*ke*md), kp=sqrt(pm*pm+mp*mp)-mp; double ep=exOf(q,ebAt(q,vz,true),thc,kp);
      if(e>4&&e<10) {hx.Fill(ep); n++;} else if(fabs(e)<1) hg.Fill(ep); } }
  printf("runs %d-%d, theta 40-60, Ex(15C) 4-10: %ld events. Ex(15C) as 15C(p,p) on H in the gas, 1 MeV bins from -6:\n  ",a,b,n);
  printf("[under %.0f over %.0f] ",hx.GetBinContent(0),hx.GetBinContent(61)); hx.Rebin(3); for(int k=1;k<=hx.GetNbinsX();k++) printf("%.0f ",hx.GetBinContent(k)); printf("\n");
}
