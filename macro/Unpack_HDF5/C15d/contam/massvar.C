// PID test of the run-dependent Ex 4-10 excess: mass-like variable M = sqrt(dE/dx)*Brho (gain-matched; ∝ A for Z=1)
// from pid/points_mfi_C15d.root, joined on (run,event,trackID). Compares Ex(15C) 4-10 at theta_lab 40-60 against the
// g.s. (|Ex|<0.5, any angle), per run block.
#include "../../C15p/levels_15C/scripts/exlib.h"
void massvar(){
  Pars p; p.ebeam=191.25; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  auto key=[](int r,int e,int t){return ((Long64_t)r<<44)|((Long64_t)e<<12)|(Long64_t)(t&0xFFF);};
  std::unordered_map<Long64_t,float> M;
  { TFile f("../pid/points_mfi_C15d.root"); TTree* t=(TTree*)f.Get("pts"); float s,b; int r,e,tr;
    t->SetBranchAddress("sqrtdedx",&s); t->SetBranchAddress("brho",&b); t->SetBranchAddress("run",&r); t->SetBranchAddress("event",&e); t->SetBranchAddress("trackID",&tr);
    for(Long64_t i=0;i<t->GetEntries();i++){t->GetEntry(i); M[key(r,e,tr)]=s*b;} }
  int blk[3][2]={{14,30},{49,87},{99,133}};
  for(int k=0;k<3;k++){ TH1D hx(Form("x%d",k),"",40,6,16), hg(Form("g%d",k),"",40,6,16); long miss=0;
    for(int r=blk[k][0];r<=blk[k][1];r++){ TString run=Form("run_%04d",r); TString fk="/home/yassid/Data/C15d_fit_mfi/"+run+"_kin_d.root"; if(gSystem->AccessPathName(fk)) continue;
      std::map<int,std::pair<float,int>> ic; {TFile fi("/home/yassid/C15d_ic/"+run+"_ic.root"); TTree* ti=(TTree*)fi.Get("ic"); if(!ti) continue; int e,np; float v;
        ti->SetBranchAddress("evtid",&e); ti->SetBranchAddress("icmax",&v); ti->SetBranchAddress("npulse",&np); for(Long64_t i=0;i<ti->GetEntries();i++){ti->GetEntry(i); ic[e]={v,np};}}
      TFile f(fk); TTree* t=(TTree*)f.Get("kin"); int ev,tr; double ke,th,vz,c2;
      t->SetBranchAddress("event",&ev); t->SetBranchAddress("trackID",&tr); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
      for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!(ke>0)||c2>5||ke<0.5||ke>18||vz<300||vz>900) continue;
        auto it=ic.find(ev); if(it==ic.end()||it->second.first<1074||it->second.first>1201||it->second.second!=1) continue;
        double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); double e=exOf(p,ebAt(p,vz,true),thc,ke); if(!std::isfinite(e)) continue;
        auto m=M.find(key(r,ev,tr)); if(m==M.end()){miss++; continue;}
        if(e>4&&e<10&&thc>40&&thc<60) hx.Fill(m->second); else if(fabs(e)<0.5) hg.Fill(m->second); } }
    printf("runs %d-%d (unjoined %ld): M=sqrt(dEdx)*Brho, 0.5 bins 6..16\n  excess 4-10/40-60 (N %.0f, mean %.2f):",blk[k][0],blk[k][1],miss,hx.GetEntries(),hx.GetMean());
    for(int b=1;b<=20;b++) printf(" %.0f",hx.GetBinContent(2*b-1)+hx.GetBinContent(2*b)); printf("\n  g.s.               (N %.0f, mean %.2f):",hg.GetEntries(),hg.GetMean());
    for(int b=1;b<=20;b++) printf(" %.0f",(hg.GetBinContent(2*b-1)+hg.GetBinContent(2*b))*hx.GetEntries()/hg.GetEntries()); printf("  (scaled)\n"); }
}
