// Is the run-dependent Ex 4-10 strength a beam contaminant? IC amplitude (and ictb) of events with Ex 4-10 vs |Ex|<0.5,
// per run block, using the explorer transforms (chi2<5, vz 300-900, IC 1074-1201 npulse 1).
#include "../../C15p/levels_15C/scripts/exlib.h"
void thsplit(int a=14,int b=30){
  Pars p; p.ebeam=191.25; p.keLo=0.5; p.keHi=18; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  TH1D hg("hg","",64,1074,1202), hx("hx","",64,1074,1202); TH1D vg("vg","",6,30,90), vx("vx","",6,30,90);
  TH1D tg("tg","",50,1100,1200), tx("tx","",50,1100,1200);
  for(int r=a;r<=b;r++){ TString run=Form("run_%04d",r); TString fk="/home/yassid/Data/C15d_fit_mfi/"+run+"_kin_d.root"; if(gSystem->AccessPathName(fk)) continue;
    std::map<int,std::array<float,3>> ic; {TFile fi("/home/yassid/C15d_ic/"+run+"_ic.root"); TTree* ti=(TTree*)fi.Get("ic"); if(!ti) continue; int e,np,tb; float v;
      ti->SetBranchAddress("evtid",&e); ti->SetBranchAddress("icmax",&v); ti->SetBranchAddress("npulse",&np); ti->SetBranchAddress("ictb",&tb);
      for(Long64_t i=0;i<ti->GetEntries();i++){ti->GetEntry(i); ic[e]={v,(float)np,(float)tb};}}
    TFile f(fk); TTree* t=(TTree*)f.Get("kin"); int ev; double ke,th,vz,c2;
    t->SetBranchAddress("event",&ev); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(!(ke>0)||c2>5||ke<0.5||ke>18||vz<300||vz>900) continue;
      auto it=ic.find(ev); if(it==ic.end()) continue; float v=it->second[0]; if(v<1074||v>1201||it->second[1]!=1) continue;
      double thf=fabs(th); if(thf>90) thf=180-thf; double e=exOf(p,ebAt(p,vz,true),thCorr(p,thf,ke),ke); if(!std::isfinite(e)) continue;
      if(fabs(e)<0.5){hg.Fill(v); vg.Fill(thCorr(p,thf,ke)); tg.Fill(it->second[2]);} else if(e>4&&e<10){hx.Fill(v); vx.Fill(thCorr(p,thf,ke)); tx.Fill(it->second[2]);} } }
  printf("runs %d-%d: N gs %.0f  N 4-10 %.0f | IC mean gs %.1f rms %.1f | 4-10 mean %.1f rms %.1f | KS %.3g\n",a,b,hg.GetEntries(),hx.GetEntries(),hg.GetMean(),hg.GetRMS(),hx.GetMean(),hx.GetRMS(),hg.KolmogorovTest(&hx));
  printf("   vz mean gs %.0f  4-10 %.0f  KS %.3g | ictb gs %.1f 4-10 %.1f KS %.3g\n",vg.GetMean(),vx.GetMean(),vg.KolmogorovTest(&vx),tg.GetMean(),tx.GetMean(),tg.KolmogorovTest(&tx));
  printf("   IC quartile bins (1074-1106-1138-1170-1202) ratio 4-10/gs:"); for(int q=0;q<4;q++) printf(" %.4f",hx.Integral(q*16+1,q*16+16)/hg.Integral(q*16+1,q*16+16)); printf("\n");
  printf("   per 1e6 beam? see neff | N(4-10) thlab 30..90 step 10:"); for(int q=1;q<=6;q++) printf(" %.0f",vx.GetBinContent(q)); printf("  | gs:"); for(int q=1;q<=6;q++) printf(" %.0f",vg.GetBinContent(q)); printf("\n");
}
