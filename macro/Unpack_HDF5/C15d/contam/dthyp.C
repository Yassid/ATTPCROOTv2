// dthyp: the region-C excess tracks recomputed as 15C(d,t)14C tritons (Brho from the pattern PID cache, triton mass,
// fitted angle) and as 15C(d,d) with the same Brho. Peaks at 14C levels => tritons.
// x = sqrtdEdx / (C_run/brho) (run's own deuteron reference) for the dd tracks in region C (Ex 4-10, theta 40-60) and G
// (|Ex|<0.5), early (13-44) vs late (99-133) block, per 1e8 beam. Also pattern polar vs fitted theta, and brho.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include <unordered_map>
void dthyp(){
  Pars A; A.ebeam=191.25; A.kcDenom=3913; A.kcPivot=-1.5; A.kcOn=true; A.ebzSlope=11; A.ebzPivot=500; A.ebzOn=true;
  Pars D; D.ebeam=191.25; const double md=1875.613;
  const char* blk[2]={"13_44","99_133"}; const double neff[2]={1.3424e8,3.2012e8};
  TH1D* hx[2][2]; TH1D* hb[2][2]; TH1D* hd[2][2];
  for(int k=0;k<2;k++) for(int g=0;g<2;g++){ hx[k][g]=new TH1D(Form("x%d%d",k,g),"",30,0,1.5); hb[k][g]=new TH1D(Form("b%d%d",k,g),"",30,0,0.6);
    hd[k][g]=new TH1D(Form("d%d%d",k,g),"",60,-5,25); }
  Pars T=D; T.mEject=3.016049; T.mResid=14.003242; const double mt=2808.921;
  for(int k=0;k<2;k++){
    TFile fi(Form("/home/yassid/Data/C15d_contam/dd_runs%s.root",blk[k])); TTree* t=(TTree*)fi.Get("dd");
    int run,ev,tid; double ke,th,vz,c2; float ic;
    t->SetBranchAddress("run",&run);t->SetBranchAddress("event",&ev);t->SetBranchAddress("trackID",&tid);
    t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);t->SetBranchAddress("vz",&vz);
    t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic);
    int cur=-1; struct P{double x,br,pol;}; std::unordered_map<long,P> X;
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      if(c2>5||ke<0.5||ke>18||vz<300||vz>900||ic<1074||ic>1201) continue;
      double thf=std::fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(A,thf,ke), e=exOf(A,ebAt(A,vz,true),thc,ke);
      if(!std::isfinite(e)) continue; int g=-1; if(e>4&&e<10&&thc>40&&thc<60) g=0; else if(std::fabs(e)<0.5) g=1; if(g<0) continue;
      if(run!=cur){ cur=run; X.clear();
        TFile fp(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",run)); TTree* p=(TTree*)fp.Get("pid");
        int e2,t2,val; double br,pol,sq; p->SetBranchAddress("event",&e2);p->SetBranchAddress("trackID",&t2);
        p->SetBranchAddress("valid",&val);p->SetBranchAddress("brho",&br);p->SetBranchAddress("polar",&pol);p->SetBranchAddress("sqrtdEdx",&sq);
        std::vector<double> cs; std::vector<std::tuple<long,double,double,double>> v;
        for(Long64_t j=0;j<p->GetEntries();j++){ p->GetEntry(j); if(!val||br<=0) continue;
          double tp=pol*180/M_PI; if(tp>90) tp=180-tp; double pp=br*299.792458; double ee=exOf(D,D.ebeam,tp,std::sqrt(pp*pp+md*md)-md);
          if(std::isfinite(ee)&&std::fabs(ee)<1&&tp>70&&tp<88) cs.push_back(sq*br); v.push_back({(long)e2*1000+t2,sq,br,tp}); }
        std::nth_element(cs.begin(),cs.begin()+cs.size()/2,cs.end()); double C=cs[cs.size()/2];
        for(auto&[key,sq,br,tp]:v) X[key]={sq/(C/br),br,tp}; }
      auto it=X.find((long)ev*1000+tid); if(it==X.end()) continue; double w=1e8/neff[k];
      hx[k][g]->Fill(it->second.x,w); hb[k][g]->Fill(it->second.br,w); { double pp=it->second.br*299.792458; double kt=std::sqrt(pp*pp+mt*mt)-mt; double et=exOf(T,ebAt(A,vz,true),thc,kt); if(std::isfinite(et)) hd[k][g]->Fill(et,w); } }
  }
  printf("Ex(14C) as tritons, region C, per 1e8 beam (0.5 MeV bins)\n  Ex     early   late   excess\n");
  for(int b=1;b<=60;b++){ double e=hd[0][0]->GetBinContent(b), l=hd[1][0]->GetBinContent(b); if(e+l>0.5) printf("  %5.2f %6.1f %6.1f %6.1f\n",hd[0][0]->GetBinLowEdge(b),e,l,e-l); }
}
