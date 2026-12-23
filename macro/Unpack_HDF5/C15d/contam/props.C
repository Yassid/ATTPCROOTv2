// Track/event properties of the run-dependent continuum. dd block ntuples (adopted selection, explorer transforms)
// joined on (run,event,trackID) with the fit kin trees (~/Data/C15d_fit_mfi/run_XXXX_kin_d.root) for ndf, vertex radius,
// phi, keXtr, and tracks per event. Regions: C = Ex 4-10 & theta_lab(corr) 40-60 ; G = |Ex|<0.5. Per 1e8 beam ions.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
#include <unordered_map>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
struct KT{ int ndf; double r,phi,keX,thX; };
void props(){
  const char* blk[3]={"13_44","49_87","99_133"}; const double neff[3]={1.3424e8,2.3759e8,3.2012e8};
  Pars A; A.ebeam=191.25; A.chi2=5; A.keLo=0.5; A.keHi=18; A.vzLo=300; A.vzHi=900; A.icLo=1074; A.icHi=1201;
  A.kcDenom=3913; A.kcPivot=-1.5; A.kcOn=true; A.ebzSlope=11; A.ebzPivot=500; A.ebzOn=true;
  const char* vn[8]={"ndf","rvtx","phi","ntrk_kin","ntrk_dd","dKeXtr","chi2","vz"};
  const int nb[8]={60,40,36,8,6,40,50,30}; const double lo[8]={0,0,-180,0.5,0.5,-2,0,300}, hi[8]={300,40,180,8.5,6.5,2,5,900};
  TFile out("props.root","RECREATE"); TH1D* H[3][2][8];
  for(int k=0;k<3;k++) for(int g=0;g<2;g++) for(int v=0;v<8;v++){
    H[k][g][v]=new TH1D(Form("b%d_%s_%s",k,g?"G":"C",vn[v]),"",nb[v],lo[v],hi[v]); }
  for(int k=0;k<3;k++){
    TFile f(Form("/home/yassid/Data/C15d_contam/dd_runs%s.root",blk[k])); TTree* t=(TTree*)f.Get("dd");
    int run,ev,tid,np; double ke,th,vz,c2; float ic;
    t->SetBranchAddress("run",&run);t->SetBranchAddress("event",&ev);t->SetBranchAddress("trackID",&tid);
    t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);t->SetBranchAddress("vz",&vz);
    t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic);t->SetBranchAddress("npulse",&np);
    // first pass: dd tracks per event
    std::unordered_map<long,int> ddn; for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); ddn[(long)run*100000000L+ev]++; }
    int cur=-1; std::unordered_map<long,KT> km; std::unordered_map<long,int> kn; long miss=0,tot=0;
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      if(c2>A.chi2||ke<A.keLo||ke>A.keHi||vz<A.vzLo||vz>A.vzHi||ic<A.icLo||ic>A.icHi) continue;
      double thf=std::fabs(th); if(thf>90) thf=180-thf;
      double thc=thCorr(A,thf,ke), eb=ebAt(A,vz,true), e=exOf(A,eb,thc,ke); if(!std::isfinite(e)) continue;
      int g=-1; if(e>4&&e<10&&thc>40&&thc<60) g=0; else if(std::fabs(e)<0.5) g=1; if(g<0) continue;
      if(run!=cur){ cur=run; km.clear(); kn.clear();
        TFile kf(Form("/home/yassid/Data/C15d_fit_mfi/run_%04d_kin_d.root",run)); TTree* kt=(TTree*)kf.Get("kin");
        if(kt){ int e2,t2,nd; double vx,vy,ph,kx,tx;
          kt->SetBranchAddress("event",&e2);kt->SetBranchAddress("trackID",&t2);kt->SetBranchAddress("ndf",&nd);
          kt->SetBranchAddress("vx",&vx);kt->SetBranchAddress("vy",&vy);kt->SetBranchAddress("phi",&ph);
          kt->SetBranchAddress("keXtr",&kx);kt->SetBranchAddress("thetaXtr",&tx);
          for(Long64_t j=0;j<kt->GetEntries();j++){ kt->GetEntry(j); km[(long)e2*1000+t2]={nd,std::hypot(vx,vy),ph,kx,tx}; kn[e2]++; } } }
      tot++; auto it=km.find((long)ev*1000+tid); if(it==km.end()){ miss++; continue; }
      const KT& q=it->second; double w=1e8/neff[k];
      double val[8]={(double)q.ndf,q.r,q.phi,(double)kn[ev],(double)ddn[(long)run*100000000L+ev],q.keX-ke,c2,vz};
      for(int v=0;v<8;v++) H[k][g][v]->Fill(val[v],w);
    }
    printf("block %s: %ld selected, %ld not found in kin\n",blk[k],tot,miss);
  }
  out.cd(); for(int k=0;k<3;k++) for(int g=0;g<2;g++) for(int v=0;v<8;v++) H[k][g][v]->Write();
  // summary: means, and the early-minus-late excess in region C
  printf("\n%-9s %10s %10s %10s | %10s %10s\n","var","C early","C late","excess","G early","G late");
  for(int v=0;v<8;v++){ TH1D* d=(TH1D*)H[0][0][v]->Clone("d"); d->Add(H[2][0][v],-1);
    printf("%-9s %10.3f %10.3f %10.3f | %10.3f %10.3f\n",vn[v],H[0][0][v]->GetMean(),H[2][0][v]->GetMean(),d->GetMean(),
           H[0][1][v]->GetMean(),H[2][1][v]->GetMean()); delete d; }
  out.Close();
}
