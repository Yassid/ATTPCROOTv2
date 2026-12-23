// Hit clouds of migrated vs reference tracks (reco AtPatternEvent, joined on event index + trackID).
//   M = Ex 4-10, theta_lab(corr) 40-60, KE<4 (the early-run excess band); R = |Ex|<0.5, theta 78-88, KE<2 (where the
//   g.s. deficit is). Per track: nhits, fraction of hits within 20 mm of the beam axis, rmax, and the PCA polar angle of the
//   hit cloud (fit-independent) vs the fitted theta.  usage: root -l -b -q 'hitprobe.C(15)'
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
void hitprobe(int run=15,int nmax=400){
  Pars A; A.ebeam=191.25; A.kcDenom=3913; A.kcPivot=-1.5; A.kcOn=true; A.ebzSlope=11; A.ebzPivot=500; A.ebzOn=true;
  TFile fd("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d/dd/plots_mfi/dd_kin_C15d.root");
  TTree* d=(TTree*)fd.Get("dd"); int r,ev,tid; double ke,th,vz,c2; float ic;
  d->SetBranchAddress("run",&r);d->SetBranchAddress("event",&ev);d->SetBranchAddress("trackID",&tid);
  d->SetBranchAddress("ke",&ke);d->SetBranchAddress("theta",&th);d->SetBranchAddress("vz",&vz);
  d->SetBranchAddress("chi2ndf",&c2);d->SetBranchAddress("ic",&ic);
  std::vector<std::tuple<int,int,int,double>> sel; int nM=0,nR=0;
  for(Long64_t i=0;i<d->GetEntries();i++){ d->GetEntry(i); if(r!=run) continue;
    if(c2>5||ke<0.5||ke>18||vz<300||vz>900||ic<1074||ic>1201) continue;
    double thf=std::fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(A,thf,ke), e=exOf(A,ebAt(A,vz,true),thc,ke);
    if(!std::isfinite(e)) continue;
    if(e>4&&e<10&&thc>40&&thc<60&&ke<4&&nM<nmax){ sel.push_back({ev,tid,0,thf}); nM++; }
    else if(std::fabs(e)<0.5&&thc>78&&thc<88&&ke<2&&nR<nmax){ sel.push_back({ev,tid,1,thf}); nR++; } }
  std::sort(sel.begin(),sel.end());
  TFile fr(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)fr.Get("cbmsim");
  TClonesArray* pa=nullptr; t->SetBranchAddress("AtPatternEvent",&pa);
  double S[2][6]={{0}}; int N[2]={0,0};
  FILE* o=fopen(Form("hitprobe_run%d.txt",run),"w"); fprintf(o,"# grp event trackID nhits fbeam20 rmax zspan thPCA thFit\n");
  for(auto& [e,id,g,thf]:sel){ t->GetEntry(e); if(!pa||pa->GetEntries()==0) continue; auto* pe=(AtPatternEvent*)pa->At(0);
    for(auto& tr: pe->GetTrackCand()){ if(tr.GetTrackID()!=id) continue;
      auto& H=tr.GetHitArray(); int n=H.size(); if(n<3) break;
      double m[3]={0,0,0}; for(auto& h:H){ auto p=h->GetPosition(); m[0]+=p.X(); m[1]+=p.Y(); m[2]+=p.Z(); } for(double& v:m) v/=n;
      TMatrixDSym C(3); int nb=0; double rmax=0,zl=1e9,zh=-1e9;
      for(auto& h:H){ auto p=h->GetPosition(); double q[3]={p.X()-m[0],p.Y()-m[1],p.Z()-m[2]};
        for(int a=0;a<3;a++) for(int b=0;b<3;b++) C(a,b)+=q[a]*q[b];
        double rr=std::hypot(p.X(),p.Y()); if(rr<20) nb++; rmax=std::max(rmax,rr); zl=std::min(zl,p.Z()); zh=std::max(zh,p.Z()); }
      TMatrixDSymEigen E(C); auto V=E.GetEigenVectors(); double vz_=std::fabs(V(2,0)); double thp=std::acos(std::min(1.0,vz_))*180/M_PI;
      fprintf(o,"%d %d %d %d %.3f %.1f %.1f %.1f %.1f\n",g,e,id,n,double(nb)/n,rmax,zh-zl,thp,thf);
      S[g][0]+=n; S[g][1]+=double(nb)/n; S[g][2]+=rmax; S[g][3]+=zh-zl; S[g][4]+=thp; S[g][5]+=thf; N[g]++; break; } }
  fclose(o);
  for(int g=0;g<2;g++) if(N[g]) printf("run %d %s n=%d  <nhits> %.1f  <fbeam20> %.3f  <rmax> %.1f  <zspan> %.1f  <thPCA> %.1f  <thFit> %.1f\n",
     run,g?"REF g.s. 78-88":"MIGRANT 40-60",N[g],S[g][0]/N[g],S[g][1]/N[g],S[g][2]/N[g],S[g][3]/N[g],S[g][4]/N[g],S[g][5]/N[g]);
}
