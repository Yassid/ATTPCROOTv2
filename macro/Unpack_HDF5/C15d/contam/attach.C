// Electron attachment test: median sqrt(dE/dx)*brho (deuteron band constant, removes the 1/brho dependence) of tracks
// with (d,d) g.s. kinematics at pattern angle 70-88 (compact in z), in bins of vertex z (pid vtxZ), per run group.
// Attachment => signal falls with drift length; the ratio far/near would change with run if the gas purity changed.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
void attach(){
  Pars D; D.ebeam=191.25; const double md=1875.613;
  std::vector<std::pair<const char*,std::vector<int>>> G={{"14-18",{14,15,17,18}},{"23-30",{23,26,27,28,30}},{"49-60",{50,51,52,53,54,55}},
    {"70-86",{70,75,80,86}},{"104-131",{104,111,118,124,131}}};
  const double ZB[]={0,150,300,450,600,750,900,1050};
  printf("vtxZ bin      "); for(int b=0;b<7;b++) printf(" %4.0f-%-4.0f",ZB[b],ZB[b+1]); printf("   ratio(750-900)/(150-300)\n");
  for(auto&[nm,runs]:G){ std::vector<double> v[7];
    for(int r:runs){ TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); if(f.IsZombie()) continue; TTree* t=(TTree*)f.Get("pid");
      int val; double br,pol,sq,z; t->SetBranchAddress("valid",&val);t->SetBranchAddress("brho",&br);t->SetBranchAddress("polar",&pol);
      t->SetBranchAddress("sqrtdEdx",&sq);t->SetBranchAddress("vtxZ",&z);
      for(Long64_t k=0;k<t->GetEntries();k++){ t->GetEntry(k); if(!val||br<=0) continue; double th=pol*180/M_PI; if(th>90) th=180-th;
        if(th<70||th>88) continue; double pp=br*299.792458; double e=exOf(D,D.ebeam,th,std::sqrt(pp*pp+md*md)-md);
        if(!std::isfinite(e)||std::fabs(e)>1) continue; for(int b=0;b<7;b++) if(z>=ZB[b]&&z<ZB[b+1]) v[b].push_back(sq*br); } }
    double m[7]; printf("%-8s     ",nm);
    for(int b=0;b<7;b++){ if(v[b].size()<30){ m[b]=0; printf("   --     "); continue; } std::nth_element(v[b].begin(),v[b].begin()+v[b].size()/2,v[b].end()); m[b]=v[b][v[b].size()/2]; printf("  %6.2f   ",m[b]); }
    printf("   %.3f\n", m[1]>0? m[5]/m[1] : 0); }
}
