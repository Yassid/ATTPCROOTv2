// Band position per run: median sqrt(dE/dx) of tracks in the (d,d') g.s. kinematic region (deuteron hypothesis, pattern
// angle 70-88, |Ex|<1) and of tracks in the (p,p) elastic kinematic region (proton hypothesis, same angles). Also the
// gate's sqrt(dE/dx) window at the median brho. Ungated pattern-level PID cache.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
void pidband(){
  Pars D; D.ebeam=191.25; Pars P=D; P.mTarg=1.007825; P.mEject=1.007825;
  const double md=1875.613, mp=938.272;
  int runs[]={14,15,17,18,23,26,30,50,70,104,118,131};
  printf("run | d-like g.s.: N  med sqrtdEdx  med brho | p-like elastic: N  med sqrtdEdx  med brho\n");
  for(int r:runs){ TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); TTree* t=(TTree*)f.Get("pid");
    int val; double br,pol,sq; t->SetBranchAddress("valid",&val);t->SetBranchAddress("brho",&br);
    t->SetBranchAddress("polar",&pol);t->SetBranchAddress("sqrtdEdx",&sq);
    std::vector<double> sd,bd,sp,bp;
    for(Long64_t k=0;k<t->GetEntries();k++){ t->GetEntry(k); if(!val||br<=0) continue;
      double th=pol*180/M_PI; if(th>90) th=180-th; if(th<70||th>88) continue; double pp=br*299.792458;
      double ed=exOf(D,D.ebeam,th,std::sqrt(pp*pp+md*md)-md), ep=exOf(P,P.ebeam,th,std::sqrt(pp*pp+mp*mp)-mp);
      if(std::isfinite(ed)&&std::fabs(ed)<1){ sd.push_back(sq); bd.push_back(br); }
      if(std::isfinite(ep)&&std::fabs(ep)<1){ sp.push_back(sq); bp.push_back(br); } }
    auto med=[](std::vector<double> v){ if(v.empty()) return 0.0; std::nth_element(v.begin(),v.begin()+v.size()/2,v.end()); return v[v.size()/2]; };
    printf("%3d | %6zu  %7.2f  %6.3f | %6zu  %7.2f  %6.3f\n",r,sd.size(),med(sd),med(bd),sp.size(),med(sp),med(bp)); }
}
