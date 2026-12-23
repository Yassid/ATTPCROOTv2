// STUDY (not the adopted gate): add a per-run proton veto to the deuteron sample and rebuild the per-block Ex spectra.
// x = sqrt(dE/dx) / (C_run / brho) from the ungated PID cache (C_run = median sqrtdEdx*brho of the run's g.s.-kinematics
// tracks, pattern level); veto x < XCUT. dd block ntuples are copied with the veto applied to
// ~/Data/C15d_contam/dd_runs<blk>_pveto.root; then run blockspec-like binning via binbuild from a scratch dir.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/angfinal.C"
void pveto(double XCUT=0.7){
  Pars D; D.ebeam=191.25; const double md=1875.613;
  const char* blk[3]={"13_44","49_87","99_133"}; const double neff[3]={1.3424e8,2.3759e8,3.2012e8};
  TFile out(Form("blockspec_pveto%.2f.root",XCUT),"RECREATE");
  setCM(10,5,60); VZLO=300; BB_QUIET=true; static TString fo[3];
  for(int k=0;k<3;k++){
    TFile fi(Form("/home/yassid/Data/C15d_contam/dd_runs%s.root",blk[k])); TTree* t=(TTree*)fi.Get("dd");
    int run,ev,tid; t->SetBranchAddress("run",&run);t->SetBranchAddress("event",&ev);t->SetBranchAddress("trackID",&tid);
    fo[k]=Form("/home/yassid/Data/C15d_contam/dd_runs%s_pveto%.2f.root",blk[k],XCUT);
    TFile fw(fo[k],"RECREATE"); TTree* tw=t->CloneTree(0);
    int cur=-1; std::unordered_map<long,double> X; long nin=0,nveto=0,nmiss=0;
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      if(run!=cur){ cur=run; X.clear();
        TFile fp(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",run)); TTree* p=(TTree*)fp.Get("pid");
        if(p){ int e2,t2,val; double br,pol,sq; p->SetBranchAddress("event",&e2);p->SetBranchAddress("trackID",&t2);
          p->SetBranchAddress("valid",&val);p->SetBranchAddress("brho",&br);p->SetBranchAddress("polar",&pol);p->SetBranchAddress("sqrtdEdx",&sq);
          std::vector<double> cs; std::vector<std::tuple<long,double,double>> v;
          for(Long64_t j=0;j<p->GetEntries();j++){ p->GetEntry(j); if(!val||br<=0) continue;
            double th=pol*180/M_PI; if(th>90) th=180-th; double pp=br*299.792458;
            double e=exOf(D,D.ebeam,th,std::sqrt(pp*pp+md*md)-md);
            if(std::isfinite(e)&&std::fabs(e)<1&&th>70&&th<88) cs.push_back(sq*br);
            v.push_back({(long)e2*1000+t2,sq,br}); }
          double C=1; if(!cs.empty()){ std::nth_element(cs.begin(),cs.begin()+cs.size()/2,cs.end()); C=cs[cs.size()/2]; }
          for(auto&[key,sq,br]:v) X[key]=sq/(C/br); } }
      nin++; auto it=X.find((long)ev*1000+tid); if(it==X.end()){ nmiss++; tw->Fill(); continue; }
      if(it->second<XCUT){ nveto++; continue; } tw->Fill(); }
    fw.cd(); tw->Write(); fw.Close();
    printf("block %s: %ld tracks, vetoed %ld (%.2f%%), not in pid cache %ld\n",blk[k],nin,nveto,100.0*nveto/nin,nmiss);
    CFG[0].file=fo[k].Data(); CFG[0].vzHi=900; CFG[0].chi2=5.0; CFG[1].file="/nonexistent.root"; binbuild();
    TFile f("dd_cmbins.root");
    for(int i=0;i<NCM;i++){ auto* h=(TH1D*)f.Get(Form("ATTPCROOT_cm%d",i)); if(!h) continue;
      out.cd(); auto* c=(TH1D*)h->Clone(Form("b%d_cm%d",k,i)); c->Scale(1e8/neff[k]); c->Write(); }
    f.Close();
  }
  out.Close();
}
