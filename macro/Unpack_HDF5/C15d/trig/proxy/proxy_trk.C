// as proxy_data.C but ONLY the selected deuteron track (trackID from the dd ntuple): run event q nh proxy(DZ 5,15,40) zspan rmax
void proxy_trk(int run=110, TString out="proxytrk_run110.txt"){
  gSystem->Load("libAtReconstruction.so"); gErrorIgnoreLevel=kFatal;
  std::map<int,int> want;
  { TFile fd("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d/dd/plots_mfi/dd_kin_C15d.root"); TTree* d=(TTree*)fd.Get("dd");
    int r,e,tr; double c2,vz,ke; float ic; d->SetBranchAddress("run",&r); d->SetBranchAddress("event",&e); d->SetBranchAddress("trackID",&tr);
    d->SetBranchAddress("chi2ndf",&c2); d->SetBranchAddress("vz",&vz); d->SetBranchAddress("ke",&ke); d->SetBranchAddress("ic",&ic);
    for(Long64_t i=0;i<d->GetEntries();i++){ d->GetEntry(i); if(r==run&&c2<5&&vz>300&&vz<900&&ke>0.5&&ic>=1074&&ic<=1201) want[e]=tr; } }
  TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)f.Get("cbmsim");
  TClonesArray* pa=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pa);
  FILE* o=fopen(out,"w"); fprintf(o,"# run event q nh p5 p15 p40 zspan rmax\n");
  for(auto& kv: want){ int e=kv.first; if(e>=t->GetEntries()) continue; t->GetEntry(e); if(!pa||!pa->GetEntriesFast()) continue;
    auto* pe=(AtPatternEvent*)pa->At(0);
    for(auto& tr: pe->GetTrackCand()){ if(tr.GetTrackID()!=kv.second) continue;
      std::vector<std::pair<double,double>> H; double q=0,zl=1e9,zh=-1e9,rm=0;
      for(auto& h: tr.GetHitArray()){ auto p=h->GetPosition(); H.push_back({p.Z(),h->GetCharge()}); q+=h->GetCharge();
        zl=std::min(zl,p.Z()); zh=std::max(zh,p.Z()); rm=std::max(rm,std::hypot(p.X(),p.Y())); }
      double px[3]; int k=0; for(double DZ: {5.,15.,40.}){ std::map<int,double> s; for(auto& p:H) s[(int)std::floor(p.first/DZ)]+=p.second;
        double m=0; for(auto& x:s) m=std::max(m,x.second); px[k++]=m; }
      fprintf(o,"%d %d %.1f %zu %.1f %.1f %.1f %.1f %.1f\n",run,e,q,H.size(),px[0],px[1],px[2],zh-zl,rm); } }
  fclose(o);
}
