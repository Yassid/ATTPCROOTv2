// Mesh-amplitude PROXY from the reconstructed hits of DATA events, to compare event by event with the measured mesh
// amplitude. proxy = max over z-slices (width DZ mm ~ drift-time bins) of the summed hit charge of ALL hits in the
// pattern event (tracks + noise hits). Writes run event ntracks nhits qtot proxy10 proxy30 proxy60 zspan
void proxy_data(int run=110, TString out="proxy_run110.txt"){
  gSystem->Load("libAtReconstruction.so"); gErrorIgnoreLevel=kFatal;
  std::set<int> want; { std::ifstream in("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d/trig/dd_events.txt"); std::string l;
    while(std::getline(in,l)){ if(l[0]=='#') continue; int r,e; sscanf(l.c_str(),"%d %d",&r,&e); if(r==run) want.insert(e);} }
  TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)f.Get("cbmsim");
  TClonesArray* pa=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pa);
  FILE* o=fopen(out,"w"); fprintf(o,"# run event ntracks nhits qtot proxy10 proxy30 proxy60 zspan\n");
  for(int e: want){ if(e>=t->GetEntries()) continue; t->GetEntry(e); if(!pa||!pa->GetEntriesFast()) continue;
    auto* pe=(AtPatternEvent*)pa->At(0); std::vector<std::pair<double,double>> H;
    for(auto& tr: pe->GetTrackCand()) for(auto& h: tr.GetHitArray()) H.push_back({h->GetPosition().Z(), h->GetCharge()});
    for(auto& h: pe->GetNoiseHits()) H.push_back({h->GetPosition().Z(), h->GetCharge()});
    double q=0,zlo=1e9,zhi=-1e9; for(auto& p:H){q+=p.second; zlo=std::min(zlo,p.first); zhi=std::max(zhi,p.first);}
    double px[3]; int k=0; for(double DZ: {10.,30.,60.}){ std::map<int,double> s; for(auto& p:H) s[(int)std::floor(p.first/DZ)]+=p.second;
      double m=0; for(auto& kv:s) m=std::max(m,kv.second); px[k++]=m; }
    fprintf(o,"%d %d %d %zu %.1f %.1f %.1f %.1f %.1f\n",run,e,(int)pe->GetTrackCand().size(),H.size(),q,px[0],px[1],px[2],zhi-zlo); }
  fclose(o);
}
