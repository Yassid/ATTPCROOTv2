// Pad-charge time profile per event, for the mesh-pulse model (method of a1954 12Be resp.py).
// For the events listed in lists/run_XXXX.txt (event numbers): sum of GetTraceIntegral of ALL hits (track candidates +
// noise hits) in 64 bins of 8 time buckets (TB 0-511).  Binary float32 per event: event nhits qtot q[64]
// -> prof/run_XXXX.bin      root -b -q 'hitprof.C(110)'
void hitprof(int run){
  gSystem->Load("libAtReconstruction.so"); gErrorIgnoreLevel=kFatal;
  std::vector<long> L; { std::ifstream in(Form("lists/run_%04d.txt",run)); long e; while(in>>e) L.push_back(e); }
  TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)f.Get("cbmsim"); if(!t){printf("NOTREE %d\n",run);return;}
  TClonesArray* pa=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pa);
  FILE* o=fopen(Form("prof/run_%04d.bin",run),"wb"); long n=0; float b[67];
  for(long e: L){ if(e<0||e>=t->GetEntries()) continue; t->GetEntry(e); for(int i=0;i<67;++i)b[i]=0; b[0]=e;
    if(pa&&pa->GetEntriesFast()){ auto*p=(AtPatternEvent*)pa->At(0);
      auto add=[&](AtHit&h){ int k=h.GetTimeStamp()/8; if(k<0||k>63) return; double q=h.GetTraceIntegral(); b[1]+=1; b[2]+=q; b[3+k]+=q; };
      for(auto&tr:p->GetTrackCand()) for(auto&h:tr.GetHitArray()) add(*h);
      for(auto&h:p->GetNoiseHits()) add(*h); }
    fwrite(b,sizeof(float),67,o); ++n; }
  fclose(o); printf("PROF %d %ld\n",run,n);
}
