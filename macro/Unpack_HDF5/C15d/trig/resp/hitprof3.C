// As hitprof.C but three profiles: hits with rho<RB mm (beam zone), other track-candidate hits, noise hits.
// Binary float32 per event: event n0 n1 n2 q0[64] q1[64] q2[64]   -> prof3/run_XXXX.bin
void hitprof3(int run, double RB=35){
  gSystem->Load("libAtReconstruction.so"); gErrorIgnoreLevel=kFatal;
  std::vector<long> L; { std::ifstream in(Form("lists/run_%04d.txt",run)); long e; while(in>>e) L.push_back(e); }
  TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)f.Get("cbmsim"); if(!t){printf("NOTREE %d\n",run);return;}
  TClonesArray* pa=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pa);
  FILE* o=fopen(Form("prof3/run_%04d.bin",run),"wb"); long n=0; float b[196];
  for(long e: L){ if(e<0||e>=t->GetEntries()) continue; t->GetEntry(e); for(int i=0;i<196;++i)b[i]=0; b[0]=e;
    if(pa&&pa->GetEntriesFast()){ auto*p=(AtPatternEvent*)pa->At(0);
      auto add=[&](AtHit&h,int c){ int k=h.GetTimeStamp()/8; if(k<0||k>63) return; if(h.GetPosition().Rho()<RB) c=0; b[1+c]+=1; b[4+64*c+k]+=h.GetTraceIntegral(); };
      for(auto&tr:p->GetTrackCand()) for(auto&h:tr.GetHitArray()) add(*h,1);
      for(auto&h:p->GetNoiseHits()) add(*h,2); }
    fwrite(b,sizeof(float),196,o); ++n; }
  fclose(o); printf("PROF3 %d %ld\n",run,n);
}
