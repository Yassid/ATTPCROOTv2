// Dump all hits (x y z, track id or -1) of listed events of one run from the reco AtPatternEvent, for event displays.
void hitdump(int run,const char* list,const char* out){
  TFile fr(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_reco.root",run)); TTree* t=(TTree*)fr.Get("cbmsim");
  TClonesArray* pa=nullptr; t->SetBranchAddress("AtPatternEvent",&pa);
  std::ifstream in(list); int e,id; FILE* o=fopen(out,"w");
  while(in>>e>>id){ t->GetEntry(e); if(!pa||!pa->GetEntries()) continue; auto* pe=(AtPatternEvent*)pa->At(0);
    for(auto& tr: pe->GetTrackCand()) for(auto& h: tr.GetHitArray()){ auto p=h->GetPosition();
      fprintf(o,"%d %d %d %.1f %.1f %.1f %.0f\n",e,id,tr.GetTrackID(),p.X(),p.Y(),p.Z(),h->GetCharge()); }
    for(auto& h: pe->GetNoiseHits()){ auto p=h->GetPosition(); fprintf(o,"%d %d -1 %.1f %.1f %.1f %.0f\n",e,id,p.X(),p.Y(),p.Z(),h->GetCharge()); } }
  fclose(o);
}
