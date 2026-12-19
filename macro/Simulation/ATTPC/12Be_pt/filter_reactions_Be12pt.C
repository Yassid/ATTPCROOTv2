/// @file filter_reactions_Be12pt.C
/// @brief Copy only the REACTION events (a primary triton or proton ejectile present) of a sim file,
///        with the FairRoot metadata, so digitisation does not spend half its time on beam-only
///        events. The AT-TPC generator alternates beam-only / reaction events.
///        Writes a side tree "orig" (new entry -> original entry) into the output.
///   root -b -q 'filter_reactions_Be12pt.C("gen/pt_gs_s5001.root","gen/pt_gs_s5001_r.root")'
///   chunk: root -b -q 'filter_reactions_Be12pt.C("gen/pt_gs_s5001_r.root","gen/pt_gs_c0.root",1000010030,0,2500)'
void filter_reactions_Be12pt(TString in, TString out, Int_t ejPdg = 1000010030, Long64_t first = 0, Long64_t last = -1)
{
   gSystem->Load("libAtSimulationData.so");
   TFile *fi = TFile::Open(in);
   TTree *t = (TTree *)fi->Get("cbmsim");
   TClonesArray *mc = nullptr;
   t->SetBranchAddress("MCTrack", &mc);
   TFile *fo = new TFile(out, "RECREATE");
   TTree *nt = t->CloneTree(0);
   Long64_t orig = 0;
   TTree *to = new TTree("orig", "filtered entry -> original entry");
   to->Branch("entry", &orig);
   // first/last select a RANGE of entries of the input (use on an already filtered file to chunk it)
   if (last < 0 || last > t->GetEntries()) last = t->GetEntries();
   for (Long64_t i = first; i < last; ++i) {
      t->GetEntry(i);
      bool react = false;
      for (int k = 0; k < mc->GetEntriesFast(); ++k) {
         auto *tr = (AtMCTrack *)mc->At(k);
         if (tr && tr->GetMotherId() == -1 && tr->GetPdgCode() == ejPdg) { react = true; break; }
      }
      if (!react) continue;
      nt->Fill(); orig = i; to->Fill();
   }
   fo->cd(); nt->Write(); to->Write();
   for (auto *k : *fi->GetListOfKeys()) {
      TString n = k->GetName();
      if (n == "cbmsim") continue;
      TObject *o = fi->Get(n); if (!o) continue; fo->cd();
      if (o->InheritsFrom("TCollection")) o->Write(n, TObject::kSingleKey); else o->Write(n);
   }
   printf("%s: %lld -> %lld reaction events -> %s\n", in.Data(), t->GetEntries(), nt->GetEntries(), out.Data());
   fo->Close(); fi->Close();
}
