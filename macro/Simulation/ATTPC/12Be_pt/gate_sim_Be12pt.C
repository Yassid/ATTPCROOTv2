/// @file gate_sim_Be12pt.C
/// @brief Simulation twin of UKF/pipeline/gate_events_Be12.C for 12Be(p,t): the SAME AtSpyralPID
///        (minPoints 30, zTieTol 0, B 2.85) and the SAME triton polygon (pid/triton_12Be.json),
///        without the IC gate (the simulation has no contaminant beam -- every event is 12Be).
///
/// mode "pid"   : keep tracks inside the production triton gate      (what the data analysis does)
/// mode "truth" : keep tracks whose MC-labelled hits are >= purity from a Z=1, A=3 particle
///                (reference for the gate efficiency; does not bias Ex)
///
/// Side products, so every fitted track can be traced back to its generated triton:
///   <outDir>/<outName>_reco.root   gated AtPatternEvent + FairRoot metadata (fitter input)
///   <outDir>/<outName>_gate.root   TTree "idx" (out entry -> reco entry) and TNtuple "trk" with
///                                  PID + truth of EVERY track seen (sqrtdEdx, brho, polar, valid,
///                                  in-gate, truth fraction of triton hits, n labelled hits, entry)
/// Reco entry i == sim entry i (FairRunAna runs over all sim events in order).
///
///   root -b -q 'gate_sim_Be12pt.C("pt_gs_hdb_reco.root","./gated/","pt_gs_hdb","pid")'
void gate_sim_Be12pt(TString inFile, TString outDir, TString outName, TString mode = "pid",
                     TString gateFile = "", Int_t minPoints = 30, Double_t purity = 0.6, Int_t minLabelled = 4,
                     // trace-integral plane: charge as in the data gate, and sqrt(dE/dx) multiplied by xScale before the
                     // polygon test (simulated integral -> data units; the ntuple keeps the unscaled value)
                     Bool_t useTraceIntegral = kFALSE, Double_t xScale = 1.0)
{
   gSystem->Load("libAtTools.so");
   gSystem->Load("libAtReconstruction.so");
   if (gateFile.IsNull())
      gateFile = TString(getenv("VMCWORKDIR")) + "/macro/Unpack_HDF5/a1954_Be12/UKF/pid/triton_12Be.json";

   // polygon loader, identical to gate_events_Be12.C
   std::ifstream in(gateFile.Data());
   if (!in) { printf("ERR: no gate %s\n", gateFile.Data()); return; }
   std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
   auto pos = s.find('[', s.find("vertices"));
   std::vector<double> nums; const char *p = s.c_str() + pos, *end = s.c_str() + s.size(); int depth = 0;
   while (p < end) { if (*p == '[') depth++; if (*p == ']') { depth--; if (depth <= 0) { ++p; break; } }
      char *np = nullptr; double v = strtod(p, &np); if (np != p) { nums.push_back(v); p = np; } else ++p; }
   auto *cut = new TCutG("tcut", nums.size() / 2);
   for (size_t i = 0, k = 0; i + 1 < nums.size(); i += 2, ++k) cut->SetPoint(k, nums[i], nums[i + 1]);

   AtTools::AtSpyralPID spy;
   spy.SetBField(2.85);
   spy.SetUseTraceIntegral(useTraceIntegral);
   printf("charge: %s, x scale %.4f\n", useTraceIntegral ? "TRACE INTEGRAL" : "peak amplitude", xScale);
   if (minPoints > 0) spy.SetMinPoints(minPoints);
   printf("gate_sim_Be12pt: mode %s, gate %s, minPoints %d\n", mode.Data(), gateFile.Data(), minPoints);

   TFile *fin = TFile::Open(inFile);
   if (!fin || fin->IsZombie()) { printf("ERR: cannot open %s\n", inFile.Data()); return; }
   TTree *t = (TTree *)fin->Get("cbmsim");
   TClonesArray *pe = nullptr; t->SetBranchAddress("AtPatternEvent", &pe);
   gSystem->mkdir(outDir.Data(), kTRUE);

   TFile *fside = new TFile(outDir + outName + "_gate.root", "RECREATE");
   Long64_t recoEntry = 0;
   TTree *idx = new TTree("idx", "gated entry -> reco/sim entry");
   idx->Branch("entry", &recoEntry);
   TNtuple *trk = new TNtuple("trk", "every PRA track", "sqrtdedx:brho:polar:valid:ingate:ftriton:nlab:entry:npts");

   TFile *fout = new TFile(outDir + outName + "_reco.root", "RECREATE", "", 1);
   TTree *nt = t->CloneTree(0);
   Long64_t nEvt = 0, nKept = 0, nSeen = 0, nTritonTruth = 0, nTritonInGate = 0;
   for (Long64_t i = 0; i < t->GetEntries(); ++i) {
      t->GetEntry(i);
      if (!pe || pe->GetEntries() == 0) continue;
      auto *pev = (AtPatternEvent *)pe->At(0);
      if (!pev) continue;
      std::vector<AtTrack> keep;
      for (auto &trc : pev->GetTrackCand()) {
         AtTrack &tr = const_cast<AtTrack &>(trc);
         ++nSeen;
         long nLab = 0, nT = 0;
         for (auto &h : tr.GetHitArray()) {
            if (!h) continue;
            const auto &mc = h->GetMCSimPointArray();
            if (mc.empty()) continue;
            ++nLab;
            if (mc[0].Z == 1 && mc[0].A == 3) ++nT;
         }
         const double fT = nLab > 0 ? double(nT) / nLab : -1;
         const bool isT = nLab >= minLabelled && fT >= purity;
         auto r = spy.Estimate(tr);
         const bool inG = r.valid && cut->IsInside(xScale * r.sqrtdEdx, r.brho);
         if (isT) ++nTritonTruth;
         if (isT && inG) ++nTritonInGate;
         trk->Fill(r.sqrtdEdx, r.brho, r.polar * TMath::RadToDeg(), r.valid, inG, fT, nLab, i, tr.GetHitArray().size());
         if ((mode == "truth" && isT) || (mode == "pid" && inG)) keep.push_back(tr);
      }
      if (keep.empty()) continue;
      nKept += keep.size();
      pev->SetTrackCand(std::move(keep));
      fout->cd();
      nt->Fill();
      recoEntry = i;
      idx->Fill();
      ++nEvt;
   }
   fout->cd();
   nt->Write();
   TList bl; for (auto b : *nt->GetListOfBranches()) bl.Add(new TObjString(b->GetName()));
   bl.Write("BranchList", TObject::kSingleKey);
   TList etb; etb.Write("TimeBasedBranchList", TObject::kSingleKey);
   if (auto *fh = fin->Get("FileHeader")) { fout->cd(); fh->Write("FileHeader"); }
   if (auto *cb = fin->Get("cbmout")) { fout->cd(); cb->Write("cbmout", TObject::kSingleKey); }
   fout->Write("", TObject::kOverwrite);
   fout->Close();
   fside->cd(); idx->Write(); trk->Write(); fside->Close();

   printf("PRA tracks seen %lld | truth tritons %lld | truth tritons inside the gate %lld (%.1f %%)\n", nSeen,
          nTritonTruth, nTritonInGate, nTritonTruth ? 100.0 * nTritonInGate / nTritonTruth : 0.);
   printf("kept (%s): %lld tracks in %lld events -> %s%s_reco.root\n", mode.Data(), nKept, nEvt, outDir.Data(),
          outName.Data());
   fin->Close();
}
