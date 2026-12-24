// ana_sim_Be12pt.C for 12Be(p,p): truth = primary proton, no residual needed
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF/pp/ex_Be12.C"

void ana_pp(TString simFile, TString fitDir, TString name, TString outFile)
{
   TString fitter="genfit"; double resEx=0, Ebeam=155.0;
   gSystem->Load("libAtSimulationData.so");
   const double u = 931.49401, mB = 12.026921 * u, mp = 1.007825 * u, mt = 1.007825 * u, m4 = 12.026921 * u;

   // ---- truth per sim entry ----
   TFile *fs = TFile::Open(simFile);
   TTree *ts = (TTree *)fs->Get("cbmsim");
   TClonesArray *mc = nullptr;
   ts->SetBranchAddress("MCTrack", &mc);
   const Long64_t NS = ts->GetEntries();
   struct Tru { double z = -1, ke = -1, th = -1, thcm = -1, ebv = -1; };
   std::vector<Tru> tru(NS);
   for (Long64_t i = 0; i < NS; ++i) {
      ts->GetEntry(i);
      double Et = -1, Er = -1;
      Tru T;
      for (int k = 0; k < mc->GetEntriesFast(); ++k) {
         auto *tr = (AtMCTrack *)mc->At(k);
         if (!tr || tr->GetMotherId() != -1) continue;
         double px = tr->GetPx() * 1000, py = tr->GetPy() * 1000, pz = tr->GetPz() * 1000;
         double p2 = px * px + py * py + pz * pz;
         if (tr->GetPdgCode() == 2212) {
            Et = std::sqrt(p2 + mt * mt);
            T.ke = Et - mt;
            T.th = std::acos(pz / std::sqrt(p2));
            T.z = tr->GetStartZ() * 10.0;
         } else if (tr->GetPdgCode() == 1000040100) {
            Er = std::sqrt(p2 + (m4 + resEx) * (m4 + resEx));
         }
      }
      if (Et < 0) continue;
      T.ebv = 159.5 - 9.1 * T.z / 1000;
      T.thcm = std::get<1>(kine_2b(mB, mp, mt, m4 + resEx, T.ebv, T.th, T.ke));
      tru[i] = T;
   }

   // ---- gated -> sim entry map ----
   TFile *fg = TFile::Open(fitDir + name + "_gate.root");
   if (!fg || fg->IsZombie()) fg = TFile::Open(fitDir + "../" + name + "_gate.root");
   TTree *ti = (TTree *)fg->Get("idx");
   Long64_t ent = 0;
   ti->SetBranchAddress("entry", &ent);
   std::vector<Long64_t> map(ti->GetEntries());
   for (Long64_t j = 0; j < ti->GetEntries(); ++j) { ti->GetEntry(j); map[j] = ent; }
   std::vector<char> gated(NS, 0);
   for (auto e : map) if (e >= 0 && e < NS) gated[e] = 1;

   // ---- fitted tracks ----
   struct Fit { double ke = -1, th = -1, c2 = 1e9, ex = NAN, thcm = NAN; int ok = 0; };
   std::vector<Fit> fit(NS);
   TFile *ff = TFile::Open(fitDir + name + "_" + fitter + ".root");
   TTree *tf = (TTree *)ff->Get("cbmsim");
   TClonesArray *te = nullptr;
   tf->SetBranchAddress("AtTrackingEvent", &te);
   if (tf->GetEntries() != (Long64_t)map.size())
      printf("\033[1;31mWARNING: fit entries %lld != gated entries %zu -- entry alignment broken\033[0m\n",
             tf->GetEntries(), map.size());
   for (Long64_t j = 0; j < tf->GetEntries() && j < (Long64_t)map.size(); ++j) {
      tf->GetEntry(j);
      if (te->GetEntries() == 0) continue;
      auto *ev = (AtTrackingEvent *)te->At(0);
      if (!ev) continue;
      Long64_t e = map[j];
      for (auto &ft : ev->GetFittedTracks()) {
         if (!ft) continue;
         auto &k = ft->GetKinematics();
         double ndf = ft->GetTrackMetadata()->GetNdf(), c2 = ndf > 0 ? ft->GetTrackMetadata()->GetChi2() / ndf : 1e9;
         if (!(k.kineticEnergy > 0 && k.kineticEnergy < 1000)) continue;
         if (c2 < fit[e].c2) {
            fit[e].c2 = c2; fit[e].ke = k.kineticEnergy; fit[e].th = k.theta; fit[e].ok = 1;
            auto r = kine_2b(mB, mp, mt, m4, Ebeam, k.theta, k.kineticEnergy);
            fit[e].ex = std::get<0>(r); fit[e].thcm = std::get<1>(r);
         }
      }
   }

   TFile fo(outFile, "RECREATE");
   TNtuple nt("ev", "one row per generated reaction",
              "z:keT:thT:thcmT:ebV:gated:fit:ke:th:c2:ex:thcm");
   long nR = 0, nG = 0, nF = 0, nF5 = 0;
   for (Long64_t i = 0; i < NS; ++i) {
      if (tru[i].ke < 0) continue;
      ++nR; nG += gated[i]; nF += fit[i].ok; nF5 += (fit[i].ok && fit[i].c2 < 5);
      float row[12] = {(float)tru[i].z, (float)tru[i].ke, (float)(tru[i].th * TMath::RadToDeg()), (float)tru[i].thcm,
                       (float)tru[i].ebv, (float)gated[i], (float)fit[i].ok, (float)fit[i].ke,
                       (float)(fit[i].th * TMath::RadToDeg()), (float)fit[i].c2, (float)fit[i].ex, (float)fit[i].thcm};
      nt.Fill(row);
   }
   nt.Write();
   printf("%s %s: reactions %ld | gated %ld (%.1f%%) | fitted %ld | chi2/ndf<5 %ld (%.1f%%)  -> %s\n", name.Data(),
          fitter.Data(), nR, nG, 100. * nG / nR, nF, nF5, 100. * nF5 / nR, outFile.Data());
}
