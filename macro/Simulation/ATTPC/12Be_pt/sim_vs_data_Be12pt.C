/// @file sim_vs_data_Be12pt.C
/// @brief What a populated 12Be(p,t)10Be state looks like after the DATA chain, next to the data.
///
/// sim : hadd of ana_sim_Be12pt.C outputs (TNtuple "ev", one row per generated reaction)
/// data: dump_pt_chi2.C ntuple (TNtuple "t": ke theta ex c2n ndf ... fitter run thcm), fitter 0 ukf / 1 genfit
///
/// Prints (1) acceptance vs TRUE theta_cm (gated, fitted chi2/ndf<5), (2) the reconstructed Ex of the
/// state per theta_lab bin -- median, IQR/1.349, fraction within +-1 MeV -- i.e. the SLOPE TEST run on
/// a pure state, (3) the same split by branch (true KE < or > the loop tip). Draws a 2x3 page.
///
///   root -b -q 'sim_vs_data_Be12pt.C("ana/gs_tc_pid_genfit.root","data_tc.root",1,0.0,"gs_tc_genfit")'
double q_(std::vector<double> v, double q) { if (v.empty()) return NAN; std::sort(v.begin(), v.end()); return v[(size_t)(q * (v.size() - 1))]; }

void sim_vs_data_Be12pt(TString simFile, TString dataFile, int fitter = 1, double exState = 0.0, TString tag = "gs",
                        double c2max = 5.0)
{
   gStyle->SetOptStat(0);
   TFile fs(simFile); auto *ts = (TTree *)fs.Get("ev");
   float z, keT, thT, thcmT, ebV, gated, fit, ke, th, c2, ex, thcm;
   ts->SetBranchAddress("z", &z); ts->SetBranchAddress("keT", &keT); ts->SetBranchAddress("thT", &thT);
   ts->SetBranchAddress("thcmT", &thcmT); ts->SetBranchAddress("gated", &gated); ts->SetBranchAddress("fit", &fit);
   ts->SetBranchAddress("ke", &ke); ts->SetBranchAddress("th", &th); ts->SetBranchAddress("c2", &c2); ts->SetBranchAddress("ex", &ex);

   const int NC = 18; long gen[NC] = {0}, gat[NC] = {0}, ok[NC] = {0};
   const int NL = 8; std::vector<double> exb[NL], exSlow[NL], exFast[NL];
   auto *hEx = new TH1F("hEx", Form("%s reconstructed;E_{x} [MeV];tracks / 0.5 MeV", tag.Data()), 60, -10, 20);
   auto *hKE = new TH2F("hKE", Form("%s reco, #chi^{2}/ndf<%g;#theta_{lab} [deg];KE [MeV]", tag.Data(), c2max), 90, 0, 90, 120, 0, 120);
   auto *hRes = new TH2F("hRes", "fast vs slow;true KE [MeV];reco - true KE [MeV]", 90, 0, 90, 80, -40, 40);
   auto *hAcc = new TH1F("hAcc", "acceptance;true #theta_{cm} [deg];fraction", NC, 0, 180);
   long nGen = 0, nOk = 0;
   for (Long64_t i = 0; i < ts->GetEntries(); ++i) {
      ts->GetEntry(i);
      int b = (int)(thcmT / 10); if (b < 0 || b >= NC) continue;
      ++gen[b]; ++nGen; if (gated) ++gat[b];
      bool good = fit > 0 && c2 < c2max && !std::isnan(ex);
      if (!good) continue;
      ++ok[b]; ++nOk;
      hEx->Fill(ex); hKE->Fill(th, ke); hRes->Fill(keT, ke - keT);
      int l = (int)(th / 5); if (l >= 0 && l < NL) { exb[l].push_back(ex); (keT < 30 ? exSlow[l] : exFast[l]).push_back(ex); }
   }
   printf("\n===== %s  (fitter %s, state Ex %.3f, chi2/ndf < %g) =====\n", tag.Data(), fitter ? "GENFIT" : "UKF", exState, c2max);
   printf("generated %ld, accepted (gated + fit chi2<cut) %ld = %.1f %%\n", nGen, nOk, 100. * nOk / nGen);
   printf("\n(1) acceptance vs TRUE theta_cm\n  thcm     gen   gated%%   accepted%%\n");
   for (int b = 0; b < NC; ++b) if (gen[b]) {
      printf("  %3d-%-3d %5ld  %6.1f   %6.1f\n", 10 * b, 10 * b + 10, gen[b], 100. * gat[b] / gen[b], 100. * ok[b] / gen[b]);
      hAcc->SetBinContent(b + 1, (double)ok[b] / gen[b]);
   }
   printf("\n(2) reconstructed Ex per theta_lab bin (a real state must be FLAT at %.2f)\n", exState);
   printf("  th_lab     N   median   sigma(IQR)  |Ex-E0|<1   || slow(KE<30): N median  | fast: N median\n");
   TGraphErrors g;
   for (int l = 0; l < NL; ++l) {
      auto &v = exb[l]; if (v.size() < 5) continue;
      double md = q_(v, .5), w = (q_(v, .75) - q_(v, .25)) / 1.349; long n1 = 0; for (double e : v) n1 += std::fabs(e - exState) < 1;
      printf("  %2d-%-2d  %5zu  %7.2f  %7.2f     %5.1f%%   || %5zu %7.2f        | %5zu %7.2f\n", 5 * l, 5 * l + 5, v.size(), md, w,
             100. * n1 / v.size(), exSlow[l].size(), q_(exSlow[l], .5), exFast[l].size(), q_(exFast[l], .5));
      if (5 * l >= 10 && 5 * l < 40) { int k = g.GetN(); g.SetPoint(k, 5 * l + 2.5, md); g.SetPointError(k, 0, 1.2533 * w / std::sqrt(v.size())); }
   }
   if (g.GetN() >= 3) { auto r = g.Fit("pol1", "QS0"); printf("  median-Ex slope over theta_lab 10-40: %.3f +- %.3f MeV/deg (data: about -0.46 to -0.52)\n", r->Parameter(1), r->ParError(1)); }

   // ---- data overlay ----
   TFile fd(dataFile); auto *td = (TTree *)fd.Get("t");
   auto *hExD = new TH1F("hExD", "data;E_{x} [MeV];tracks / 0.5 MeV", 60, -10, 20);
   auto *hKED = new TH2F("hKED", "DATA;#theta_{lab} [deg];KE [MeV]", 90, 0, 90, 120, 0, 120);
   td->Draw("ex>>hExD", Form("fitter==%d&&ndf>0&&c2n<%g&&theta>=3&&theta<45", fitter, c2max), "goff");
   td->Draw("ke:theta>>hKED", Form("fitter==%d&&ndf>0&&c2n<%g", fitter, c2max), "goff");

   TCanvas c("c", "", 1500, 900); c.Divide(3, 2);
   c.cd(1); hAcc->SetLineWidth(2); hAcc->SetMaximum(1.05); hAcc->Draw("hist");
   c.cd(2); hKE->Draw("colz");
   c.cd(3); hKED->Draw("colz");
   c.cd(4); hRes->Draw("colz");
   c.cd(5); hEx->SetLineColor(kRed); hEx->SetLineWidth(2); hEx->Draw("hist");
   c.cd(6); hExD->SetLineWidth(2); hExD->Draw("hist");
   if (hExD->Integral() > 0 && hEx->Integral() > 0) { auto *hs = (TH1F *)hEx->Clone("hs"); hs->Scale(hExD->Integral() / hEx->Integral()); hs->SetLineColor(kRed); hs->Draw("hist same"); }
   for (int p : {5, 6}) { c.cd(p); for (double L : {0., 3.368, 5.96}) { auto *ln = new TLine(L, 0, L, gPad->GetUymax()); ln->SetLineStyle(2); ln->Draw(); } }
   c.SaveAs(Form("sim_vs_data_%s.png", tag.Data()));
}
