/// @file gate_draw_Be12.C
/// @brief Buttoned PID gate drawer for a1954 12Be+p, all species. Ported 2026-12-20 from
///        C15d/pid/gate_draw_C15d.C (axis ranges, binning, theta window, locus bins, Ex guide) with
///        the 12Be masses. New here: the IC window is a live control and the adopted triton gate is
///        overlaid. Supersedes gate_draw_pt_Be12.C, which has none of these controls.
/// Launch with pid/open_gate_draw.sh [species]. Reads pid/plots/points_Be12_mp30.root (no fit needed).
/// NOT gain matched. Stored polar = 180 - theta_lab. A gate drawn here is valid at fMinPoints 30 only.
#include <vector>

/// Brho(theta_lab) for a two-body channel at Ebeam, so the tracks that MUST be selected can be
/// marked on the PID plane itself. Without this the gate is drawn on a band whose identity is a
/// guess -- which is exactly how a low-rigidity polygon got fitted for a whole night.
/// Brho(theta_lab) for 12Be(p,t)10Be at Ebeam, so the tracks that MUST be selected can be marked
/// on the PID plane itself. exStar lets a locus be drawn for an excited 12C state as well.
/// Brho(theta_lab) for any two-body channel on the 12Be beam. m3Amu/m4Amu default to the (p,t)
/// triton and 12C; passing the deuteron and 13C draws the 14C(p,d)13C band instead, which is the
/// contaminant sitting next to the tritons on this plane.
static double brhoBe12(double thlab, double Eb = 159.75, double exStar = 0.0,
                          double m3Amu = 1.007825, double m4Amu = 12.026921)
{
   const double u = 931.49401;
   const double m1 = 12.026921 * u;   // 12Be beam
   const double m2 = 1.00782503 * u;  // proton target (ATOMIC masses throughout: the electrons
                                      // cancel side to side, and mixing atomic with nuclear here
                                      // is a ~0.5 MeV error that looks like a calibration offset)
   const double m3 = m3Amu * u;       // ejectile
   const double m4 = m4Amu * u + exStar;      // residual
   double E1 = Eb + m1, pb = std::sqrt(E1 * E1 - m1 * m1), thr = thlab * TMath::DegToRad(), best = -1;
   for (double ke = 0.2; ke < 170; ke += 0.05) {
      double E3 = ke + m3, p3 = std::sqrt(E3 * E3 - m3 * m3), E4 = E1 + m2 - E3;
      double px = p3 * std::sin(thr), pz = p3 * std::cos(thr);
      double m4x2 = E4 * E4 - (px * px + (pb - pz) * (pb - pz));
      if (m4x2 < 0) continue;
      if (std::fabs(std::sqrt(m4x2) - m4) < 0.06) best = ke;
   }
   if (best < 0) return -1;
   return std::sqrt(2 * m3 * best + best * best) / 299.792458;
}

/// The locus as a curve, in whichever polar convention is asked for. flip = true means the stored
/// polar angle is 180 - theta_lab, which is what the a1975 drawer assumed; it is an ARGUMENT here
/// because the convention is exactly the kind of thing that is wrong silently.
static TGraph *dpLocusGraph(bool flip, double Eb, double exStar, int colour,
                            double m3Amu = 1.007825, double m4Amu = 12.026921)
{
   // Eb <= 0 means the beam energy is not established, and a locus drawn at a guessed energy is
   // worse than none: it invites a gate onto a curve that is in the wrong place. Return nothing.
   if (!(Eb > 0))
      return nullptr;
   auto *g = new TGraph();
   // 0.25 deg: the curve has to be finer than the finest grid the panel can be set to,
   // or a smooth locus renders as a staircase over a finely binned map.
   for (double th = 1; th <= 179; th += 0.25) {
      double b = brhoBe12(th, Eb, exStar, m3Amu, m4Amu);
      if (b <= 0) continue;
      g->SetPoint(g->GetN(), flip ? 180.0 - th : th, b);
   }
   g->SetLineColor(colour);
   g->SetLineWidth(3);
   return g;
}


/// Ejectile and residual masses for the species being gated: the compound is 12Be + p (Z 5, A 13).
static void be12ChannelMasses(int Z, int A, double &m3Amu, double &m4Amu)
{
   struct E { int Z, A; double m3, m4; };
   static const E tab[] = {
      {1, 1, 1.00782503, 12.026921},    // (p,p')  -> 12Be
      {1, 2, 2.01410178, 11.021661},    // (p,d)   -> 11Be
      {1, 3, 3.01604928, 10.013534},    // (p,t)   -> 10Be
      {2, 3, 3.01602932, 10.035483},    // (p,3He) -> 10Li
      {2, 4, 4.00260325, 9.026790},     // (p,a)   -> 9Li
   };
   for (const auto &e : tab)
      if (e.Z == Z && e.A == A) { m3Amu = e.m3; m4Amu = e.m4; return; }
   // unknown ejectile: fall back to the mass number, which is right to ~0.1 % and better than
   // silently drawing the proton channel
   m3Amu = A;
   m4Amu = 13 - A;
}

/// Expected band in (sqrt(dE/dx), Brho): Bethe formula in hydrogen (I = 19.2 eV), nuclear masses. One common
/// factor (the "line scale" control) turns it into readout units, so the RELATIVE positions of the species are theory.
struct Be12Line { const char *name, *label; int Z; double mAmu; int colour; bool on; };
static double lineX(int Z, double mAmu, double brho)
{
   const double me = 0.510999, p = Z * brho * 299.792458, m = mAmu * 931.494, b = p / std::sqrt(p * p + m * m);
   const double g2 = 1 / (1 - b * b);
   return std::sqrt(Z * Z / (b * b) * std::max(std::log(2 * me * 1e6 * b * b * g2 / 19.2) - b * b, 0.3));
}

class Be12GateDraw : public TObject {
public:
   Be12GateDraw(TString outJson, TString cache, TString refP, TString refD, double xMax, double yMax,
              double icLo, double icHi, bool showLocus, double eBeam, bool flipPolar, int Z, int A, TString refT, TString tag, double lineK)
      : fLineK(lineK), fTag(tag), fOut(outJson), fXmax(xMax), fYmax(yMax), fIcLo(icLo), fIcHi(icHi), fShowLocus(showLocus),
        fEbeam(eBeam), fFlip(flipPolar), fZ(Z), fA(A)
   {
      be12ChannelMasses(fZ, fA, fM3, fM4);
      printf("channel: ejectile Z=%d A=%d (m3 %.6f u), residual m4 %.6f u\n", fZ, fA, fM3, fM4);

      fH = new TH2F("hpt",
                    Form("a1954 ^{12}Be PID, %s  --  draw the gate"
                         ";#sqrt{dE/dx};B#rho [T#upointm]",
                         (icLo >= 0 && icHi > icLo) ? Form("IC [%.0f,%.0f]", icLo, icHi) : "IC gate OFF"),
                    300, 0, xMax, 300, 0, yMax);
      fXhi = xMax; fYhi = yMax;
      Load(cache);
      if (fOnLocus && fShowLocus)
         printf("=== %d tracks lie on the g.s. locus (+-%.0f%%), drawn as red dots ===\n",
                fOnLocus->GetN(), 100 * fLocusTol);
      fRefP = LoadRef(refP, kRed + 1, "proton gate");
      fRefD = LoadRef(refD, kGreen + 2, "deuteron gate");
      fRefT = LoadRef(refT, kBlack, "current triton gate");
      if (fRefT) fRefT->SetLineWidth(3);
      MakeGui();
      Redraw();
   }

   void DrawGate()
   {
      fCanvas->cd();
      printf("\n>>> click polygon vertices, DOUBLE-CLICK to close\n");
      TCutG *c = (TCutG *)fCanvas->WaitPrimitive("CUTG", "CutG");
      if (!c) {
         printf("no cut drawn\n");
         return;
      }
      fNew = (TCutG *)c->Clone("newgate");
      fNew->SetLineColor(kGreen + 2);
      fNew->SetLineWidth(3);
      // The drawn cut belongs to the pad: unlink before deleting, or the next Redraw walks a
      // dangling pointer -- the "realloc(): invalid next size" that has eaten a finished gate.
      if (fCanvas->GetListOfPrimitives())
         fCanvas->GetListOfPrimitives()->Remove(c);
      delete c;
      Save(); // save FIRST -- a polygon that exists only in memory is one segfault from gone
      Evaluate();
      Redraw();
   }

   void Evaluate()
   {
      // no new polygon yet: check the adopted triton gate instead of doing nothing
      TCutG *cut = fNew ? fNew : fRefT;
      if (!cut) {
         fLabel->SetText("  Draw a gate first.");
         return;
      }
      long in = 0;
      double pmin = 1e9, pmax = -1e9;
      for (size_t i = 0; i < fX.size(); ++i)
         if (cut->IsInside(fX[i], fY[i])) {
            ++in;
            pmin = std::min(pmin, (double)fPol[i]);
            pmax = std::max(pmax, (double)fPol[i]);
         }
      TString m = Form("  %s gate keeps %ld / %zu tracks = %.1f %%   polar %.0f-%.0f deg", fNew ? "NEW" : "CURRENT", in, fX.size(),
                       fX.empty() ? 0.0 : 100.0 * in / fX.size(), in ? pmin : 0., in ? pmax : 0.);
      fLabel->SetText(m);
      printf("%s\n", m.Data());
   }

   /// Brho vs polar angle for the SELECTED tracks: the check that says whether the band is the
   /// right one. Shown against the whole sample so the selection is visible in context.
   void LocusCheck()
   {
      // no new polygon yet: check the adopted triton gate instead of doing nothing
      TCutG *cut = fNew ? fNew : fRefT;
      if (!cut) {
         fLabel->SetText("  Draw a gate first.");
         return;
      }
      fLabel->SetText(fNew ? "  Locus check of the NEW gate" : "  Locus check of the CURRENT triton gate (no new gate drawn)");
      for (const char *n : {"hin", "hall", "px"})
         delete gDirectory->FindObject(n);
      delete gROOT->GetListOfCanvases()->FindObject("clocus"); // reopen cleanly every time
      auto *c2 = new TCanvas("clocus", "Brho vs polar -- inside the gate", 1000, 780);
      // Binning: the selected sample is a few thousand tracks over a narrow Brho band, so a grid
      // that is too fine puts ~0.2 counts in a typical bin and the locus reads as noise -- that is
      // why this was coarsened to 180x120 once. It is now a CONTROL ("locus bins" on the bar),
      // because the right value depends on how many tracks the gate selects: a gate holding
      // 140k tracks can carry 0.25 deg bins that a 3k gate cannot. The Brho range stays clipped to
      // what the GATE actually spans (padded 20 %), so the finer bins are spent on the band rather
      // than on empty axis. colz, not markers -- markers hide density.
      double ylo = 1e9, yhi = -1e9;
      for (size_t i = 0; i < fX.size(); ++i)
         if (cut->IsInside(fX[i], fY[i])) {
            ylo = std::min(ylo, (double)fY[i]);
            yhi = std::max(yhi, (double)fY[i]);
         }
      if (ylo > yhi) {
         printf("gate selects nothing\n");
         return;
      }
      double pad = 0.2 * (yhi - ylo) + 1e-3;
      ylo = std::max(0.0, ylo - pad);
      yhi = yhi + pad;
      auto *hin = new TH2F("hin",
                           Form("B#rho vs polar, INSIDE the gate  (%zu tracks)"
                                ";#theta_{polar} [deg];B#rho [T#upointm]",
                                fX.size()),
                           fLocNbx, 0, 180, fLocNby, ylo, yhi);
      auto *hall = new TH2F("hall", "", fLocNbx, 0, 180, fLocNby, ylo, yhi);
      long nin = 0;
      for (size_t i = 0; i < fX.size(); ++i) {
         hall->Fill(fPol[i], fY[i]);
         if (cut->IsInside(fX[i], fY[i])) {
            hin->Fill(fPol[i], fY[i]);
            ++nin;
         }
      }
      hin->SetTitle(Form("B#rho vs polar, INSIDE the gate  (%ld tracks)"
                         ";#theta_{polar} [deg];B#rho [T#upointm]",
                         nin));
      c2->Divide(1, 2);
      c2->cd(1);
      gPad->SetLogz();
      gPad->SetRightMargin(0.13);
      hin->SetStats(0);
      hin->SetMinimum(0.8);
      hin->Draw("colz");
      // THE POINT OF THIS PANEL: the selected cloud must lie ON a kinematic curve. Both polar
      // conventions are drawn because which one the data uses is exactly what silently goes wrong
      // -- solid is the convention in use (flipPolar), dashed is the other one. If the selection
      // follows the DASHED curve, the flipPolar argument is set the wrong way round.
      auto *gUse = dpLocusGraph(fFlip, fEbeam, 0.0, kRed + 1, fM3, fM4);
      auto *gAlt = dpLocusGraph(!fFlip, fEbeam, 0.0, kGray + 2, fM3, fM4);
      gAlt->SetLineStyle(2);
      gAlt->Draw("L same");
      gUse->Draw("L same");
      // A second locus at finite Ex, so the g.s. band can be told from its neighbours.
      // ⚠ This was 3.368 -- the 12C 2+, inherited from the (p,t) drawer this file was ported from
      // and MEANINGLESS against a 15C residual (levels 0, 0.740, 3.103, 4.220, 4.657). The a1975
      // drawer hit the same inherited constant and fixed it there; this copy never got the fix.
      // Now adjustable in the GUI rather than compiled in, because which level is worth drawing
      // depends on what you are trying to separate.
      TGraph *gEx = (fExGuide > 0) ? dpLocusGraph(fFlip, fEbeam, fExGuide, kMagenta + 1, fM3, fM4) : nullptr;
      if (gEx) { gEx->SetLineStyle(7); gEx->Draw("L same"); }
      auto *leg = new TLegend(0.60, 0.72, 0.88, 0.88);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->AddEntry(gUse, Form("g.s. locus, E_{b}=%.2f", fEbeam), "l");
      if (gEx) leg->AddEntry(gEx, Form("E_{x} = %.3f MeV", fExGuide), "l");
      leg->AddEntry(gAlt, "other polar convention", "l");
      leg->Draw();
      c2->cd(2);
      gPad->SetRightMargin(0.13);
      // the polar projection of the selection: where in angle the gate actually lives
      auto *px = hin->ProjectionX("px");
      px->SetTitle("polar angle of the selected tracks;#theta_{polar} [deg];tracks");
      px->SetLineColor(kRed + 1);
      px->SetLineWidth(2);
      px->SetStats(0);
      px->Draw("hist");
      c2->Modified();
      c2->Update();
      printf("locus check drawn: grey = all tracks, red = inside the gate\n");
   }

   void Save()
   {
      if (!fNew) {
         printf("no gate drawn -- nothing to save\n");
         return;
      }
      // ★ THE FILENAME FOLLOWS THE NAME FIELD, so there is ONE source of truth. Previously the
      // path came from the launcher argument while the name field was independent, so typing
      // "proton_C15d" while the drawer had been opened for the deuteron wrote a gate called
      // proton_C15d into deuteron_C15d.json -- with the deuteron's Z and A. Both files then
      // disagreed with their own contents, and only a band-position measurement could tell which
      // was which.
      TString outPath = fOut;
      TString typed = fName->GetText();
      // ...and the SPECIES follows it too. Deriving the filename from the name while leaving Z/A
      // on the launcher's value still lets proton_C15d.json be written with the deuteron's A=2,
      // which is exactly the half-fix that hides the problem instead of removing it.
      {
         TString low = typed;
         low.ToLower();
         struct { const char *key; int Z, A; } kSpecies[] = {
            {"proton", 1, 1}, {"deuteron", 1, 2}, {"triton", 1, 3}, {"3he", 2, 3}, {"alpha", 2, 4},
            {"4he", 2, 4}};
         for (auto &sp : kSpecies)
            if (low.Contains(sp.key)) {
               if (fZ != sp.Z || fA != sp.A) {
                  printf("\033[1;33mnote: name '%s' implies Z=%d A=%d; overriding the Z=%d A=%d this "
                         "drawer was opened with.\033[0m\n", typed.Data(), sp.Z, sp.A, fZ, fA);
                  fZ = sp.Z;
                  fA = sp.A;
               }
               break;
            }
      }
      typed = typed.Strip(TString::kBoth);
      if (typed.Length()) {
         TString dirPart = gSystem->DirName(fOut.Data());
         outPath = (dirPart.Length() && dirPart != ".") ? dirPart + "/" + typed + ".json" : typed + ".json";
         if (outPath != fOut)
            printf("\033[1;33mnote: writing to %s (from the name field), not %s\033[0m\n",
                   outPath.Data(), fOut.Data());
      }
      // ★ NEVER SILENTLY REPLACE A DIFFERENT GATE. Following the name field means a Save can now
      // land on a file the drawer was not opened for -- which is how a triton polygon, saved once
      // under the name "proton_C15d" while the name was being corrected, overwrote the real proton
      // gate. The old polygon is kept as .bak and the replacement is announced.
      if (!gSystem->AccessPathName(outPath.Data())) {
         TString bak = outPath + ".bak";
         gSystem->CopyFile(outPath.Data(), bak.Data(), kTRUE);
         printf("\033[1;31mNOTE: %s already existed and has been REPLACED. Previous version kept as "
                "%s -- check you did not mean a different file.\033[0m\n", outPath.Data(), bak.Data());
      }
      FILE *f = fopen(outPath.Data(), "w");
      if (!f) {
         printf("cannot write %s\n", outPath.Data());
         return;
      }
      // Z and A are NOT decoration: without them the loader cannot tell one polygon from another
      // when several are open, and the wrong one gets applied.
      // ★ Z, A AND THE AXIS NAME WERE HARDCODED TO THE a1954 (p,t) TRITON in the macro this was
      // ported from, so the first gate drawn here saved as a triton with the wrong axis label
      // while the plot on screen said proton. They are parameters now.
      //
      // xaxis is "sqrt_dEdx": that is the spyral_utils Cut2D spelling AtCut2D and
      // apply_gate_C15d.C expect. "sqrtdedx" is a different string and makes the consumer warn
      // that the gate may be for another observable.
      fprintf(f, "{\n    \"name\": \"%s\",\n    \"xaxis\": \"sqrtdedx\",\n    \"yaxis\": \"brho\",\n",
              fName->GetText());
      fprintf(f, "    \"Z\": %d,\n    \"A\": %d,\n    \"vertices\": [\n", fZ, fA);
      int np = fNew->GetN();
      for (int i = 0; i < np; ++i) {
         double x, y;
         fNew->GetPoint(i, x, y);
         fprintf(f, "        [%.4f, %.4f]%s\n", x, y, (i == np - 1) ? "" : ",");
      }
      fprintf(f, "    ]\n}\n");
      fclose(f);
      printf("saved %d vertices (Z=%d A=%d) -> %s\n", np, fZ, fA, outPath.Data());
      fLabel->SetText(Form("  saved %d vertices, Z=%d A=%d -> %s", np, fZ, fA, outPath.Data()));
   }

   void SavePNG()
   {
      gSystem->mkdir("pid/plots", kTRUE);
      fCanvas->SaveAs("pid/plots/gate_draw_Be12.png");
      printf("saved pid/plots/gate_draw_Be12.png\n");
   }

   /// Toggle the red locus markers. They are OFF by default: they are an orientation aid, and
   /// while placing vertices they sit exactly where the cursor needs to be and obscure the band
   /// being enclosed. The kinematic CURVE is a separate object and stays drawn either way, so
   /// turning these off does not remove the band's identity.
   /// Refill the displayed plane from the points already in memory, keeping only tracks inside
   /// the laboratory-angle window. This is a DISPLAY filter and a diagnostic: the clutter on the
   /// plane is dominated by tracks the physics analysis never uses -- the recoil proton of
   /// 14C(p,p') emerges at theta_lab < 90 deg, and 14C(p,t) tritons at 8-24 deg, so anything
   /// outside that is either a beam-like track, a fragment, or a piece of a track that
   /// pattern recognition split. Narrowing the window shows how much of the plane is which.
   /// Refill the displayed plane from the points already in memory. Both the angle window and the
   /// axis controls go through here, so the two cannot get out of step -- an earlier version had
   /// the angle cut refill and the axis change rebuild, and a rebuild silently dropped the angle
   /// cut that was showing on screen.
   long FillPlane()
   {
      fH->Reset();
      long kept = 0;
      for (size_t i = 0; i < fX.size(); ++i) {
         double thLab = fFlip ? 180.0 - fPol[i] : fPol[i];
         if (thLab < fThLo || thLab > fThHi) continue;
         fH->Fill(fX[i], fY[i]);
         ++kept;
      }
      return kept;
   }

   /// Rebuild the histogram on new limits or binning, then refill. The POINTS are untouched: this
   /// only changes how they are displayed, so it is free to use as often as wanted and it can
   /// never alter what a gate selects.
   void ApplyAxes()
   {
      if (fEXlo) fXlo = fEXlo->GetNumber();
      if (fEXhi) fXhi = fEXhi->GetNumber();
      if (fEYlo) fYlo = fEYlo->GetNumber();
      if (fEYhi) fYhi = fEYhi->GetNumber();
      if (fENbx) fNbx = (int)fENbx->GetNumber();
      if (fENby) fNby = (int)fENby->GetNumber();
      if (fXhi <= fXlo || fYhi <= fYlo || fNbx < 1 || fNby < 1) {
         printf("\033[1;33maxis limits must increase and bins must be >= 1 -- ignored\033[0m\n");
         return;
      }
      TString ttl = fH->GetTitle();
      delete fH;
      fH = new TH2F("hpt", ttl, fNbx, fXlo, fXhi, fNby, fYlo, fYhi);
      long kept = FillPlane();
      printf("axes: x [%.2f, %.2f] / %d bins, y [%.3f, %.3f] / %d bins -- %ld tracks shown\n",
             fXlo, fXhi, fNbx, fYlo, fYhi, fNby, kept);
      Redraw();
   }

   void ApplyAngle()
   {
      if (fEThLo) fThLo = fEThLo->GetNumber();
      if (fEThHi) fThHi = fEThHi->GetNumber();
      long kept = FillPlane();
      printf("theta_lab in [%.1f, %.1f] deg : %ld of %zu tracks kept (%.1f%%)\n",
             fThLo, fThHi, kept, fX.size(), 100.0 * kept / std::max<size_t>(1, fX.size()));
      if (fLabel)
         fLabel->SetText(Form("  theta_lab %.0f-%.0f deg : %ld of %zu tracks (%.0f%%)",
                              fThLo, fThHi, kept, fX.size(), 100.0 * kept / std::max<size_t>(1, fX.size())));
      Redraw();
   }

   /// Back to the full plane, so a zoom can always be undone without restarting.
   void ResetAxes()
   {
      fXlo = 0; fXhi = fXmax; fYlo = 0; fYhi = fYmax; fNbx = 300; fNby = 300;
      if (fEXlo) fEXlo->SetNumber(fXlo);
      if (fEXhi) fEXhi->SetNumber(fXhi);
      if (fEYlo) fEYlo->SetNumber(fYlo);
      if (fEYhi) fEYhi->SetNumber(fYhi);
      if (fENbx) fENbx->SetNumber(fNbx);
      if (fENby) fENby->SetNumber(fNby);
      ApplyAxes();
   }

   void ToggleTriton()
   {
      fShowT = !fShowT;
      Redraw();
   }

   /// Re-read the guide level. LocusCheck builds the curve, so the panel has to be rebuilt for
   /// the change to show -- Redraw() alone repaints the PID plane, which does not carry it.
   /// Re-bin the locus panel. Rebuilds it, since the histogram is created inside LocusCheck.
   void ApplyLocusBins()
   {
      fLocNbx = std::max(10, (int)fELocX->GetNumber());
      fLocNby = std::max(10, (int)fELocY->GetNumber());
      printf("locus grid -> %d x %d  (%.3f deg per bin in polar)\n", fLocNbx, fLocNby, 180.0 / fLocNbx);
      LocusCheck();
   }

   void ApplyEx()
   {
      fExGuide = fEEx->GetNumber();
      printf("Ex guide locus -> %.3f MeV\n", fExGuide);
      LocusCheck();
   }

   void ApplyIC()
   {
      fIcLo = fEIcLo->GetNumber();
      fIcHi = fEIcHi->GetNumber();
      SelectIC();
      fLabel->SetText(Form("  IC %.0f-%.0f : %zu of %zu tracks", fIcLo, fIcHi, fX.size(), fAX.size()));
      Redraw();
   }

   /// Read the species boxes and the scale, then repaint. The lines never enter the gate or its evaluation.
   void ApplyLines()
   {
      for (size_t i = 0; i < fLines.size(); ++i) fLines[i].on = fCLine[i]->IsOn();
      if (fELineK->GetNumber() > 0) fLineK = fELineK->GetNumber();
      Redraw();
   }
   void SetAllLines(bool on)
   {
      for (auto *c : fCLine) c->SetState(on ? kButtonDown : kButtonUp);
      ApplyLines();
   }
   void AllLines() { SetAllLines(true); }
   void NoLines() { SetAllLines(false); }

   void DrawLines()
   {
      for (auto *g : fGLine) delete g;
      fGLine.clear();
      delete fLegLine;
      fLegLine = nullptr;
      int n = 0;
      for (auto &l : fLines) n += l.on;
      if (!n) return;
      fLegLine = new TLegend(0.72, 0.88 - 0.035 * n, 0.86, 0.89);
      fLegLine->SetBorderSize(0);
      fLegLine->SetBit(kCannotPick);
      for (auto &l : fLines) {
         if (!l.on) continue;
         auto *g = new TGraph();
         for (double b = std::max(0.1, fYlo); b <= fYhi; b += 0.005) {
            double x = fLineK * lineX(l.Z, l.mAmu, b);
            if (x >= fXlo && x <= fXhi) g->SetPoint(g->GetN(), x, b);
         }
         g->SetLineColor(l.colour);
         g->SetLineWidth(2);
         g->SetBit(kCannotPick); // the mouse must place gate vertices, not drag a line
         fGLine.push_back(g);
         if (g->GetN() > 1) g->Draw("L");
         fLegLine->AddEntry(g, l.label, "l");
      }
      fLegLine->Draw();
   }

   /// Keep only events with fMulLo..fMulHi tracks. Like the IC window this changes the SAMPLE (Evaluate and the locus
   /// check follow it), but it is not written in the gate JSON. Max 0 = off.
   void ApplyMult()
   {
      if (!fHasMult) { fLabel->SetText("  This points file has no track multiplicity."); return; }
      fMulLo = (int)fEMulLo->GetNumber();
      fMulHi = (int)fEMulHi->GetNumber();
      fMulPid = fCMulPid->IsOn();
      SelectIC();
      fLabel->SetText(fMulHi > 0 && fMulHi >= fMulLo
                         ? Form("  %d-%d %s per event: %zu tracks", fMulLo, fMulHi, fMulPid ? "PID tracks" : "tracks", fX.size())
                         : Form("  multiplicity cut off: %zu tracks", fX.size()));
      Redraw();
   }

   void ToggleLocus()
   {
      fShowLocus = !fShowLocus;
      printf("locus markers %s\n", fShowLocus ? "ON" : "OFF");
      Redraw();
   }

   void Redraw()
   {
      fCanvas->cd();
      fCanvas->SetLogz();
      fCanvas->SetRightMargin(0.13);
      fH->SetStats(0);
      fH->SetMinimum(0.8);
      fH->Draw("colz");
      if (fOnLocus && fShowLocus) { // opt-in: tracks already known to lie on the (d,t) curve
         fOnLocus->SetMarkerColor(kRed);
         fOnLocus->SetMarkerStyle(20);
         fOnLocus->SetMarkerSize(0.45);
         if (fOnLocus->GetN() > 0) fOnLocus->Draw("P same");
      }
      if (fShowT && fRefT && fRefT->GetN() > 1) fRefT->Draw("L");
      // An empty TGraph makes TGraphPainter print "illegal number of points (0)" on every
      // redraw; with the locus disabled that was two errors per repaint and it buried real output.
      if (fRefP && fRefP->GetN() > 1) fRefP->Draw("L");
      if (fRefD && fRefD->GetN() > 1) fRefD->Draw("L");
      DrawLines();
      if (fNew && fNew->GetN() > 1) fNew->Draw("L");
      fCanvas->Modified();
      fCanvas->Update();
      gSystem->ProcessEvents();
   }

   void Quit() { gSystem->Exit(0); } // Terminate() inside a nested loop respawned the window once

private:
   void Load(TString cache)
   {
      TFile *f = TFile::Open(cache);
      if (!f || f->IsZombie()) {
         printf("cannot open %s -- run pid/pid_plane_dt.C first\n", cache.Data());
         return;
      }
      auto *t = (TTree *)f->Get("pts");
      if (!t) {
         printf("no tree 'pts' in %s\n", cache.Data());
         return;
      }
      float x, y, pol, ic = -1;
      int npulse = 1;
      t->SetBranchAddress("sqrtdedx", &x);
      t->SetBranchAddress("brho", &y);
      t->SetBranchAddress("polar", &pol);
      // ★ SINGLE PULSE, to match apply_gate_C15d.C. The IC window was chosen on the single-pulse
      // spectrum and pid/ic_C15d.json records singlePulse: true, so a drawer that applies the
      // window WITHOUT this condition shows a plane 8.2 % larger than the one the gate is later
      // applied to (361340 against 333849 tracks) -- the extra being pile-up. The gate would then
      // be drawn against a background that is not there at application time. apply_gate and
      // gate_events already had to be reconciled over exactly this; the drawer was still the odd
      // one out.
      float nt = 0, np = 0;
      fHasMult = t->GetBranch("ntrk") && t->GetBranch("npid");
      if (fHasMult) { t->SetBranchAddress("ntrk", &nt); t->SetBranchAddress("npid", &np); }
      else printf("\033[1;33mno ntrk/npid in the points file -- the multiplicity control does nothing\033[0m\n");
      const bool hasNP = t->GetBranch("npulse") != nullptr;
      if (hasNP)
         t->SetBranchAddress("npulse", &npulse);
      // NO ic BRANCH MEANS NO IC CUT, not an IC of -1. Left as it was, a points file without the
      // branch put every track at ic = -1, outside any window, and the drawer opened on an empty
      // plane reporting "0 inside IC (0.0%)" -- which reads as "this beam has no such particles"
      // rather than as a missing column.
      const bool hasIC = t->GetBranch("ic") != nullptr;
      if (hasIC)
         t->SetBranchAddress("ic", &ic);
      else
         printf("\033[1;33mno ic branch in the points file -- IC gate NOT applied, the plane is "
                "UNGATED and carries every beam species\033[0m\n");
      long nAll = 0, nCut = 0;
      for (Long64_t i = 0; i < t->GetEntries(); ++i) {
         t->GetEntry(i);
         ++nAll;
         fAX.push_back(x); fAY.push_back(y); fAP.push_back(pol); fAI.push_back(hasIC ? ic : -1); fAN.push_back(nt); fAV.push_back(np);
      }
      f->Close();
      SelectIC();
      return;
   }

   /// Rebuild the working sample from every stored point for the current IC window (fIcHi <= fIcLo: off).
   void SelectIC()
   {
      const bool on = fIcHi > fIcLo && fIcLo >= 0;
      const bool multOn = fHasMult && fMulHi >= fMulLo && fMulHi > 0;
      fX.clear(); fY.clear(); fPol.clear();
      delete fOnLocus;
      fOnLocus = new TGraph();
      // the locus is tabulated once: solving it per track costs a 3400-step scan each
      if (fLocTab.empty())
         for (int k = 0; k <= 360; ++k) fLocTab.push_back(brhoBe12(0.5 * k, fEbeam, 0.0, fM3, fM4));
      for (size_t i = 0; i < fAX.size(); ++i) {
         if (on && (fAI[i] < fIcLo || fAI[i] > fIcHi)) continue;
         if (multOn) { const float n = fMulPid ? fAV[i] : fAN[i]; if (n < fMulLo || n > fMulHi) continue; }
         fX.push_back(fAX[i]); fY.push_back(fAY[i]); fPol.push_back(fAP[i]);
         double th = fFlip ? 180.0 - fAP[i] : fAP[i];
         int k = std::min(360, std::max(0, (int)(2 * th + 0.5)));
         double b = fLocTab[k];
         if (b > 0 && std::fabs(fAY[i] - b) / b < fLocusTol) fOnLocus->SetPoint(fOnLocus->GetN(), fAX[i], fAY[i]);
      }
      fH->SetTitle(Form("a1954 ^{12}Be PID, %s, %s;#sqrt{dE/dx};B#rho [T#upointm]", fTag.Data(),
                        on ? Form("IC [%.0f,%.0f]", fIcLo, fIcHi) : "IC gate OFF (all beams)"));
      if (multOn) fH->SetTitle(Form("%s, %d-%d %s/event;#sqrt{dE/dx};B#rho [T#upointm]", fH->GetTitle(), fMulLo, fMulHi, fMulPid ? "PID tracks" : "tracks"));
      FillPlane();
      printf("=== %zu tracks, %zu shown, IC %s ===\n", fAX.size(), fX.size(), on ? Form("[%.0f,%.0f]", fIcLo, fIcHi) : "OFF");
   }

   /// Overlay a reference polygon. Shown, never enforced -- these are the EXISTING proton and
   /// deuteron gates, drawn so it is obvious which band is which before the first vertex.
   TCutG *LoadRef(TString ref, int colour, const char *what)
   {
      if (ref.IsNull()) return nullptr;
      // Read with C stdio. Two cling limitations rule out the obvious C++ idioms here:
      //   * std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
      //     fails to COMPILE ("no matching conversion for functional-style cast"), taking the
      //     whole macro down so the GUI never appears;
      //   * the ostringstream/rdbuf replacement compiles but fails to LINK at run time with
      //     "symbol '__clang_call_terminate' unresolved", killing the drawer after the plane has
      //     already been read -- which looks like a GUI crash rather than an I/O problem.
      // fread has neither failure mode.
      FILE *fp = fopen(ref.Data(), "rb");
      if (fp == nullptr) { printf("no %s at %s (skipped)\n", what, ref.Data()); return nullptr; }
      std::string s;
      char buf[4096];
      size_t got = 0;
      while ((got = fread(buf, 1, sizeof(buf), fp)) > 0)
         s.append(buf, got);
      fclose(fp);
      auto p = s.find('[', s.find("vertices"));
      if (p == std::string::npos) return nullptr;
      std::vector<double> v;
      const char *q = s.c_str() + p, *e = s.c_str() + s.size();
      int depth = 0;
      while (q < e) {
         if (*q == '[') depth++;
         if (*q == ']') { depth--; if (depth <= 0) break; }
         char *np = nullptr;
         double d = strtod(q, &np);
         if (np != q) { v.push_back(d); q = np; } else ++q;
      }
      if (v.size() < 6) return nullptr;
      auto *g = new TCutG(Form("ref_%s", what), v.size() / 2);
      for (size_t i = 0, k = 0; i + 1 < v.size(); i += 2, ++k) g->SetPoint(k, v[i], v[i + 1]);
      g->SetLineColor(colour); g->SetLineStyle(2); g->SetLineWidth(2);
      printf("%s overlaid (dashed): %s\n", what, ref.Data());
      return g;
   }

   void MakeGui()
   {
      auto *main = new TGMainFrame(gClient->GetRoot(), 1150, 900);
      // Title follows the species the drawer was OPENED with, never a hardcoded one. The old
      // fixed "14C(p,t)12C -- triton gate" text survived the port from a1954 and said triton
      // whatever Z/A was passed, which is the same class of mislabelling that already caused a
      // proton gate to be saved under the deuteron name.
      main->SetWindowName(Form("a1954 12Be PID, %s  --  draw the %s gate (Z=%d A=%d)", fTag.Data(),
                               (fZ == 1 && fA == 1)   ? "proton"
                               : (fZ == 1 && fA == 2) ? "deuteron"
                               : (fZ == 1 && fA == 3) ? "triton"
                               : (fZ == 2 && fA == 4) ? "alpha"
                                                      : "selected",
                               fZ, fA));
      auto *bar = new TGHorizontalFrame(main);
      const char *lbl[] = {"Draw new gate", "Evaluate", "Locus check", "Locus dots on/off",
                           "Current triton gate on/off", "Save JSON", "Save PNG", "Redraw", "Quit"};
      const char *slot[] = {"DrawGate()", "Evaluate()", "LocusCheck()", "ToggleLocus()",
                            "ToggleTriton()", "Save()", "SavePNG()", "Redraw()", "Quit()"};
      for (int i = 0; i < 9; ++i) {
         auto *b = new TGTextButton(bar, lbl[i]);
         b->Connect("Clicked()", "Be12GateDraw", this, slot[i]);
         bar->AddFrame(b, new TGLayoutHints(kLHintsLeft, 5, 4, 4, 4));
      }
      main->AddFrame(bar, new TGLayoutHints(kLHintsTop | kLHintsExpandX));
      bar = new TGHorizontalFrame(main);
      // The guide-locus level. Which 15C state is worth drawing depends on what you are trying to
      // separate, so it is a control and not a constant.
      bar->AddFrame(new TGLabel(bar, "Ex guide [MeV]:"),
                    new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 12, 2, 4, 4));
      fEEx = new TGNumberEntry(bar, fExGuide, 6, -1, TGNumberFormat::kNESRealThree);
      fEEx->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyEx()");
      bar->AddFrame(fEEx, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 2, 6, 4, 4));
      bar->AddFrame(new TGLabel(bar, "locus bins theta, Brho:"),
                    new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 12, 2, 4, 4));
      fELocX = new TGNumberEntry(bar, fLocNbx, 5, -1, TGNumberFormat::kNESInteger,
                                 TGNumberFormat::kNEAPositive);
      fELocX->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyLocusBins()");
      bar->AddFrame(fELocX, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 2, 2, 4, 4));
      fELocY = new TGNumberEntry(bar, fLocNby, 5, -1, TGNumberFormat::kNESInteger,
                                 TGNumberFormat::kNEAPositive);
      fELocY->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyLocusBins()");
      bar->AddFrame(fELocY, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 2, 6, 4, 4));
      bar->AddFrame(new TGLabel(bar, "name:"), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 12, 2, 4, 4));
      // Default the name to the output file's stem: a gate whose "name" says one species while
      // its filename says another is how triton_14C_proton got written.
      TString stem = gSystem->BaseName(fOut.Data());
      stem.ReplaceAll(".json", "");
      fName = new TGTextEntry(bar, stem.Data());
      fName->Resize(180, 22);
      bar->AddFrame(fName, new TGLayoutHints(kLHintsLeft, 2, 4, 4, 4));
      // laboratory-angle window. Shown in the TRUE lab convention (180 - stored polar when
      // flipPolar is set), because that is the frame the kinematics are quoted in: the (p,p')
      // recoil proton lives below 90 deg and the (p,t) triton between 8 and 24.
      bar->AddFrame(new TGLabel(bar, "  theta_lab:"),
                    new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 12, 2, 4, 4));
      fEThLo = new TGNumberEntry(bar, 0.0, 5, -1, TGNumberFormat::kNESRealOne,
                                 TGNumberFormat::kNEANonNegative,
                                 TGNumberFormat::kNELLimitMinMax, 0.0, 180.0);
      fEThLo->Resize(70, 22);
      fEThLo->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyAngle()");
      bar->AddFrame(fEThLo, new TGLayoutHints(kLHintsLeft, 2, 2, 4, 4));
      bar->AddFrame(new TGLabel(bar, "to"), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 2, 2, 4, 4));
      fEThHi = new TGNumberEntry(bar, 180.0, 5, -1, TGNumberFormat::kNESRealOne,
                                 TGNumberFormat::kNEANonNegative,
                                 TGNumberFormat::kNELLimitMinMax, 0.0, 180.0);
      fEThHi->Resize(70, 22);
      fEThHi->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyAngle()");
      bar->AddFrame(fEThHi, new TGLayoutHints(kLHintsLeft, 2, 4, 4, 4));
      {
         auto *ba = new TGTextButton(bar, "Apply angle");
         ba->Connect("Clicked()", "Be12GateDraw", this, "ApplyAngle()");
         bar->AddFrame(ba, new TGLayoutHints(kLHintsLeft, 5, 4, 4, 4));
      }
      main->AddFrame(bar, new TGLayoutHints(kLHintsTop | kLHintsExpandX));

      // ---- second row: display limits and binning -------------------------------------------
      // These change only how the points are drawn. The gate is stored as a polygon in physical
      // units, so re-binning or re-ranging can never change what it selects.
      auto *bar2 = new TGHorizontalFrame(main);
      auto mkNum = [&](TGNumberEntry *&e, double v, double lo, double hi, int w, const char *lbl,
                       TGNumberFormat::EStyle st) {
         bar2->AddFrame(new TGLabel(bar2, lbl), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 8, 2, 4, 4));
         e = new TGNumberEntry(bar2, v, 6, -1, st, TGNumberFormat::kNEAAnyNumber,
                               TGNumberFormat::kNELLimitMinMax, lo, hi);
         e->Resize(w, 22);
         e->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyAxes()");
         bar2->AddFrame(e, new TGLayoutHints(kLHintsLeft, 2, 2, 4, 4));
      };
      mkNum(fEXlo, fXlo, 0, 200, 70, "sqrt(dE/dx):", TGNumberFormat::kNESRealTwo);
      mkNum(fEXhi, fXhi, 0, 200, 70, "to",           TGNumberFormat::kNESRealTwo);
      mkNum(fENbx, fNbx, 1, 2000, 60, "bins",        TGNumberFormat::kNESInteger);
      mkNum(fEYlo, fYlo, 0, 20, 70, "  Brho:",       TGNumberFormat::kNESRealThree);
      mkNum(fEYhi, fYhi, 0, 20, 70, "to",            TGNumberFormat::kNESRealThree);
      mkNum(fENby, fNby, 1, 2000, 60, "bins",        TGNumberFormat::kNESInteger);
      {
         auto *bx = new TGTextButton(bar2, "Apply axes");
         bx->Connect("Clicked()", "Be12GateDraw", this, "ApplyAxes()");
         bar2->AddFrame(bx, new TGLayoutHints(kLHintsLeft, 8, 4, 4, 4));
         auto *br = new TGTextButton(bar2, "Reset axes");
         br->Connect("Clicked()", "Be12GateDraw", this, "ResetAxes()");
         bar2->AddFrame(br, new TGLayoutHints(kLHintsLeft, 4, 4, 4, 4));
      }
      auto mkIC = [&](TGNumberEntry *&e, double v, const char *l) {
         bar2->AddFrame(new TGLabel(bar2, l), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 8, 2, 4, 4));
         e = new TGNumberEntry(bar2, v, 6, -1, TGNumberFormat::kNESInteger, TGNumberFormat::kNEANonNegative);
         e->Resize(70, 22);
         e->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyIC()");
         bar2->AddFrame(e, new TGLayoutHints(kLHintsLeft, 2, 2, 4, 4));
      };
      mkIC(fEIcLo, std::max(0., fIcLo), "  IC:");
      mkIC(fEIcHi, std::max(0., fIcHi), "to");
      auto *bi = new TGTextButton(bar2, "Apply IC");
      bi->Connect("Clicked()", "Be12GateDraw", this, "ApplyIC()");
      bar2->AddFrame(bi, new TGLayoutHints(kLHintsLeft, 4, 4, 4, 4));
      main->AddFrame(bar2, new TGLayoutHints(kLHintsTop | kLHintsExpandX));
      auto *bar3 = new TGHorizontalFrame(main);
      bar3->AddFrame(new TGLabel(bar3, "Expected lines:"), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 8, 4, 4, 4));
      for (auto &l : fLines) {
         auto *c = new TGCheckButton(bar3, l.name);
         c->SetState(l.on ? kButtonDown : kButtonUp);
         c->Connect("Clicked()", "Be12GateDraw", this, "ApplyLines()");
         bar3->AddFrame(c, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 6, 4, 4, 4));
         fCLine.push_back(c);
      }
      auto *bOn = new TGTextButton(bar3, "All lines");
      bOn->Connect("Clicked()", "Be12GateDraw", this, "AllLines()");
      bar3->AddFrame(bOn, new TGLayoutHints(kLHintsLeft, 10, 4, 4, 4));
      auto *bOff = new TGTextButton(bar3, "No lines");
      bOff->Connect("Clicked()", "Be12GateDraw", this, "NoLines()");
      bar3->AddFrame(bOff, new TGLayoutHints(kLHintsLeft, 4, 4, 4, 4));
      bar3->AddFrame(new TGLabel(bar3, "line scale:"), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 12, 2, 4, 4));
      fELineK = new TGNumberEntry(bar3, fLineK, 6, -1, TGNumberFormat::kNESRealThree, TGNumberFormat::kNEAPositive);
      fELineK->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyLines()");
      bar3->AddFrame(fELineK, new TGLayoutHints(kLHintsLeft, 2, 2, 4, 4));
      auto mkMul = [&](TGNumberEntry *&e, int v, const char *l) {
         bar3->AddFrame(new TGLabel(bar3, l), new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 8, 2, 4, 4));
         e = new TGNumberEntry(bar3, v, 4, -1, TGNumberFormat::kNESInteger, TGNumberFormat::kNEANonNegative);
         e->Connect("ValueSet(Long_t)", "Be12GateDraw", this, "ApplyMult()");
         bar3->AddFrame(e, new TGLayoutHints(kLHintsLeft, 2, 2, 4, 4));
      };
      mkMul(fEMulLo, fMulLo, "   tracks/event:");
      mkMul(fEMulHi, fMulHi, "to (0 = off)");
      fCMulPid = new TGCheckButton(bar3, "count only PID tracks");
      fCMulPid->Connect("Clicked()", "Be12GateDraw", this, "ApplyMult()");
      bar3->AddFrame(fCMulPid, new TGLayoutHints(kLHintsLeft | kLHintsCenterY, 6, 4, 4, 4));
      main->AddFrame(bar3, new TGLayoutHints(kLHintsTop | kLHintsExpandX));
      fLabel = new TGLabel(main, "  Dashed: black = current triton gate, red = proton, green = deuteron. IC 0 to 0 = all beams.");
      main->AddFrame(fLabel, new TGLayoutHints(kLHintsTop | kLHintsExpandX, 6, 6, 2, 2));
      auto *ec = new TRootEmbeddedCanvas("ec", main, 1120, 800);
      main->AddFrame(ec, new TGLayoutHints(kLHintsExpandX | kLHintsExpandY));
      fCanvas = ec->GetCanvas();
      main->Connect("CloseWindow()", "Be12GateDraw", this, "Quit()");
      main->DontCallClose();
      main->MapSubwindows();
      main->Resize(main->GetDefaultSize());
      // PLACE THE WINDOW EXPLICITLY. Launched detached under WSLg the frame was mapped at
      // +3790+285 -- off the visible desktop, so the GUI was running and invisible, which looks
      // exactly like a crash. Pinning it near the origin costs nothing and removes that failure.
      main->Move(40, 40);
      main->MapWindow();
      main->RaiseWindow();
   }

   // track multiplicity of the event
   std::vector<float> fAN, fAV; ///< all tracks / valid-PID tracks in the event, per point
   bool fHasMult = false, fMulPid = false;
   int fMulLo = 1, fMulHi = 0;
   TGNumberEntry *fEMulLo = nullptr, *fEMulHi = nullptr;
   TGCheckButton *fCMulPid = nullptr;
   // expected energy-loss lines, each with its own box in the panel
   std::vector<Be12Line> fLines = {{"p", "p", 1, 1.0072765, kRed + 1, true},
                                   {"d", "d", 1, 2.013553, kGreen + 2, true},
                                   {"t", "t", 1, 3.0155007, kBlack, true},
                                   {"3He", "^{3}He", 2, 3.014932, kOrange + 7, true},
                                   {"4He", "^{4}He", 2, 4.001506, kMagenta + 1, true},
                                   {"6He", "^{6}He", 2, 6.01779, kBlue + 1, true}};
   std::vector<TGCheckButton *> fCLine;
   std::vector<TGraph *> fGLine;
   TLegend *fLegLine = nullptr;
   TGNumberEntry *fELineK = nullptr;
   double fLineK = 0.453;
   TString fTag; ///< which dE/dx the plane carries, shown in the titles
   TString fOut;
   double fXmax, fYmax;
   TH2F *fH = nullptr;
   TCutG *fNew = nullptr, *fRefP = nullptr, *fRefD = nullptr;
   TCanvas *fCanvas = nullptr;
   TGNumberEntry *fEThLo = nullptr, *fEThHi = nullptr;
   double fThLo = 0.0, fThHi = 180.0;
   TGNumberEntry *fEEx = nullptr;
   TGNumberEntry *fELocX = nullptr, *fELocY = nullptr;
   /// Locus-check grid. 360 x 300 is 0.5 deg x (band/300); raise it when the gate is large.
   int fLocNbx = 360, fLocNby = 300;
   bool fShowT = true;
   TCutG *fRefT = nullptr;
   std::vector<float> fAX, fAY, fAP, fAI; ///< every point, before the IC window
   std::vector<double> fLocTab;
   TGNumberEntry *fEIcLo = nullptr, *fEIcHi = nullptr;
   /// Ex of the guide locus in MeV (10Be 2+ by default).
   double fExGuide = 3.368;
   TGNumberEntry *fEXlo = nullptr, *fEXhi = nullptr, *fEYlo = nullptr, *fEYhi = nullptr;
   TGNumberEntry *fENbx = nullptr, *fENby = nullptr;
   double fXlo = 0.0, fXhi = 30.0, fYlo = 0.0, fYhi = 3.0;
   int fNbx = 300, fNby = 300;
   TGLabel *fLabel = nullptr;
   TGTextEntry *fName = nullptr;
   int fZ = 1, fA = 1;   ///< species written into the gate JSON
   double fM3 = 1.00782503, fM4 = 16.0147413; ///< ejectile/residual for THIS species' locus
   std::vector<float> fX, fY, fPol;
   TGraph *fOnLocus = nullptr;
   double fLocusTol = 0.15;
   bool fShowLocus = false; // off by default -- the dots are a hint, not part of the data
   double fIcLo = -1e9, fIcHi = 1e9;
   double fEbeam = 159.75;
   bool fFlip = true;
   TGraph *fLocusPlane = nullptr;
};

/// @param outJson   where the gate is written (autosaved when the polygon closes; old file kept as .bak)
/// @param Z,A       species; also sets the locus channel
/// @param lineK     scale of the expected lines: 0.453 peak amplitude, 0.86 trace integral (2026-12-20, from the bands)
void gate_draw_Be12(TString outJson = "pid/triton_12Be_new.json", TString cache = "pid/plots/points_Be12_mp30.root",
                    TString refP = "pid/proton_12Be.json", TString refD = "pid/deuteron_12Be.json",
                    double xMax = 30.0, double yMax = 3.0, double icLo = 500, double icHi = 800,
                    bool showLocus = false, double eBeam = 155.0, bool flipPolar = true, int Z = 1, int A = 3,
                    TString refT = "pid/triton_12Be.json", TString tag = "PEAK AMPLITUDE", double lineK = 0.453)
{
   new Be12GateDraw(outJson, cache, refP, refD, xMax, yMax, icLo, icHi, showLocus, eBeam, flipPolar, Z, A, refT, tag, lineK);
}
