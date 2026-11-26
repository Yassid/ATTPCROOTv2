/// @file pileup_veto_C15p.C
/// @brief Join the out-of-window IC pulse info onto the (p,p') kinematics cache and flag pile-up.
///
/// WHY (2026-11-26): the second elastic line ~8 deg forward of the 15C one (E_eq ~150 MeV) is the
/// elastic of the 1372-ADC contaminant, entering by pile-up: a 15C triggers (single pulse in the
/// counted window [800,1500]), and a contaminant ion arriving LATER (IC trace bucket 1500-2048) is
/// the one that reacts in the TPC. Its pulse is in the IC trace but outside the counted range, so
/// npulse==1 never saw it. icsum_C15p.C now stores it as oowmax/oowtb; this macro joins those on
/// (run, evtid) and sets
///     puveto = 1   if a pulse outside the window has peak in [oowLo, oowHi]   (a heavier ion)
/// Tracks whose run has no IC-full summary keep puveto = -1 (unknown) and are counted.
///
///   root -b -q 'pp/pileup_veto_C15p.C("pp/plots_hdbcl/pp_kin_C15p.root","/home/yassid/Data/a2091_C15p_ic_full/","pp/plots_hdbcl/pp_kin_C15p_pu.root")'
///
/// The output has every branch of the input plus npfull, oowmax, oowtb, puveto. With vetoOnly=true
/// it keeps only puveto==0 tracks (for the explorer, whose npulse knob cannot see this pile-up:
/// the gate already demands npulse==1, so the cache never contains npulse>1).
#include <TFile.h>
#include <TTree.h>
#include <TString.h>
#include <TSystem.h>
#include <map>
#include <set>
#include <cstdio>

void pileup_veto_C15p(TString cache = "pp/plots_hdbcl/pp_kin_C15p.root",
                      TString icDir = "/home/yassid/Data/a2091_C15p_ic_full/",
                      TString out = "pp/plots_hdbcl/pp_kin_C15p_pu.root", double oowLo = 1300, double oowHi = 1e9,
                      bool vetoOnly = false)
{
   TFile *fi = TFile::Open(cache);
   TTree *t = fi ? (TTree *)fi->Get("dd") : nullptr;
   if (!t) { printf("ERROR: no tree dd in %s\n", cache.Data()); return; }
   int run, event;
   t->SetBranchAddress("run", &run);
   t->SetBranchAddress("event", &event);

   // runs present in the cache
   std::set<int> runs;
   for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); runs.insert(run); }

   struct Info { int npfull; float oowmax; int oowtb; };
   std::map<int, std::map<int, Info>> ic; // run -> evtid -> info
   for (int r : runs) {
      TString f = icDir + Form("run_%04d_ic.root", r);
      if (gSystem->AccessPathName(f)) { printf("  run %d: no IC-full summary\n", r); continue; }
      TFile g(f);
      TTree *ti = (TTree *)g.Get("ic");
      if (!ti || !ti->GetBranch("oowmax")) { printf("  run %d: summary has no oowmax (old icsum)\n", r); continue; }
      int ev, npf, otb; float om;
      ti->SetBranchAddress("evtid", &ev); ti->SetBranchAddress("npfull", &npf);
      ti->SetBranchAddress("oowmax", &om); ti->SetBranchAddress("oowtb", &otb);
      auto &m = ic[r];
      for (Long64_t j = 0; j < ti->GetEntries(); j++) { ti->GetEntry(j); if (ev >= 0) m[ev] = {npf, om, otb}; }
   }

   TFile fo(out, "RECREATE");
   TTree *o = t->CloneTree(0);
   int npfull, oowtb, puveto; float oowmax;
   o->Branch("npfull", &npfull, "npfull/I");
   o->Branch("oowmax", &oowmax, "oowmax/F");
   o->Branch("oowtb", &oowtb, "oowtb/I");
   o->Branch("puveto", &puveto, "puveto/I");
   long n = 0, nUnk = 0, nVeto = 0;
   for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i); n++;
      npfull = -1; oowmax = -1; oowtb = -1; puveto = -1;
      auto R = ic.find(run);
      if (R != ic.end()) {
         auto E = R->second.find(event);
         if (E != R->second.end()) {
            npfull = E->second.npfull; oowmax = E->second.oowmax; oowtb = E->second.oowtb;
            puveto = (oowmax >= oowLo && oowmax <= oowHi) ? 1 : 0;
         }
      }
      if (puveto < 0) nUnk++;
      if (puveto == 1) nVeto++;
      if (vetoOnly && puveto != 0) continue;
      o->Fill();
   }
   o->Write();
   printf("pile-up veto: %ld tracks, %ld vetoed (%.1f %%), %ld unknown (%.2f %%), oow window [%.0f, %.0f]\n", n, nVeto,
          100. * nVeto / n, nUnk, 100. * nUnk / n, oowLo, oowHi);
   printf("wrote %s (%lld tracks%s)\n", out.Data(), o->GetEntries(), vetoOnly ? ", vetoed removed" : "");
}
