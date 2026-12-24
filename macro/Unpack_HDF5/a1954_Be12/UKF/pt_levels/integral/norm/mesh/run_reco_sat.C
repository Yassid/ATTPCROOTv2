/// @file run_reco_Be12pt.C
/// @brief Digitize + reconstruct the 12Be(p,t) / (p,p) simulation with EXACTLY the reconstruction
///        used on the a1954 12Be data (UKF/pipeline/unpackReco_Be12.C as called by reco_hdb_F.sh,
///        and the 2026-12-19 finder test): AtPSAMultiFit thr 20 / tau 0.720 / 4 peaks / sep 4,
///        AtDirDeDxCleaner, then HDBSCAN mover (mcs 20, ms 8, eps 10, join 15, overlap 0.25,
///        gap 40, angle 35) or TC (radius 15, distance 7.5). Adapted from 14C_pp/run_reco_C14.C.
///
/// PAR: digitisation and reconstruction share one par (as in 14C_pp). The finder reads CoefT/CoefL
/// only with drift-aware weights, which are OFF, so the tuned diffusion does not touch the finder.
/// The par MUST carry the 12Be TIMING (SamplingRate 3.0, DriftVelocity 1.00, TBEntrance 300) so
/// z -> TB -> z is the same mapping the data went through.
///
/// Truth labels (A, Z, trackID) are attached to every hit (SetSaveMCInfo) for truth gating.
///
///   root -b -q 'run_reco_Be12pt.C("./data/pt_gs.root","./data/pt_gs_hdb_reco.root","ATTPC.a1954_Be12_sim.par","hdbscan")'

#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Simulation/ATTPC/12Be_pt/../AtBeamHole.h"

/// PAD PLANE IS SWITCHABLE (added 2026-08-28 for the field x pitch study). padSize_mm <= 0, the
/// default, keeps the real AT-TPC pad plane from Lookup20150611.xml and every existing caller
/// therefore behaves exactly as before. A positive value builds a uniform square pad plane of
/// that pitch with AtTpcSquareMap, sized to cover activeExtent_mm -- 2 mm over 500 mm gives
/// 250 x 250 = 62500 pads against the AT-TPC's ~10240. Everything downstream goes through the
/// AtMap interface, the beam-hole inhibition included, so nothing else changes.
///
/// !! THE HDBSCAN PARAMETERS ARE NOT RE-TUNED FOR A DIFFERENT PITCH !! epsilon = 10 mm and
/// minClusterSize = 20 were set for 8 x 12 mm pads. At 2 mm pitch a track deposits several times
/// as many hits and 10 mm spans five pads instead of one, so the finder sees a much denser cloud
/// under an unchanged neighbourhood definition. Compare two pitches only after checking that
/// pattern recognition is not the thing that changed (cluster_eval_C14.C).
///
/// @param persistRaw  write the AtRawEvent pad traces. kTRUE reproduces the historical behaviour
///                    and costs ~4.7 GB per 8000 events; nothing downstream of PSA reads them, so
///                    a production run that only needs AtPatternEvent should pass kFALSE.
void run_reco_sat(TString mcFile = "./data/attpcsim.root", TString outputFile = "./data/sim_reco.root",
                  TString paramFile = "ATTPC.a1954_Be12_sim.par", TString praType = "hdbscan", Double_t thr = 20,
                  Int_t hdMcs = 20, Int_t hdMs = 8,
                  Int_t nEvents = 0, Double_t holeR = 30.0, TString joinMethod = "mover",
                  Double_t padSize_mm = -1.0, Double_t activeExtent_mm = 500.0, Bool_t persistRaw = kFALSE,
                  Bool_t useArcWalk = kFALSE, Int_t arcWalkKNN = 10,
                  // float the peaking time as the TRACE-INTEGRAL data reco does (unpackReco_Be12.C fitChi2 = -1, relErr 0.1):
                  // 0 keeps the fixed 0.720 us of every earlier sim
                  Double_t fitChi2 = 0, Double_t relErr = 0.1,
                  // HDBSCAN allow_single_cluster: kTRUE was the class default and merged the triton with the rest of
                  // the event in 241/322 lost 12Be(p,t) events (2026-12-22). sklearn and Spyral use false.
                  Bool_t hdSingle = kTRUE,
                  // with hdSingle false: retry with it on when no cluster is found. Needed in the simulation, where the
                  // triton is often alone (12Be(p,t) baseline since 2026-12-23)
                  Bool_t hdFallback = kFALSE, Double_t adcCeiling = 0)
{
   TString scriptfile = "Lookup20150611.xml";
   TString dir = getenv("VMCWORKDIR");
   TString digiParFile = dir + "/parameters/" + paramFile;
   TString mapParFile = dir + "/scripts/" + scriptfile;

   TStopwatch timer;

   FairRunAna *fRun = new FairRunAna();
   FairFileSource *source = new FairFileSource(mcFile);
   fRun->SetSource(source);
   fRun->SetOutputFile(outputFile);

   FairRuntimeDb *rtdb = fRun->GetRuntimeDb();
   FairParAsciiFileIo *parIo1 = new FairParAsciiFileIo();
   parIo1->open(digiParFile.Data(), "in");
   rtdb->setFirstInput(parIo1);

   std::shared_ptr<AtMap> mapping;
   if (padSize_mm > 0) {
      int nPad = (int)std::lround(activeExtent_mm / padSize_mm);
      auto sq = std::make_shared<AtTpcSquareMap>(padSize_mm, nPad, nPad);
      sq->GeneratePadPlane();
      mapping = sq;
      std::cout << "PADS  : square " << padSize_mm << " mm, " << nPad << " x " << nPad << " = " << nPad * nPad
                << " pads over " << activeExtent_mm << " mm" << std::endl;
   } else {
      auto at = std::make_shared<AtTpcMap>();
      at->ParseXMLMap(mapParFile.Data());
      at->GeneratePadPlane();
      mapping = at;
      std::cout << "PADS  : AT-TPC pad plane from " << scriptfile << std::endl;
   }

   // ---- BEAM HOLE ---------------------------------------------------------
   // a1954 has a 3 cm beam hole. Without it the sim digitizes the beam over a region the real
   // detector does not read out, and HDBSCAN merges the beam into the recoil-proton cluster
   // (67 % of protons -> 0.2 % once inhibited; see cluster_eval_C14.C). Shared helper, because
   // every AT-TPC simulation needs this -- 15C and 16C included. holeR = 0 disables it.
   AtSim::InhibitBeamHole(mapping, holeR);

   // ---- digitization ------------------------------------------------------
   AtClusterizeTask *clusterizer = new AtClusterizeTask();
   clusterizer->SetPersistence(kFALSE);

   auto pulseModel = std::make_shared<AtPulse>(mapping);
   if (adcCeiling > 0) { pulseModel->SetADCCeiling(adcCeiling); std::cout << "ADC ceiling " << adcCeiling << std::endl; }
   AtPulseTask *pulse = new AtPulseTask(pulseModel);
   pulse->SetPersistence(persistRaw);
   // Propagate MC truth (A, Z, trackID) onto every hit. Needed by gate_truth_C14.C to pick
   // out the recoil proton: without it the fitter treats the beam and the scattered 14C as
   // proton candidates too, which is what swamped the first closure attempt (6605 of 6771
   // fits were KE<5 MeV junk at theta~13 deg, only 139 real protons survived).
   pulse->SetSaveMCInfo();

   // ---- PSA : same as the data ------------------------------------------
   auto p = new AtPSAMultiFit();
   p->SetThreshold(thr);
   p->SetPeakingTime(0.720);
   p->SetMaxPeaks(4);
   p->SetMinSeparation(4);
   p->SetProminenceOnPrimary(false);
   if (fitChi2 != 0) {
      p->SetFloatPeakingTime(true);
      p->SetFitRelErr(relErr);
      if (fitChi2 > 0) p->SetFitChi2Cut(fitChi2);
      std::cout << "PSA   : float-tau, chi2 " << (fitChi2 > 0 ? "gate" : "diag(no gate)") << std::endl;
   }
   AtPSAtask *psaTask = new AtPSAtask(p);
   psaTask->SetPersistence(kTRUE);
   psaTask->SetOutputBranch("AtEventH");

   // ---- cleaning : same as the data --------------------------------------
   auto cleaner = std::make_unique<AtTools::DataCleaning::AtDirDeDxCleaner>();
   auto *cleanTask = new AtDataCleaningTask(std::move(cleaner));
   cleanTask->SetInputBranch("AtEventH");
   cleanTask->SetOutputBranch("AtEventClean");
   cleanTask->SetPersistence(kFALSE);

   // ---- pattern recognition : same as the data ---------------------------
   std::unique_ptr<AtPATTERN::AtPRA> pra;
   if (praType == "tc") {
      auto tc = std::make_unique<AtPATTERN::AtTrackFinderTC>();
      tc->SetClusterRadius(15.0);
      tc->SetClusterDistance(7.5);
      pra = std::move(tc);
      std::cout << "PRA   : AtTrackFinderTC (triplclust)" << std::endl;
   } else {
      auto hdb = std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>();
      hdb->SetMinClusterSize(hdMcs);
      hdb->SetMinSamples(hdMs);
      hdb->SetClusterSelectionEpsilon(10.0);
      hdb->SetJoinMethod(joinMethod.Data());
      hdb->SetMinClusterSizeJoin(15);
      hdb->SetCircleOverlapRatio(0.25);
      hdb->SetMotionGapTol(40);
      hdb->SetMotionAngleTol(35);
      hdb->SetAllowSingleCluster(hdSingle);
      hdb->SetSingleClusterFallback(hdFallback);
      pra = std::move(hdb);
      std::cout << "PRA   : AtTrackFinderHDBSCAN mover (mcs " << hdMcs << ", ms " << hdMs << ", single " << hdSingle << ", fallback " << hdFallback << ")" << std::endl;
   }

   AtPRAtask *praTask = new AtPRAtask(std::move(pra));
   praTask->SetInputBranch("AtEventClean");
   praTask->SetOutputBranch("AtPatternEvent");
   praTask->SetPersistence(kTRUE);
   // arc-walk orders clusters by a kNN walk over the hits instead of by the drift coordinate.
   // Meant for tracks nearly perpendicular to the beam, where the z advance per cluster drops
   // below the z noise. NOTE: AtGenfitter must ALSO be told to keep that order
   // (SetUseClusterOrder), otherwise it re-sorts the measurements by z and discards it.
   if (useArcWalk) {
      praTask->SetUseArcWalk(kTRUE);
      praTask->SetArcWalkKNN(arcWalkKNN);
   }

   fRun->AddTask(clusterizer);
   fRun->AddTask(pulse);
   fRun->AddTask(psaTask);
   fRun->AddTask(cleanTask);
   fRun->AddTask(praTask);

   fRun->Init();
   timer.Start();
   if (nEvents > 0)
      fRun->Run(0, nEvents);
   else
      fRun->Run();
   timer.Stop();

   std::cout << "\nsim reco done -> " << outputFile << "   par = " << paramFile << std::endl;
   std::cout << "Real " << timer.RealTime() << " s, CPU " << timer.CpuTime() << " s\n" << std::endl;
}
