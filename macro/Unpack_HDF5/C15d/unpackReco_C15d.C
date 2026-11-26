/// @file unpackReco_C15d.C
/// @brief 15C + d  --  stage 1: raw HDF5 -> AtPatternEvent. No fitting here.
///
///   raw HDF5 -> AtRawEvent -> AtPSAMax(AtEventH) -> SC(AtEventCorrected) -> PRA(AtPatternEvent)
///
/// Self-contained: reads its own par (ATTPC.C15d_a2091_D2.par) and writes to its own
/// output area, so it shares nothing with any other workspace.
///
///   root -b -q 'unpackReco_C15d.C("run_0017", 500, true, "/home/yassid/C15d_reco/")'
///
/// The 105 usable runs are legacy-remerged HDF5 (top-level /get + /frib + /meta), which
/// AtHDFUnpacker reads directly -- no merger-format reader is needed for this set.
/// run_0090 is a TRUNCATED file and will abort; it is excluded from runs_d.txt.
///
/// persistRaw=true also keeps AtRawEvent + AtEventH so the output is self-contained for
/// the event display, at roughly 4x the file size. Use false for production.

#define cRED "\033[1;31m"
#define cYELLOW "\033[1;33m"
#define cNORMAL "\033[0m"
#define cGREEN "\033[1;32m"

void unpackReco_C15d(TString fileName = "run_0017", Long64_t nEvents = 1000, Bool_t persistRaw = false,
                     TString outDir = "/home/yassid/C15d_reco/",
                     TString rawDir = "/media/yassid/Seagate Hub/ATTPC/Data/a2091/",
                     TString parName = "ATTPC.C15d_a2091_D2.par",
                     TString geoName = "ATTPC_D300torr_v2_geomanager.root", Double_t psaThreshold = 20.0,
                     Double_t clusterRadius = 15.0, Double_t clusterDistance = 7.5,
                     // PID is computed HERE, once, and persisted gain-matched. AtSpyralPID is
                     // expensive per track (first-arc isolation, circle fit, a dense-solve smoothing
                     // spline); recomputing it in every downstream macro costs minutes per run each
                     // time and re-reads the multi-GB reco to do it.
                     // gainMatch defaults OFF: the reco persists the RAW measurement. Gain
                     // matching is a derived correction whose factors this analysis measures from
                     // its own plane (measure_gain_C15d.C), so baking it into the reco would both
                     // freeze a number that is still being determined and destroy the raw dE/dx
                     // needed to determine it. Turn it on only for a production whose table is settled.
                     Bool_t doPID = kTRUE, Bool_t gainMatch = kFALSE, TString gainTable = "",
                     // 30 = Spyral's min_total_trajectory_points for this analysis, so the two planes
                     // are cut the same way. WHATEVER VALUE A PRODUCTION PERSISTS IS THE PLANE ITS
                     // GATES MUST BE DRAWN ON -- a gate drawn at 15 does not apply to a plane cut at 30.
                     Int_t pidMinPoints = 30, Double_t pidZTieTol = 0.0, Double_t bField = 2.85,
                     /// First event to process. With nEvents this defines a CHUNK, so one run can
                     /// be split across workers. That matters because the reco is CPU-bound once
                     /// the raw file is in page cache (measured: 99 % CPU on a warm file, 40 % on a
                     /// cold one) -- but each worker normally takes a whole run, and only ~2 of
                     /// these 17-27 GB runs fit in 48 GB of cache at once. Chunking lets many
                     /// workers share ONE warm file.
                     Long64_t firstEvent = 0,
                     /// ★ ALGORITHM SWITCHES, added 2026-11-03 to test the C15p result here.
                     /// The 2026-09-03 production used "max"/"tc" + space charge. On C15p,
                     /// AtPSAMultiFit + HDBSCAN gave 1.64x more hits (156,578 vs 95,381 on 300
                     /// events of run_0138) because MultiFit deconvolves pulses that share a pad.
                     /// doSC defaults to the production value; the a1954 LUTs are a DIFFERENT
                     /// experiment's field map, so it is worth testing with it off.
                     TString psaType = "max",     // "max" | "multifit"
                     TString praType = "tc",      // "tc"  | "hdbscan"
                     Bool_t doSC = kTRUE,
                     /// ★ APPENDED LAST so every existing positional caller keeps working.
                     /// Let MultiFit float the pulse peaking time. OFF reproduces the production.
                     /// ON makes AtHit::GetTraceIntegral() an independent measurement -- with tau
                     /// fixed it is exactly 2.9618x the amplitude (measured, rms/mean 0.0000).
                     Bool_t psaFloatTau = kFALSE,
                     /// Persist an INTEGRAL-based dE/dx in the PID (Spyral-like). Implies
                     /// psaFloatTau, since without a fitted pulse width the integral is just a
                     /// rescaled amplitude. Gives ~30-70 % more band separation for GATING; the
                     /// scale is non-linear at high ionisation, so keep a peak-based plane for
                     /// anything that uses dE/dx as a number.
                     Bool_t pidUseIntegral = kFALSE,
                     /// ★ APPENDED 2026-11-25 (C15p). Run AtDirDeDxCleaner between the PSA and the PRA.
                     /// The July C15p reco was cleaner + HDBSCAN(mover); on the SAME hits TriplClust
                     /// splits or truncates long protons (428 -> 168+159 hits) and the (p,p) elastic
                     /// came out ~2x wider. HDBSCAN WITHOUT the cleaner is also bad (it swallows the
                     /// beam). OFF reproduces every earlier production.
                     Bool_t doClean = kFALSE,
                     /// MultiFit minimum seed separation [TB]; 0 keeps the class default (8). July C15p used 4.
                     Int_t psaMinSep = 0)
{
   gSystem->Load("libAtReconstruction.so");

   TStopwatch timer;
   timer.Start();

   TString dir = getenv("VMCWORKDIR");
   if (dir.Length() == 0) {
      std::cout << cRED << "ERROR: VMCWORKDIR unset -- source build/config.sh first." << cNORMAL << std::endl;
      return;
   }
   TString scriptfile = "ANL2023.xml";
   TString mapDir = dir + "/scripts/" + scriptfile;
   TString geomDir = dir + "/geometry/";
   gSystem->Setenv("GEOMPATH", geomDir.Data());

   TString inputFile = rawDir + fileName + ".h5";
   TString outputFile = outDir + fileName + "_reco.root";
   TString digiParFile = dir + "/parameters/" + parName;
   // D2 at 300 torr. The geometry supplies genfit's MATERIAL downstream, so it has to be the
   // real target gas -- ATTPC_H1bar is ordinary hydrogen and would be wrong here even though
   // nothing complains, because with material effects off the geometry only drives navigation.
   TString geoManFile = geomDir + geoName;

   // Space-charge correction LUTs (a1954 maps, same detector and run period).
   TString zlutFile = dir + "/resources/corrections/a1954/zLUT.txt";
   TString radlutFile = dir + "/resources/corrections/a1954/radLUT.txt";
   TString tralutFile = dir + "/resources/corrections/a1954/traLUT.txt";

   std::cout << cYELLOW << "=== unpackReco_C15d (15C + d, D2 300 torr) ===" << cNORMAL << "\n"
             << "  in  : " << inputFile << "\n"
             << "  par : " << digiParFile << "\n"
             << "  geo : " << geoManFile << "\n"
             << "  out : " << outputFile << "\n";

   if (gSystem->AccessPathName(inputFile.Data())) {
      std::cout << cRED << "ERROR: input HDF5 not found: " << inputFile << cNORMAL << std::endl;
      return;
   }
   if (gSystem->AccessPathName(digiParFile.Data())) {
      std::cout << cRED << "ERROR: par file not found: " << digiParFile << cNORMAL << std::endl;
      return;
   }
   if (gSystem->AccessPathName(geoManFile.Data())) {
      std::cout << cRED << "ERROR: geometry not found: " << geoManFile << "\n"
                << "  Generate it once with:  root -b -q " << geomDir << "ATTPC_D300torr_v2.C" << cNORMAL << std::endl;
      return;
   }

   FairRunAna *run = new FairRunAna();
   run->SetOutputFile(outputFile);
   run->SetGeomFile(geoManFile);

   FairRuntimeDb *rtdb = run->GetRuntimeDb();
   FairParAsciiFileIo *parIo1 = new FairParAsciiFileIo();
   parIo1->open(digiParFile.Data(), "in");
   rtdb->setFirstInput(parIo1);
   rtdb->getContainer("AtDigiPar");

   auto fAtMapPtr = std::make_shared<AtTpcMap>();
   fAtMapPtr->ParseXMLMap(mapDir.Data());
   fAtMapPtr->GeneratePadPlane();

   // --- Unpack ---
   // a2091 mixes two HDF5 layouts. All 15C+d runs are the legacy remerged one, but 11 of the 15C+p
   // runs (0148 0149 0164 0167 0170 0171 0174 0176 0177 0178 0182) are the raw libattpc_merger
   // layout, on which AtHDFUnpacker silently returns 0 events. Pick the reader automatically so
   // this macro can also reconstruct 15C+p (pass the H2 par and geometry).
   std::unique_ptr<AtHDFUnpacker> unpacker;
   if (AtMergerHDFUnpacker::IsMergerFile(inputFile.Data())) {
      std::cout << "Format: RAW libattpc_merger (/events/get_traces) -> AtMergerHDFUnpacker" << std::endl;
      unpacker = std::make_unique<AtMergerHDFUnpacker>(fAtMapPtr);
   } else {
      unpacker = std::make_unique<AtHDFUnpacker>(fAtMapPtr);
   }
   unpacker->SetInputFileName(inputFile.Data());
   unpacker->SetNumberTimestamps(2);
   unpacker->SetBaseLineSubtraction(true);
   // ★ The chunk offset must be set HERE, on the unpacker, and before it is moved into the task.
   // FairRunAna::Run(first, last) does NOT drive the HDF5 unpacker's event counter: AtHDFUnpacker
   // forms its dataset name from fDataEventID = fFirstEvent + fEventID, so passing a start event to
   // Run() is silently ignored and every chunk re-reads the SAME events. That was verified: two
   // chunks asked for events 0-599 and 600-1199 returned byte-identical output.
   if (firstEvent > 0)
      unpacker->SetInitialEventID(firstEvent);
   auto unpackTask = new AtUnpackTask(std::move(unpacker));
   unpackTask->SetPersistence(persistRaw);

   // --- PSA: pads -> 3D hits ---
   AtPSA *psa = nullptr;
   if (psaType == "multifit") {
      auto p = new AtPSAMultiFit();
      p->SetThreshold(psaThreshold);
      if (psaMinSep > 0)
         p->SetMinSeparation(psaMinSep);
      /// ★ floatTau makes AtHit::GetTraceIntegral() a REAL measurement. With the peaking time
      /// fixed (the default) MultiFit sets Q = A*fRespIntegral*tau and amp = A*fRespPeakVal, so
      /// the "trace integral" is EXACTLY a constant multiple of the amplitude -- measured on
      /// run_0016, 2.9618 for every one of 57,151 hits, rms/mean 0.0000. It therefore carries no
      /// width information and AtSpyralPID::SetUseTraceIntegral cannot do anything. Spyral
      /// integrates the real trace, which is why its dE/dx behaves differently at high ionisation.
      if (psaFloatTau || pidUseIntegral) // the integral is meaningless without a fitted width
         p->SetFloatPeakingTime(kTRUE);
      psa = p;
      std::cout << "  PSA : AtPSAMultiFit (thr " << psaThreshold
                << ((psaFloatTau || pidUseIntegral) ? ", peaking time FLOATED)\n" : ")\n");
   } else {
      auto p = new AtPSAMax();
      p->SetThreshold(psaThreshold);
      psa = p;
      std::cout << "  PSA : AtPSAMax (thr " << psaThreshold << ")\n";
   }
   AtPSAtask *psaTask = new AtPSAtask(psa);
   psaTask->SetPersistence(persistRaw);
   psaTask->SetOutputBranch("AtEventH");

   // --- Space-charge correction: AtEventH -> AtEventCorrected ---
   auto SCModel = std::make_unique<AtEDistortionModel>();
   SCModel->SetCorrectionMaps(zlutFile.Data(), radlutFile.Data(), tralutFile.Data());
   auto SCTask = new AtSpaceChargeCorrectionTask(std::move(SCModel));
   SCTask->SetInputBranch("AtEventH");

   // --- PRA: AtEventCorrected -> AtPatternEvent ---
   std::unique_ptr<AtPATTERN::AtPRA> praAlgo;
   if (praType == "hdbscan") {
      auto p = std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>();
      p->SetMinClusterSize(20);
      p->SetMinSamples(8);
      p->SetClusterSelectionEpsilon(10.0);
      p->SetJoinMethod("mover");
      p->SetMinClusterSizeJoin(15);
      p->SetCircleOverlapRatio(0.25);
      p->SetMotionGapTol(40);
      p->SetMotionAngleTol(35);
      praAlgo = std::move(p);
      std::cout << "  PRA : AtTrackFinderHDBSCAN (mover)\n";
   } else {
      auto p = std::make_unique<AtPATTERN::AtTrackFinderTC>();
      p->SetClusterRadius(clusterRadius);
      p->SetClusterDistance(clusterDistance);
      praAlgo = std::move(p);
      std::cout << "  PRA : AtTrackFinderTC (triplclust)\n";
   }
   // Built unconditionally and only ADDED when doClean: creating it inside an if-block trips
   // cling's header autoloading ("AtDigiPar is an incomplete type" further down).
   auto cleaner = std::make_unique<AtTools::DataCleaning::AtDirDeDxCleaner>();
   auto cleanTask = new AtDataCleaningTask(std::move(cleaner));
   cleanTask->SetInputBranch(doSC ? "AtEventCorrected" : "AtEventH");
   cleanTask->SetOutputBranch("AtEventClean");
   cleanTask->SetPersistence(false);
   AtPRAtask *praTask = new AtPRAtask(std::move(praAlgo));
   praTask->SetInputBranch(doClean ? "AtEventClean" : (doSC ? "AtEventCorrected" : "AtEventH"));
   if (doClean)
      std::cout << "  CLEAN: AtDirDeDxCleaner before the PRA\n";
   praTask->SetOutputBranch("AtPatternEvent");
   praTask->SetPersistence(true);

   // ★ PAR SANITY CHECK. A single standalone comment line inside the [AtDigiPar] block makes
   // FairParAsciiFileIo stop parsing there, and everything after it silently reads as 0 -- the PSA
   // then prints "Sampling Rate : -1 ns, Drift Velocity : 0" and every hit z collapses to ~0, which
   // looks like data rather than a broken file. Refuse to run instead of producing that.
   {
      auto *dp = dynamic_cast<AtDigiPar *>(rtdb->getContainer("AtDigiPar"));
      rtdb->initContainers(0);
      if (dp == nullptr || dp->GetTBTime() <= 0 || dp->GetDriftVelocity() <= 0 ||
          dp->GetTBEntrance() <= 0 || dp->GetZPadPlane() <= 0) {
         std::cout << cRED << "ERROR: " << digiParFile << " did not parse.\n"
                   << "  TBTime=" << (dp ? dp->GetTBTime() : -1)
                   << " dv=" << (dp ? dp->GetDriftVelocity() : -1)
                   << " TBEntrance=" << (dp ? dp->GetTBEntrance() : -1)
                   << " ZPadPlane=" << (dp ? dp->GetZPadPlane() : -1) << "\n"
                   << "  Check for standalone comment lines INSIDE the [AtDigiPar] block."
                   << cNORMAL << std::endl;
         return;
      }
      std::cout << cGREEN << "  par OK: " << dp->GetTBTime() << " ns, dv " << dp->GetDriftVelocity()
                << " cm/us, entrance TB " << dp->GetTBEntrance() << cNORMAL << "\n";
   }

   run->AddTask(unpackTask);
   run->AddTask(psaTask);
   if (doSC)
      run->AddTask(SCTask);
   if (doClean)
      run->AddTask(cleanTask);
   run->AddTask(praTask);

   // --- PID: AtPatternEvent -> AtPIDEvent, then per-run gain matching of its dE/dx ---
   if (doPID) {
      AtPIDTask *pidTask = new AtPIDTask();
      pidTask->SetInputBranch("AtPatternEvent");
      pidTask->SetOutputBranch("AtPIDEvent");
      pidTask->SetBField(bField);
      pidTask->SetMinPoints(pidMinPoints);
      pidTask->SetZTieTolerance(pidZTieTol);
      if (pidUseIntegral) {
         pidTask->SetUseTraceIntegral(kTRUE);
         std::cout << "  PID : dE/dx from the INTEGRATED pulse (Spyral-like); peaking time floated\n";
      }
      pidTask->SetPersistence(kTRUE);
      run->AddTask(pidTask);
      std::cout << "  PID  : ON (minPoints=" << pidMinPoints << ", zTieTol=" << pidZTieTol << ", B=" << bField
                << ")\n";

      if (gainMatch) {
         TString tbl = gainTable.Length() ? gainTable : (dir + "/macro/Unpack_HDF5/C15d/gainmatch_C15d.csv");
         const Int_t runNo = AtGainMatchTask::RunNumberFromName(fileName);
         if (runNo < 0) {
            std::cout << cRED << "ERROR: cannot parse a run number from '" << fileName
                      << "' -- gain matching would use the wrong factor. Aborting." << cNORMAL << std::endl;
            return;
         }
         auto *gainTask = new AtGainMatchTask(tbl.Data(), runNo);
         run->AddTask(gainTask); // AFTER AtPIDTask: it rescales that branch in place
         std::cout << "  GAIN : ON (run " << runNo << ", " << tbl << ")\n";
      } else {
         std::cout << "  GAIN : OFF (raw dE/dx persisted; gain match is applied downstream)\n";
      }
   }

   std::cout << "***** Starting Init ******" << std::endl;
   run->Init();
   std::cout << "***** Ending Init ******" << std::endl;

   auto numEvents = unpackTask->GetNumEvents();
   std::cout << "Run contains " << numEvents << " events." << std::endl;
   if (nEvents > 0 && nEvents < numEvents)
      numEvents = nEvents;
   std::cout << cGREEN << "Reconstructing (unpack+PSA+SC+PRA) " << numEvents << " events." << cNORMAL << std::endl;

   if (firstEvent > 0)
      std::cout << cGREEN << "  chunk: events " << firstEvent << " .. " << firstEvent + numEvents << cNORMAL << "\n";
   run->Run(0, numEvents);

   timer.Stop();
   std::cout << "\n" << cGREEN << "Done." << cNORMAL << " " << outputFile << "\n"
             << "Real " << timer.RealTime() << " s, CPU " << timer.CpuTime() << " s" << std::endl;
}
