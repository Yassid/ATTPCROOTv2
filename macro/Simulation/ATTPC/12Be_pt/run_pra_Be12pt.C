/// @file run_pra_Be12pt.C
/// @brief Re-run ONLY cleaning + pattern recognition on the AtEventH (PSA hits) already persisted by
///        run_reco_Be12pt.C, so a second finder sees EXACTLY the same digitised hits. Same cleaner
///        and finder settings as the data (see run_reco_Be12pt.C).
///   root -b -q 'run_pra_Be12pt.C("reco/pt_gs_hdb_reco.root","reco/pt_gs_tc_reco.root","tc")'
void run_pra_Be12pt(TString inFile, TString outFile, TString praType = "tc", TString paramFile = "ATTPC.a1954_Be12_sim.par",
                    Int_t hdMcs = 20, Int_t hdMs = 8)
{
   TString dir = getenv("VMCWORKDIR");
   FairRunAna *fRun = new FairRunAna();
   fRun->SetSource(new FairFileSource(inFile));
   fRun->SetOutputFile(outFile);
   auto *parIo = new FairParAsciiFileIo();
   parIo->open((dir + "/parameters/" + paramFile).Data(), "in");
   fRun->GetRuntimeDb()->setFirstInput(parIo);

   auto cleaner = std::make_unique<AtTools::DataCleaning::AtDirDeDxCleaner>();
   auto *cleanTask = new AtDataCleaningTask(std::move(cleaner));
   cleanTask->SetInputBranch("AtEventH");
   cleanTask->SetOutputBranch("AtEventClean");
   cleanTask->SetPersistence(kFALSE);

   std::unique_ptr<AtPATTERN::AtPRA> pra;
   if (praType == "tc") {
      auto tc = std::make_unique<AtPATTERN::AtTrackFinderTC>();
      tc->SetClusterRadius(15.0);
      tc->SetClusterDistance(7.5);
      pra = std::move(tc);
      std::cout << "PRA   : AtTrackFinderTC (triplclust)" << std::endl;
   } else {
      auto hdb = std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>();
      hdb->SetMinClusterSize(hdMcs); hdb->SetMinSamples(hdMs); hdb->SetClusterSelectionEpsilon(10.0);
      hdb->SetJoinMethod("mover"); hdb->SetMinClusterSizeJoin(15); hdb->SetCircleOverlapRatio(0.25);
      hdb->SetMotionGapTol(40); hdb->SetMotionAngleTol(35);
      pra = std::move(hdb);
      std::cout << "PRA   : AtTrackFinderHDBSCAN mover (mcs " << hdMcs << ", ms " << hdMs << ")" << std::endl;
   }
   auto *praTask = new AtPRAtask(std::move(pra));
   praTask->SetInputBranch("AtEventClean");
   praTask->SetOutputBranch("AtPatternEvent");
   praTask->SetPersistence(kTRUE);
   fRun->AddTask(cleanTask);
   fRun->AddTask(praTask);
   fRun->Init();
   fRun->Run();
   std::cout << "PRA-only pass done -> " << outFile << std::endl;
}
