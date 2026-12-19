/// @file Be12_pt_sim.C
/// @brief a1954 12Be(p,t)10Be simulation (and 12Be(p,p) for detector tuning), matched to the
///        12Be running conditions. Built 2026-12-19 from 16C_pt/C16_pt_sim.C.
///
/// PURPOSE. The 12Be(p,t) data show no 10Be level: the tritons fill the kinematic loop as a
/// continuum and the fast g.s. branch (60-86 MeV, Brho 2.1-2.3 Tm at theta_lab 5-25) is nearly
/// empty. Only a simulation of the g.s. through the SAME chain says whether a populated g.s. would
/// survive reconstruction + gate + fit, and where it would land.
///
/// CONDITIONS (a1954, 12Be setting):
///     B = 2.85 T (generated at -28.5 kG = DATA convention, see below)
///     H2 at 600 TORR, 293 K, rho 6.616e-5 g/cm3, geometry ATTPC_H600torr.root (NOT 300 torr --
///        that was the 14C setting; reference_a1954_gas_density)
///     beam 12Be, ENTRANCE energy default 159.5 MeV. The analysis solves the kinematics with a
///        CONSTANT 155 MeV (tuned in-sample on the elastic peak), and CATIMA gives 9.1 MeV/m for
///        12Be in this gas, so 159.5 at the entrance puts the MEAN vertex near 155. Verify from
///        truth (Be12_pt_truth_check.C) -- do not assume.
///
/// Q(p,t) = M(12Be)+M(p)-M(t)-M(10Be) = +4.81 MeV. Positive, so two branches per lab angle:
/// g.s. fast branch 86 -> 37 MeV over theta_lab 5-35, slow branch 4.7 -> 11 MeV, loop tip ~38 deg.
///
/// channel = "pt" (default): ejectile triton, residual 10Be at resEx.
/// channel = "pp": ejectile proton, residual 12Be at resEx -- ONLY for tuning gain / diffusion
///     against the data's elastic protons (the one Z=1 sample identified without ambiguity).
///
/// AtTPC2Body ranges over the RESIDUAL's cm angle; analysis convention theta_cm = pi - theta3_cm.
/// Full 2-178 for (p,t): truncating the range builds the answer into the input.
///
///   root -l 'Be12_pt_sim.C(2000)'
///   root -l 'Be12_pt_sim.C(20000,2.,178.,"TGeant4",-28.5,"./data/pt_gs.root",0.0,5001)'
///   root -l 'Be12_pt_sim.C(4000,5.,120.,"TGeant4",-28.5,"./data/pp_el.root",0.0,5101,159.5,"pp")'
///
/// @note Mass argument convention: AT-TPC sim macros pass the ion mass in amu to AtTPCIonGenerator
/// (documented as GeV). Repo-wide; kept for comparability. Verify the beam energy from truth.
void Be12_pt_sim(Int_t nEvents = 2000, Double_t thetaMinCM = 2.0, Double_t thetaMaxCM = 178.0,
                TString mcEngine = "TGeant4", Double_t bFieldkG = -28.5, TString outFile = "./data/attpcsim.root",
                Double_t resEx = 0.0, UInt_t seed = 0, Double_t Ebeam = 159.5,
                 TString channel = "pt", TString geoFile = "ATTPC_H600torr.root")
{
   // Parallel jobs with no seed produce byte-identical events, so "more statistics" would be the
   // same sample copied. seed = 0 keeps ROOT's time-based default; pass a distinct value per job.
   if (seed != 0)
      gRandom->SetSeed(seed);
   // Print the REQUESTED seed: gRandom->GetSeed() returns TRandom3's internal state counter, not
   // the seed, so it cannot be used to verify that a parallel run was actually seeded.
   std::cout << "RNG seed requested: " << seed << std::endl;
   TString dir = getenv("VMCWORKDIR");
   TString parFile = "./data/attpcpar_Be12.root";
   const bool isPP = (channel == "pp");
   if (!isPP && channel != "pt") { std::cout << "unknown channel " << channel << std::endl; return; }

   TStopwatch timer;
   timer.Start();

   FairRunSim *run = new FairRunSim();
   run->SetName(mcEngine);
   run->SetOutputFile(outFile);
   FairRuntimeDb *rtdb = run->GetRuntimeDb();

   run->SetMaterials("media.geo");

   FairModule *cave = new AtCave("CAVE");
   cave->SetGeometryFileName("cave.geo");
   run->AddModule(cave);

   FairDetector *ATTPC = new AtTpc("ATTPC", kTRUE);
   ATTPC->SetGeometryFileName(geoFile); // default ATTPC_H600torr.root: H2 600 torr, rho 6.616e-5 (293 K)
   std::cout << "\033[1;33m[Be12_pt_sim] transport gas geometry: " << geoFile << "\033[0m" << std::endl;
   run->AddModule(ATTPC);

   // Field sign follows the a1954 lesson: generate in the DATA convention so that the sense of
   // rotation matches, otherwise anything inferring direction from curvature (AtSpyralPID) rejects
   // most of the simulated tracks and the acceptance measures the sign error instead of the
   // detector.
   AtConstField *fMagField = new AtConstField();
   fMagField->SetField(0., 0., bFieldkG);                 // kG
   fMagField->SetFieldRegion(-50, 50, -50, 50, -10, 230); // cm
   run->SetField(fMagField);

   FairPrimaryGenerator *primGen = new FairPrimaryGenerator();

   // -----   Beam : 12Be   ---------------------------------------------------
   Int_t z = 4;  // atomic number
   Int_t a = 12; // mass number
   Int_t q = 0;  // charge state
   Int_t m = 1;  // multiplicity
   const Double_t u = 931.49401, mBeamMeV = 12.026921 * u;
   Double_t pTot = std::sqrt(Ebeam * Ebeam + 2 * Ebeam * mBeamMeV) / 1000.0; // GeV/c
   Double_t px = 0.000 / a;
   Double_t py = 0.000 / a;
   Double_t pz = pTot / a; // GeV/c per nucleon
   Double_t BExcEner = 0.0;
   Double_t Bmass = 12.026921;   // amu (repo convention -- see the note above)
   Double_t NomEnergy = Ebeam; // MeV

   // maxELoss CONTROLS THE REACTION RATE and is not cosmetic: AtTPCIonGenerator samples a threshold
   // uniformly in [0, maxELoss] and the reaction fires once the accumulated beam loss exceeds it.
   // Too large -> most events never react; too small -> vertices pile up at the entrance.
   // 12Be at ~157 MeV in H2 600 torr loses 9.1 MeV/m (CATIMA), i.e. ~9.1 MeV over the 1 m drift.
   // VERIFY from truth that the vertex is flat (Be12_pt_truth_check.C).
   Double_t maxELoss = 9.1; // MeV

   AtTPCIonGenerator *ionGen =
      new AtTPCIonGenerator("Ion", z, a, q, m, px, py, pz, BExcEner, Bmass, NomEnergy, maxELoss);
   ionGen->SetSpotRadius(0, -100, 0);
   primGen->AddGenerator(ionGen);

   // -----   Two-body reaction: 12Be(p,t)10Be  or  12Be(p,p)12Be   ---------
   std::vector<Int_t> Zp, Ap, Qp;
   std::vector<Double_t> Pxp, Pyp, Pzp, Mass, ExE;
   Int_t mult = 4;         // beam, target, heavy residual, light ejectile -- must be 4
   Double_t ResEner = 0.0; // unused
   auto add = [&](int Z, int A, double px_, double py_, double pz_, double mass, double ex) {
      Zp.push_back(Z); Ap.push_back(A); Qp.push_back(0);
      Pxp.push_back(px_); Pyp.push_back(py_); Pzp.push_back(pz_); Mass.push_back(mass); ExE.push_back(ex);
   };
   add(z, a, px, py, pz, 12.026921, BExcEner);       // beam 12Be (atomic mass, uma)
   add(1, 1, 0, 0, 0, 1.0078250322, 0.0);            // target p
   if (isPP) {
      add(4, 12, 0, 0, 0, 12.026921, resEx);         // residual 12Be (elastic: resEx = 0)
      add(1, 1, 0, 0, 0, 1.0078250322, 0.0);         // ejectile p
   } else {
      // 10Be: 0+ g.s., 2+ 3.368, then the 5.96 doublet / 6.18 / 6.26 below S_n = 6.812.
      add(4, 10, 0, 0, 0, 10.013534, resEx);         // residual 10Be
      add(1, 3, 0, 0, 0, 3.0160492779, 0.0);         // ejectile t (atomic 3H)
   }

   Double_t ThetaMinCMS = thetaMinCM;
   Double_t ThetaMaxCMS = thetaMaxCM;
   std::cout << (isPP ? "12Be(p,p)12Be" : "12Be(p,t)10Be") << "  ENTRANCE Ebeam = " << Ebeam << " MeV (" << Ebeam / 12
             << " MeV/u),  p = " << pTot * 1000 << " MeV/c" << std::endl;
   std::cout << "residual excitation = " << resEx << " MeV" << std::endl;
   std::cout << "CM angular range: " << ThetaMinCMS << " - " << ThetaMaxCMS << " deg" << std::endl;

   AtTPC2Body *TwoBody = new AtTPC2Body("TwoBody", &Zp, &Ap, &Qp, mult, &Pxp, &Pyp, &Pzp, &Mass, &ExE, ResEner,
                                        ThetaMinCMS, ThetaMaxCMS);
   primGen->AddGenerator(TwoBody);

   run->SetGenerator(primGen);
   run->SetStoreTraj(kTRUE);

   run->Init();

   Bool_t kParameterMerged = kTRUE;
   FairParRootFileIo *parOut = new FairParRootFileIo(kParameterMerged);
   parOut->open(parFile.Data());
   rtdb->setOutput(parOut);
   rtdb->saveOutput();
   rtdb->print();

   run->Run(nEvents);
   run->CreateGeometryFile("./data/geofile_Be12_pt_full.root");

   timer.Stop();
   std::cout << std::endl
             << "Macro finished successfully." << std::endl
             << "Output file is " << outFile << std::endl
             << "Real time " << timer.RealTime() << " s, CPU time " << timer.CpuTime() << " s" << std::endl;
}
