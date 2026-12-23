// Track + fit + selection efficiency of 15C(d,d') per theta_CM bin, from the simulation fitted with the DATA's GENFIT
// production arguments (fit_sim.sh). Per simulated entry:
//   DENOMINATOR: a primary MC deuteron with true vz in [300,900] mm; true theta_CM (excm.h::thcmProj, Ebeam(vz)
//                as acceptance3d_C15dd.C) in the bin.
//   NUMERATOR  : a fitted track with ndf>0, chi2/ndf<5, KE 0.5-18, fitted vz 300-900, finite Ex, transformed with
//                the ADOPTED data transforms (binbuild.C parsOf(CFG[0])) -- counted in its RECONSTRUCTED theta_CM bin
//                (eff_reco: what the data analysis divides by, migration included) and in its TRUE bin (eff_true).
//   One track per entry at most (the one with the most degrees of freedom). No PID gate: that efficiency is
//   measured on the data (contam/gatepass_perrun.txt).
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/binbuild.C"
void effsim(TString tag="ex00.00", TString outTxt=""){
  gSystem->Load("libAtReconstruction.so"); gErrorIgnoreLevel=kFatal;
  const double md=2.0141017781*931.49401;
  Pars T; T.ebeam=191.25; T.mBeam=15.0105993; T.mTarg=2.014102; T.mEject=2.014102; T.mResid=15.0105993;
  T.kcOn=false; T.ebzOn=true; T.ebzSlope=11.0; T.ebzPivot=500;              // truth: as acceptance3d_C15dd.C
  VZLO=300; CFG[0].vzHi=900; CFG[0].chi2=5.0; Pars A=parsOf(CFG[0]);       // reco: adopted data transforms
  TFile fm("/home/yassid/Data/C15dd_sim/"+tag+"_sim.root"), fg("/home/yassid/Data/C15dd_sim/fit/"+tag+"_genfit_d.root");
  TTree *tm=(TTree*)fm.Get("cbmsim"), *tg=(TTree*)fg.Get("cbmsim");
  TClonesArray *mc=nullptr,*te=nullptr;
  tm->SetBranchStatus("*",0); tm->SetBranchStatus("MCTrack*",1); tm->SetBranchAddress("MCTrack",&mc);
  tg->SetBranchStatus("*",0); tg->SetBranchStatus("AtTrackingEvent*",1); tg->SetBranchAddress("AtTrackingEvent",&te);
  const int NB=10; const double C0=10,CS=5;
  double G[NB]={0},NR[NB]={0},NT[NB]={0}; long nfit=0;
  TH1D hEx("hEx",";Ex reco - true",200,-5,5);
  double exTrue=TString(tag(2,tag.Length()-2)).Atof();
  Long64_t n=std::min(tm->GetEntries(),tg->GetEntries());
  for(Long64_t i=0;i<n;i++){ tm->GetEntry(i); tg->GetEntry(i);
    double tcm=-1,vzt=-1;
    for(int j=0;j<mc->GetEntriesFast();j++){ auto* m=(FairMCTrack*)mc->At(j);
      if(m->GetPdgCode()!=1000010020||m->GetMotherId()!=-1) continue;
      double px=m->GetPx()*1000,py=m->GetPy()*1000,pz=m->GetPz()*1000,p=std::sqrt(px*px+py*py+pz*pz);
      double ke=std::sqrt(p*p+md*md)-md,th=std::acos(pz/p)*180/M_PI; vzt=m->GetStartZ()*10.0;
      tcm=thcmProj(T,ebAt(T,vzt,true),th,ke); break; }
    if(tcm<0||vzt<300||vzt>900) continue;
    int bt=(int)((tcm-C0)/CS); if(bt>=0&&bt<NB) G[bt]++;
    if(!te||te->GetEntries()==0) continue; auto* ev=(AtTrackingEvent*)te->At(0); if(!ev) continue;
    double bestNdf=-1,ke=0,th=0,vz=0,c2=1e9;
    for(auto& ft: ev->GetFittedTracks()){ if(!ft) continue; const auto& md2=ft->GetTrackMetadata(); if(!md2) continue;
      double ndf=md2->GetNdf(); if(!(ndf>0)||ndf<=bestNdf) continue; bestNdf=ndf; c2=md2->GetChi2()/ndf;
      const auto& k=ft->GetKinematicsXtr(); ke=k.kineticEnergy; th=k.theta*TMath::RadToDeg(); vz=ft->GetVertex().Z(); }   // keXtr/thetaXtr, as dd/kin_dd_C15d.C
    if(bestNdf<0||!(ke>0)) continue; nfit++;
    if(c2>A.chi2||ke<A.keLo||ke>A.keHi||vz<A.vzLo||vz>A.vzHi) continue;
    double thf=std::fabs(th); if(thf>90) thf=180-thf;
    double thc=thCorr(A,thf,ke),eb=ebAt(A,vz,true),e=exOf(A,eb,thc,ke); if(!std::isfinite(e)) continue;
    double tr=thcmProj(A,eb,thc,ke); hEx.Fill(e-exTrue);
    int br=(int)((tr-C0)/CS); if(br>=0&&br<NB) NR[br]++; if(bt>=0&&bt<NB) NT[bt]++; }
  printf("%s: fitted %ld   Ex(reco)-Ex(true) median shift %.3f\n",tag.Data(),nfit,[&]{double q=0.5,x; hEx.GetQuantiles(1,&x,&q); return x;}());
  FILE* o=outTxt.Length()?fopen(outTxt,"w"):stdout;
  fprintf(o,"# %s  Ex %.2f  bin  gen  eff_reco  err  eff_true  err\n",tag.Data(),exTrue);
  for(int b=0;b<NB;b++){ double g=G[b]; double er=g?NR[b]/g:0, et=g?NT[b]/g:0;
    fprintf(o,"%5.2f %4.0f-%-4.0f %7.0f  %6.3f %6.3f  %6.3f %6.3f\n",exTrue,C0+b*CS,C0+(b+1)*CS,g,er,g?std::sqrt(std::max(er*(1-er),1e-4)/g):0,et,g?std::sqrt(std::max(et*(1-et),1e-4)/g):0); }
  if(o!=stdout) fclose(o);
}
