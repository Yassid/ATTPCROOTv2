// per-event dump of the dd ntuple with the ADOPTED selection and transforms (binbuild.C, CFG[0], VZLO 300):
// run event ke thlab(corr) thcm ex vz  -> dd_events.txt  (joined with the FRIBDAQ trigger word in trig_direct.py)
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/binbuild.C"
void dumpev(){
  VZLO=300; CFG[0].vzHi=900; CFG[0].chi2=5.0; Pars A=parsOf(CFG[0]);
  TFile f(CFG[0].file); TTree* t=(TTree*)f.Get("dd");
  int run,ev,np; double ke,th,vz,c2; float ic;
  t->SetBranchAddress("run",&run); t->SetBranchAddress("event",&ev); t->SetBranchAddress("ke",&ke);
  t->SetBranchAddress("theta",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
  t->SetBranchAddress("ic",&ic); t->SetBranchAddress("npulse",&np);
  FILE* o=fopen("dd_events.txt","w"); fprintf(o,"# run event ke thlab thcm ex vz\n"); long n=0;
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
    if(c2>A.chi2||ke<A.keLo||ke>A.keHi||vz<A.vzLo||vz>A.vzHi||ic<A.icLo||ic>A.icHi) continue;
    double thf=std::fabs(th); if(thf>90) thf=180-thf;
    double thc=thCorr(A,thf,ke), eb=ebAt(A,vz,true), e=exOf(A,eb,thc,ke); if(!std::isfinite(e)) continue;
    fprintf(o,"%d %d %.4f %.3f %.3f %.4f %.1f\n",run,ev,ke,thc,thcmProj(A,eb,thc,ke),e,vz); n++; }
  fclose(o); printf("%ld events\n",n);
}
