// Per-run migration test: g.s., continuum and TOTAL per beam ion in theta_CM 10-35 (adopted selection, explorer
// transforms, thcmProj as in binbuild), plus a migration proxy (fraction of selected tracks with chi2/ndf in 1-5).
// Reads the full dd ntuple (all runs). Output: perrun_mig.txt
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/angfinal.C"
void perrun_mig(){
  Pars A=parsOf(CFG[0]); A.chi2=5; A.vzLo=300; A.vzHi=900;
  TFile f(CFG[0].file); TTree* t=(TTree*)f.Get("dd");
  int run,np; double ke,th,vz,c2; float ic;
  t->SetBranchAddress("run",&run);t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);
  t->SetBranchAddress("vz",&vz);t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic);
  std::map<int,std::array<double,7>> M; // gs, low(-2..-0.5), mid(0.5..2.5), cont(2.5..12), tot, nsel, nchi1
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
    if(c2>A.chi2||ke<A.keLo||ke>A.keHi||vz<A.vzLo||vz>A.vzHi||ic<A.icLo||ic>A.icHi) continue;
    double thf=std::fabs(th); if(thf>90) thf=180-thf;
    double thc=thCorr(A,thf,ke), eb=ebAt(A,vz,true), e=exOf(A,eb,thc,ke); if(!std::isfinite(e)) continue;
    auto& m=M[run]; m[5]++; if(c2>1) m[6]++;
    double tcm=thcmProj(A,eb,thc,ke); if(tcm<10||tcm>35||e<-2||e>12) continue;
    m[4]++; if(std::fabs(e)<0.5) m[0]++; else if(e<-0.5) m[1]++; else if(e<2.5) m[2]++; else m[3]++; }
  FILE* o=fopen("perrun_mig.txt","w"); fprintf(o,"# run gs low mid cont tot nsel nchi1\n");
  for(auto& [r,m]:M) fprintf(o,"%d %.0f %.0f %.0f %.0f %.0f %.0f %.0f\n",r,m[0],m[1],m[2],m[3],m[4],m[5],m[6]);
  fclose(o); printf("wrote perrun_mig.txt (%zu runs)\n",M.size());
}
