// Dump for the late-run fast-deuteron loss study: points file (pattern level, gain-matched) and the fitted dd ntuple.
// -> pts.bin: run event trackID sqrtdedx brho polar ic npulse vtxz vtxr nclusters (float32 x11)
// -> dd.bin : run event trackID ke theta vz chi2ndf ic npulse (float32 x9)
void dumpstages(){
  TFile g("../pid/points_mfi_C15d.root"); auto p=(TTree*)g.Get("pts");
  Int_t run,event,trackID,npulse,ncl; Float_t sq,br,pol,ic,vz,vr;
  p->SetBranchAddress("run",&run);p->SetBranchAddress("event",&event);p->SetBranchAddress("trackID",&trackID);p->SetBranchAddress("npulse",&npulse);
  p->SetBranchAddress("nclusters",&ncl);p->SetBranchAddress("sqrtdedx",&sq);p->SetBranchAddress("brho",&br);p->SetBranchAddress("polar",&pol);
  p->SetBranchAddress("ic",&ic);p->SetBranchAddress("vtxz",&vz);p->SetBranchAddress("vtxr",&vr);
  FILE*o=fopen("pts.bin","wb"); float b[11];
  for(Long64_t i=0;i<p->GetEntries();++i){p->GetEntry(i); float x[11]={(float)run,(float)event,(float)trackID,sq,br,pol,ic,(float)npulse,vz,vr,(float)ncl}; fwrite(x,4,11,o);} fclose(o);
  TFile f("../dd/plots_mfi/dd_kin_C15d.root"); auto t=(TTree*)f.Get("dd");
  Int_t r2,e2,t2,np2; Float_t ke,th,vz2,c2,ic2; // types may be double: check
  TBranch* bk=t->GetBranch("ke"); TString ty=((TLeaf*)bk->GetListOfLeaves()->At(0))->GetTypeName(); printf("ke type %s\n",ty.Data());
  Double_t dke,dth,dvz,dc2,dic;
  bool dbl = ty=="Double_t";
  t->SetBranchAddress("run",&r2);t->SetBranchAddress("event",&e2);t->SetBranchAddress("trackID",&t2);t->SetBranchAddress("npulse",&np2);
  if(dbl){t->SetBranchAddress("ke",&dke);t->SetBranchAddress("theta",&dth);t->SetBranchAddress("vz",&dvz);t->SetBranchAddress("chi2ndf",&dc2);t->SetBranchAddress("ic",&dic);}
  else{t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);t->SetBranchAddress("vz",&vz2);t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic2);}
  FILE*q=fopen("dd.bin","wb");
  for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); if(dbl){ke=dke;th=dth;vz2=dvz;c2=dc2;ic2=dic;} float x[9]={(float)r2,(float)e2,(float)t2,ke,th,vz2,c2,ic2,(float)np2}; fwrite(x,4,9,q);} fclose(q);
  printf("DONE %lld %lld\n",p->GetEntries(),t->GetEntries());
}
