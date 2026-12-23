// STUDY (not the adopted config): blockspec.C with a raised KE threshold. Ex spectra per run block, per beam ion, with the ADOPTED selection and theta_CM binning
// (angfinal.C: chi2<5, vz 300-900, setCM(10,5,60)). binbuild() is called unmodified; RUN FROM A
// SCRATCH DIRECTORY (it writes dd_cmbins.root in the cwd). Output: blockspec_ke<keLo>.root in the cwd.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/angfinal.C"
void blockspec_ke(double keLo=3.0,double c2=5.0){
  const char* blk[3]={"13_44","49_87","99_133"}; const double neff[3]={1.3424e8,2.3759e8,3.2012e8};
  TFile out(Form("blockspec_ke%.1f_c%.2f.root",keLo,c2),"RECREATE");
  setCM(10,5,60); VZLO=300; BB_QUIET=true;
  static TString fn[3];
  for(int k=0;k<3;k++){
    fn[k]=Form("/home/yassid/Data/C15d_contam/dd_runs%s.root",blk[k]);
    CFG[0].file=fn[k].Data(); CFG[0].vzHi=900; CFG[0].chi2=c2; CFG[0].keLo=keLo; CFG[1].file="/nonexistent.root";
    binbuild();
    TFile f("dd_cmbins.root");
    for(int i=0;i<NCM;i++){ auto* h=(TH1D*)f.Get(Form("ATTPCROOT_cm%d",i)); if(!h) continue;
      out.cd(); auto* c=(TH1D*)h->Clone(Form("b%d_cm%d",k,i)); c->Scale(1e8/neff[k]); c->Write(); }
    f.Close();
  }
  out.Close(); printf("wrote\n");
}
