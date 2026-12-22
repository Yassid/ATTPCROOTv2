// The ADOPTED (d,d') angular-distribution fit (C15p/levels_15C/scripts/angfinal.C, unmodified) run per run block:
// only CFG[0].file changes. Real states must keep a constant yield per beam ion. Run from ~/Data/C15d_statefit
// (angfinal reads dd_cmbins.root there); the driver script backs that file up and restores it.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/angfinal.C"
void blockfit(int a=13,int b=44){
  static TString fn; fn=Form("/home/yassid/Data/C15d_contam/dd_runs%d_%d.root",a,b);
  CFG[0].file=fn.Data(); printf("#### BLOCK %d-%d  file %s\n",a,b,CFG[0].file);
  angfinal();
}
