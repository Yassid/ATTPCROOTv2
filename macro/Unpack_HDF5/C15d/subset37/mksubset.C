// runs >= 37 of the dd ntuple (PID-gate pass >= 0.9, contam/gatepass_perrun.txt); runs without N_eff excluded
void mksubset(){
  TFile f("../dd/plots_mfi/dd_kin_C15d.root"); TTree* t=(TTree*)f.Get("dd");
  TFile o("/home/yassid/Data/C15d_contam/dd_runs37_133.root","RECREATE");
  TTree* c=t->CopyTree("run>=37&&run<=133&&run!=39&&run!=59&&(run<88||run>97)");
  c->Write(); printf("37-133: %lld of %lld\n",c->GetEntries(),t->GetEntries()); o.Close();
}
