// run-block copies of the dd ntuple (runs with a measured N_eff only; 22 32 35 39 59 88-97 excluded)
void blocks(){
  TFile f("../dd/plots_mfi/dd_kin_C15d.root"); TTree* t=(TTree*)f.Get("dd");
  const char* ex="run!=22&&run!=32&&run!=35&&run!=39&&run!=59&&(run<88||run>97)";
  int B[3][2]={{13,44},{49,87},{99,133}};
  for(auto& b: B){ TFile o(Form("/home/yassid/Data/C15d_contam/dd_runs%d_%d.root",b[0],b[1]),"RECREATE");
    TTree* c=t->CopyTree(Form("run>=%d&&run<=%d&&%s",b[0],b[1],ex)); c->Write(); printf("%d-%d: %lld\n",b[0],b[1],c->GetEntries()); o.Close(); }
}
