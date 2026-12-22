// step 2a: ATTPCROOT IC summary (evtid icmax npulse) per run -> ic_txt/run_XXXX.txt, for the python join with the trigger word
void dump_ic(TString runlist="../runs_a2091_d2.txt"){
  std::ifstream in(runlist.Data()); std::string r;
  while(in>>r){ if(r[0]=='#') continue; TString fn=Form("/home/yassid/C15d_ic/%s_ic.root",r.c_str());
    if(gSystem->AccessPathName(fn)) {printf("%s: no IC summary\n",r.c_str()); continue;}
    TFile f(fn); TTree* t=(TTree*)f.Get("ic"); int e,np; float ic; t->SetBranchAddress("evtid",&e); t->SetBranchAddress("icmax",&ic); t->SetBranchAddress("npulse",&np);
    FILE* o=fopen(Form("ic_txt/%s.txt",r.c_str()),"w"); for(Long64_t i=0;i<t->GetEntries();i++){t->GetEntry(i); fprintf(o,"%d %.1f %d\n",e,ic,np);} fclose(o); }
}
