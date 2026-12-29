// per run: valid / invalid tracks by nPoints bins, from the ungated PID cache. -> pidcount.txt
void pidcount(){
  FILE*o=fopen("pidcount.txt","w"); fprintf(o,"# run nevents_with_tracks valid inv_np<30 inv_np30-60 inv_np>=60 valid_np<60 valid_np60-120 valid_np>=120\n");
  for(int r=13;r<=133;r++){ TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); if(f.IsZombie()) continue; auto t=(TTree*)f.Get("pid"); if(!t) continue;
    Int_t v,np,ev; t->SetBranchAddress("valid",&v); t->SetBranchAddress("nPoints",&np); t->SetBranchAddress("event",&ev);
    long c[8]={0}; std::set<int> E; for(Long64_t i=0;i<t->GetEntries();++i){ t->GetEntry(i); E.insert(ev);
      if(v){ c[1]++; if(np<60)c[5]++; else if(np<120)c[6]++; else c[7]++; } else { if(np<30)c[2]++; else if(np<60)c[3]++; else c[4]++; } }
    fprintf(o,"%d %zu %ld %ld %ld %ld %ld %ld %ld\n",r,E.size(),c[1],c[2],c[3],c[4],c[5],c[6],c[7]); }
  fclose(o); printf("DONE\n"); }
