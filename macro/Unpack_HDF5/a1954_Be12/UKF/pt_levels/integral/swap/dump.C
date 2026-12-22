// dump all ATTPCROOT hits (track label or -1 noise) of the listed events from the production slim files
void dump(const char*list,const char*out){
 std::ifstream in(list); std::map<int,std::set<int>> E; int r,e; std::string c; double a,b,z,x;
 std::string line; while(std::getline(in,line)){std::istringstream s(line); s>>r>>e; E[r].insert(e);}
 FILE*o=fopen(out,"w"); TClonesArray*pe=nullptr;
 for(auto&[run,evs]:E){ TFile f(Form("/home/yassid/a1954_Be12_reco_int/in_links/run_%04d_slim.root",run)); auto*t=(TTree*)f.Get("cbmsim"); t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe);
  for(int ev:evs){ t->GetEntry(ev); if(!pe->GetEntries())continue; auto*p=(AtPatternEvent*)pe->At(0); int id=0;
   for(auto&tr:p->GetTrackCand()){ for(auto&h:tr.GetHitArray()){auto q=h->GetPosition(); fprintf(o,"%d %d %d %.2f %.2f %.2f %.1f\n",run,ev,id,q.X(),q.Y(),q.Z(),h->GetCharge());} ++id;}
   for(auto&h:p->GetNoiseHits()){auto q=h->GetPosition(); fprintf(o,"%d %d -1 %.2f %.2f %.2f %.1f\n",run,ev,q.X(),q.Y(),q.Z(),h->GetCharge());}}
  f.Close();}
 fclose(o);}
