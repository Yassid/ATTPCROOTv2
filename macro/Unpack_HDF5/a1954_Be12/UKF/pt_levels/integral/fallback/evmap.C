// recover the original event number (= slim entry) of every gated/fitted triton by matching its hits; writes run,evid,ke,theta,vz
void evmap(int r,const char*out,TString D="/home/yassid/a1954_Be12_finder_test/tc/"){
 auto key=[](AtTrack&t){auto&h=t.GetHitArray(); if(h.empty())return TString(""); auto p=h.front()->GetPosition(),q=h.back()->GetPosition(); return TString(Form("%zu_%.3f_%.3f_%.3f_%.3f",h.size(),p.X(),p.Y(),p.Z(),q.Z()));};
 std::map<TString,int> M; TFile fs(D+Form("slim/run_%04d_slim.root",r)); auto*s=(TTree*)fs.Get("cbmsim"); TClonesArray*a=nullptr; s->SetBranchAddress("AtPatternEvent",&a);
 for(int i=0;i<s->GetEntries();++i){s->GetEntry(i); if(!a->GetEntries())continue; for(auto&t:((AtPatternEvent*)a->At(0))->GetTrackCand())M[key(t)]=i;}
 TFile fi(D+Form("fit/in/run_%04d_reco.root",r)),ff(D+Form("fit/run_%04d_genfit.root",r)); auto*ti=(TTree*)fi.Get("cbmsim");auto*tf=(TTree*)ff.Get("cbmsim"); TClonesArray*b=nullptr,*c=nullptr; ti->SetBranchAddress("AtPatternEvent",&b);tf->SetBranchAddress("AtTrackingEvent",&c);
 FILE*o=fopen(out,"a"); int n=0,miss=0; for(int i=0;i<ti->GetEntries();++i){ti->GetEntry(i);tf->GetEntry(i); if(!b->GetEntries()||!c->GetEntries())continue; int ev=-1; for(auto&t:((AtPatternEvent*)b->At(0))->GetTrackCand()){auto it=M.find(key(t)); if(it!=M.end())ev=it->second;} if(ev<0){++miss;continue;}
  for(auto&t:((AtTrackingEvent*)c->At(0))->GetFittedTracks()){if(!t)continue;auto&m=t->GetTrackMetadata(); if(m->GetNdf()<=0||m->GetChi2()/m->GetNdf()>5)continue; auto&k=t->GetKinematics(); fprintf(o,"%d,%d,%.3f,%.3f,%.1f\n",r,ev,k.kineticEnergy,k.theta*57.29578,t->GetVertex(0).Z());++n;}}
 fclose(o); printf("run %d slim %lld gated %lld fits %d unmatched events %d\n",r,s->GetEntries(),ti->GetEntries(),n,miss);}
