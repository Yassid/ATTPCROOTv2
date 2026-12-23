// adopted (single ON) gated events: how many tracks did the single-OFF production give in the same entry? n=0 -> fallback would act
void lostev(int run){ TString r=Form("run_%04d",run); TFile g("/home/yassid/a1954_Be12_reco_int/in_links/"+r+"_slim.root"),s("/home/yassid/a1954_Be12_reco_s1/"+r+"_reco.root");
 TTree*a=(TTree*)g.Get("cbmsim"),*b=(TTree*)s.Get("cbmsim"); TClonesArray*p=nullptr,*q=nullptr; for(auto*t:{a,b}){t->SetBranchStatus("*",0);t->SetBranchStatus("AtPatternEvent*",1);} b->SetBranchAddress("AtPatternEvent",&q); a->SetBranchAddress("AtPatternEvent",&p);
 Long64_t N=b->GetEntries(); FILE*o=fopen(Form("out/ntrk_%d.txt",run),"w"); fprintf(o,"# %lld %lld\n",a->GetEntries(),N);
 for(Long64_t i=0;i<N;++i){b->GetEntry(i); if(!q->GetEntries())continue; auto*e=(AtPatternEvent*)q->At(0); if(e->GetTrackCand().size())continue; if(e->GetNoiseHits().size()<20)continue;
  a->GetEntry(i); int n=0,h=0; if(p->GetEntries()){auto*w=(AtPatternEvent*)p->At(0); n=w->GetTrackCand().size(); for(auto&t:w->GetTrackCand())h=std::max(h,(int)t.GetHitArray().size());}
  fprintf(o,"%lld %zu %d %d\n",i,e->GetNoiseHits().size(),n,h);} fclose(o);}
