// Tagged events -> two fit inputs: frag (Z=2 track, GeoRadius x2 so AtGenfitter's |q|=e seed is right) and trit (its triton). frag_list.txt: run entry nhit_frag q_frag
void frag_filter(TString slim="/home/yassid/a1954_Be12_finder_test/tc/slim/",TString ref="/home/yassid/a1954_Be12_finder_test/tc/reco/"){
 struct L{int r;Long64_t e;size_t n;double q;};std::vector<L> v;{std::ifstream f("frag_list.txt");L l;while(f>>l.r>>l.e>>l.n>>l.q)v.push_back(l);}
 TChain ch("cbmsim");std::map<int,Long64_t> off;for(auto&l:v)if(!off.count(l.r)){off[l.r]=ch.GetEntries();ch.Add(slim+Form("run_%04d_slim.root",l.r));}
 TClonesArray*a=nullptr;ch.SetBranchAddress("AtPatternEvent",&a);gSystem->mkdir("fit/in",1);
 for(TString k:{"frag","trit"}){TFile o("fit/in/"+k+"_reco.root","RECREATE");auto*t=ch.CloneTree(0);int n=0,miss=0;
  for(auto&l:v){ch.GetEntry(off[l.r]+l.e);auto*p=(AtPatternEvent*)a->At(0);std::vector<AtTrack> s;for(auto&c:p->GetTrackCand()){auto&tr=const_cast<AtTrack&>(c);double q=0;for(auto&h:tr.GetHitArray())q+=h->GetCharge();bool is=tr.GetHitArray().size()==l.n&&fabs(q-l.q)<1;if(is!=(k=="frag"))continue;s.push_back(tr);if(is)s.back().SetGeoRadius(2*tr.GetGeoRadius());}
   if(s.size()!=1)++miss;p->SetTrackCand(std::move(s));t->Fill();++n;}
  t->Write();TList bl;for(auto*b:*t->GetListOfBranches())bl.Add(new TObjString(b->GetName()));o.cd();bl.Write("BranchList",TObject::kSingleKey);TList e;e.Write("TimeBasedBranchList",TObject::kSingleKey);
  TFile r(ref+Form("run_%04d_reco.root",v[0].r));if(auto*h=r.Get("FileHeader")){o.cd();h->Write("FileHeader");}if(auto*c=r.Get("cbmout")){o.cd();c->Write("cbmout",TObject::kSingleKey);}
  printf("%s: %d events, %d without exactly one track\n",k.Data(),n,miss);o.cd();o.Write("",TObject::kOverwrite);}}
