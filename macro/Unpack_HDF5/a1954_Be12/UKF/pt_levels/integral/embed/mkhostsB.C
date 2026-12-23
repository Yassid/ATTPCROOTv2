// hosts from Spyral-tagged tritons: hits matched to the Spyral cluster are moved to one extra (last) track = the triton to remove
#include "/home/yassid/spyral_be12/embed/util.h"
void mkhostsB(int run){ TFile f(Form("/home/yassid/a1954_Be12_reco_s1/run_%04d_reco.root",run)); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe);
 TFile fo(Form("hostsB/run_%d.root",run),"RECREATE"); auto*nt=t->CloneTree(0); FILE*o=fopen(Form("hostsB/run_%d.txt",run),"w"); std::ifstream in(Form("hostsB/sel_%d.txt",run)); int e,m,n=0,bad=0; double x,ke,th,z;
 while(in>>e>>x>>ke>>th>>z>>m){ std::vector<std::array<double,3>> C(m); for(auto&c:C)in>>c[0]>>c[1]>>c[2]; t->GetEntry(e); if(!pe->GetEntries()){++bad;continue;} auto*p=(AtPatternEvent*)pe->At(0); AtTrack T,O; std::vector<AtHit*> H; int k=0;
  auto put=[&](AtHit&h){auto q=h.GetPosition(); bool in=false; for(auto&c:C)if(hypot(q.X()-c[0],q.Y()-c[1])<1.5&&fabs(q.Z()-c[2])<8){in=true;break;} if(in)T.AddHit(h.Clone()); else {O.AddHit(h.Clone());++k;}};
  for(auto&tr:p->GetTrackCand())for(auto&h:tr.GetHitArray())put(*h); for(auto&h:p->GetNoiseHits())put(*h); for(auto&h:T.GetHitArray())H.push_back(h.get()); int nT=H.size(); if(nT<20){++bad;continue;} double ph=Phi(H);
  std::vector<AtTrack> v; v.push_back(std::move(O)); v.push_back(std::move(T)); AtPatternEvent ne; ne.SetTrackCand(std::move(v)); pe->Delete(); new((*pe)[0])AtPatternEvent(ne); nt->Fill(); fprintf(o,"%d %d %d %.3f %.2f %.2f %.1f %.1f %d %d %d\n",n++,run,e,x,ke,th,z,ph,1,nT,k);}
 fclose(o); fo.cd(); nt->Write(); fo.Close(); printf("HOSTSB run %d kept %d bad %d\n",run,n,bad);}
