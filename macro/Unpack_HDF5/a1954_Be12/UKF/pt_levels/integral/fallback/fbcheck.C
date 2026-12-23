// framework SetSingleClusterFallback vs the emulated rule (OFF, ON if OFF finds no cluster): same hits in the same tracks?
#include <memory>
#include "AtTrackFinderHDBSCAN.h"
#include "AtEvent.h"
#include "AtPatternEvent.h"
#include "AtTrack.h"
#include "AtHit.h"
#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TSystem.h"
void fbcheck(const char*file,int nmax){
 std::unique_ptr<AtPATTERN::AtTrackFinderHDBSCAN> F[3]; for(int v=0;v<3;++v){auto p=std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>(); p->SetMinClusterSize(20); p->SetMinSamples(8); p->SetClusterSelectionEpsilon(10.0); p->SetJoinMethod("mover"); p->SetMinClusterSizeJoin(15); p->SetCircleOverlapRatio(0.25); p->SetMotionGapTol(40); p->SetMotionAngleTol(35); if(v)p->SetAllowSingleCluster(false); if(v==2)p->SetSingleClusterFallback(true); F[v]=std::move(p);}
 TFile f(file); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe); long n=0,nf=0,bad=0,trk=0;
 auto sig=[](AtPatternEvent&p){std::vector<std::vector<int>> s; for(auto&tr:p.GetTrackCand()){std::vector<int> h; for(auto&x:tr.GetHitArray())h.push_back(x->GetHitID()); s.push_back(h);} return s;};
 for(Long64_t i=0;i<t->GetEntries()&&n<nmax;++i){t->GetEntry(i); if(!pe->GetEntries())continue; auto*p=(AtPatternEvent*)pe->At(0); AtEvent in; auto add=[&](AtHit&h){auto c=h.Clone(); c->SetHitID(-1); in.AddHit(std::move(c));}; for(auto&tr:p->GetTrackCand())for(auto&h:tr.GetHitArray())add(*h); for(auto&h:p->GetNoiseHits())add(*h);
  auto a=F[1]->FindTracks(in); if(a->GetTrackCand().empty()){a=F[0]->FindTracks(in);++nf;} auto b=F[2]->FindTracks(in); auto x=sig(*a); bad+=x!=sig(*b); trk+=x.size(); ++n;}
 printf("FBCHECK %s events %ld tracks %ld fallback used %ld DIFFERENT %ld\n",gSystem->BaseName(file),n,trk,nf,bad);}
