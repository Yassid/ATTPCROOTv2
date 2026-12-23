// rewrite AtPatternEvent of a sim reco file: finder re-run on its own hits. mode 0: ON (closure), 1: OFF, 2: OFF, ON if OFF finds no cluster
#include <memory>
#include "AtTrackFinderHDBSCAN.h"
#include "AtEvent.h"
#include "AtPatternEvent.h"
#include "AtTrack.h"
#include "AtHit.h"
#include "TFile.h"
#include "TTree.h"
#include "TList.h"
#include "TObjString.h"
#include "TClonesArray.h"
void fbreco(const char*file,const char*out,int mode){
 std::unique_ptr<AtPATTERN::AtTrackFinderHDBSCAN> F[2]; for(int v=0;v<2;++v){auto p=std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>(); p->SetMinClusterSize(20); p->SetMinSamples(8); p->SetClusterSelectionEpsilon(10.0); p->SetJoinMethod("mover"); p->SetMinClusterSizeJoin(15); p->SetCircleOverlapRatio(0.25); p->SetMotionGapTol(40); p->SetMotionAngleTol(35); p->SetAllowSingleCluster(v==0); F[v]=std::move(p);}
 TFile*fi=TFile::Open(file); auto*t=(TTree*)fi->Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchAddress("AtPatternEvent",&pe); TFile*fo=new TFile(out,"RECREATE","",1); TTree*nt=t->CloneTree(0); long nf=0,n=0;
 for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); if(pe->GetEntries()){auto*p=(AtPatternEvent*)pe->At(0); AtEvent in; auto add=[&](AtHit&h){auto c=h.Clone(); c->SetHitID(-1); in.AddHit(std::move(c));};
   for(auto&tr:p->GetTrackCand())for(auto&h:tr.GetHitArray())add(*h); for(auto&h:p->GetNoiseHits())add(*h);
   auto q=F[mode?1:0]->FindTracks(in); if(mode==2&&q->GetTrackCand().empty()){q=F[0]->FindTracks(in); ++nf;} ++n; p->SetTrackCand(std::move(q->GetTrackCand()));}
  nt->Fill();}
 fo->cd(); nt->Write(); TList bl; for(auto b:*nt->GetListOfBranches())bl.Add(new TObjString(b->GetName())); bl.Write("BranchList",TObject::kSingleKey); TList e; e.Write("TimeBasedBranchList",TObject::kSingleKey);
 if(auto*h=fi->Get("FileHeader")){fo->cd();h->Write("FileHeader");} if(auto*c=fi->Get("cbmout")){fo->cd();c->Write("cbmout",TObject::kSingleKey);} fo->Close(); printf("FBRECO OK mode %d events %ld fallback %ld\n",mode,n,nf);}
