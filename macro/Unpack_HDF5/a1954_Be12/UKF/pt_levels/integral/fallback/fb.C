// Fallback test (2026-12-23): re-run AtTrackFinderHDBSCAN on the finder-input hits (tracks+noise of a production AtPatternEvent)
// with single cluster ON and OFF; per track: AtSpyralPID (trace integral), v2 gate, truth. Any event-level fallback = choice ON/OFF offline.
// fb("reco.root","list or ''","tag",run,xScale)  -> out/<tag>.trk , out/<tag>.lab (hit labels, order of swap/dump.C, only with a list)
#include <fstream>
#include <memory>
#include <set>
#include "AtTrackFinderHDBSCAN.h"
#include "AtEvent.h"
#include "AtPatternEvent.h"
#include "AtTrack.h"
#include "AtHit.h"
#include "AtSpyralPID.h"
#include "TFile.h"
#include "TTree.h"
#include "TCutG.h"
#include "TClonesArray.h"
TCutG*Cut(const char*g){ std::ifstream in(g); std::string s((std::istreambuf_iterator<char>(in)),std::istreambuf_iterator<char>()); auto pos=s.find('[',s.find("vertices")); std::vector<double> n; const char*p=s.c_str()+pos,*end=s.c_str()+s.size(); int d=0;
 while(p<end){ if(*p=='[')d++; if(*p==']'){d--; if(d<=0)break;} char*q=nullptr; double v=strtod(p,&q); if(q!=p){n.push_back(v);p=q;} else ++p;}
 auto*c=new TCutG("tcut",n.size()/2); for(size_t i=0,k=0;i+1<n.size();i+=2,++k)c->SetPoint(k,n[i],n[i+1]); return c;}
void fb(const char*file,const char*list,const char*tag,int run,double xs=1.0,int step=1){
 auto*cut=Cut("/home/yassid/a1954_Be12_reco_int/triton_12Be_int_v2.json"); AtTools::AtSpyralPID spy; spy.SetBField(2.85); spy.SetUseTraceIntegral(true); spy.SetMinPoints(30);
 std::unique_ptr<AtPATTERN::AtTrackFinderHDBSCAN> F[2]; for(int v=0;v<2;++v){auto p=std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>(); p->SetMinClusterSize(20); p->SetMinSamples(8); p->SetClusterSelectionEpsilon(10.0); p->SetJoinMethod("mover"); p->SetMinClusterSizeJoin(15); p->SetCircleOverlapRatio(0.25); p->SetMotionGapTol(40); p->SetMotionAngleTol(35); p->SetAllowSingleCluster(v==0); F[v]=std::move(p);}
 TFile f(file); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe);
 std::set<int> E; bool L=strlen(list)>0; if(L){std::ifstream in(list); std::string l; while(std::getline(in,l)){int r,e; std::istringstream s(l); s>>r>>e; if(r==run)E.insert(e);}} else for(int i=0;i<t->GetEntries();i+=step)E.insert(i);
 FILE*o=fopen(Form("out/%s.trk",tag),"w"),*lb=L?fopen(Form("out/%s.lab",tag),"w"):nullptr;
 // rows: run event variant(P=2 production,0 ON,1 OFF) track nhits valid sqrtdedx brho polar ingate nTritonHits nLab eventHits eventTritonHits
 for(int ev:E){ t->GetEntry(ev); if(!pe->GetEntries())continue; auto*p=(AtPatternEvent*)pe->At(0); AtEvent in; std::vector<int> isT;
  auto truth=[](AtHit&h){auto&m=h.GetMCSimPointArray(); return m.empty()?-1:(m[0].Z==1&&m[0].A==3)?1:0;};
  int evT=0; auto add=[&](AtHit&h){auto c=h.Clone(); c->SetHitID(-1); in.AddHit(std::move(c)); evT+=truth(h)==1;};
  for(auto&tr:p->GetTrackCand())for(auto&h:tr.GetHitArray())add(*h); for(auto&h:p->GetNoiseHits())add(*h);
  int N=in.GetNumHits(); std::vector<std::vector<int>> lab(2,std::vector<int>(N,-1));
  auto row=[&](AtTrack&tr,int v,int id){int nt=0,nl=0; for(auto&h:tr.GetHitArray()){int q=truth(*h); nl+=q>=0; nt+=q==1;} auto r=spy.Estimate(tr); fprintf(o,"%d %d %d %d %zu %d %.4g %.4g %.3f %d %d %d %d %d\n",run,ev,v,id,tr.GetHitArray().size(),r.valid,r.sqrtdEdx,r.brho,r.polar*57.29578,r.valid&&cut->IsInside(xs*r.sqrtdEdx,r.brho),nt,nl,N,evT);};
  int id=0; for(auto&tr:p->GetTrackCand())row(tr,2,id++);
  if(!id)fprintf(o,"%d %d 2 -1 0 0 0 0 0 0 0 0 %d %d\n",run,ev,N,evT);
  for(int v=0;v<2;++v){auto q=F[v]->FindTracks(in); id=0; for(auto&tr:q->GetTrackCand()){for(auto&h:tr.GetHitArray())lab[v][h->GetHitID()]=id; row(tr,v,id++);} if(!id)fprintf(o,"%d %d %d -1 0 0 0 0 0 0 0 0 %d %d\n",run,ev,v,N,evT);}
  if(lb)for(int k=0;k<N;++k)fprintf(lb,"%d %d %d %d\n",run,ev,lab[0][k],lab[1][k]);}
 fclose(o); if(lb)fclose(lb);}
