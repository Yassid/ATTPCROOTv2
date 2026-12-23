// simulated triton (truth hits only) into a real 12Be(p,t) event whose own triton was removed; finder = new baseline (single off + fallback).
// host: same class (Ex below/above 6.81 MeV as the template), |dz| and |dphi| to the simulated triton small. set 0: no host (triton alone).
#include "/home/yassid/spyral_be12/embed/util.h"
struct Host{double ex,z,phi; int run,ev; std::vector<std::unique_ptr<AtHit>> h;};
void embed(const char*reco,const char*chunk,const char*out,double exT,int mode=1,int seed=1,const char*hd="hosts",bool oldFinder=false){
 const bool all=TString(hd).Contains("hostsB"); // Spyral hosts: the triton hits Spyral dropped sit in our tracks too, remove all within 10 mm
 std::vector<Host> A; if(mode) for(int run=142;run<225;++run){ std::ifstream in(Form("/home/yassid/spyral_be12/embed/%s/run_%d.txt",hd,run)); if(!in)continue; TFile f(Form("/home/yassid/spyral_be12/embed/%s/run_%d.root",hd,run)); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchAddress("AtPatternEvent",&pe);
   int n,r,e,b,nt,no; double x,ke,th,z,ph; while(in>>n>>r>>e>>x>>ke>>th>>z>>ph>>b>>nt>>no){ if((exT<6.81)!=(x<6.81)||x>14||x<-2)continue; t->GetEntry(n); auto*p=(AtPatternEvent*)pe->At(0); Host H; H.ex=x;H.z=z;H.phi=ph;H.run=r;H.ev=e;
     auto&T=p->GetTrackCand()[b].GetHitArray(); int k=0; for(auto&tr:p->GetTrackCand()){if(k++!=b)for(auto&h:tr.GetHitArray()){bool near=false; if(all)for(auto&q:T)if((h->GetPosition()-q->GetPosition()).R()<10){near=true;break;} if(!near)H.h.push_back(h->Clone());}}
     for(auto&h:p->GetNoiseHits()){bool near=false; for(auto&q:T)if((h->GetPosition()-q->GetPosition()).R()<10){near=true;break;} if(!near)H.h.push_back(h->Clone());} // residual triton hits
     A.push_back(std::move(H));}}
 printf("hosts %zu\n",A.size());
 AtPATTERN::AtTrackFinderHDBSCAN F; F.SetMinClusterSize(20); F.SetMinSamples(8); F.SetClusterSelectionEpsilon(10.0); F.SetJoinMethod("mover"); F.SetMinClusterSizeJoin(15); F.SetCircleOverlapRatio(0.25); F.SetMotionGapTol(40); F.SetMotionAngleTol(35); F.SetAllowSingleCluster(oldFinder); F.SetSingleClusterFallback(!oldFinder);
 TFile fc(chunk); auto*tc=(TTree*)fc.Get("cbmsim"); TClonesArray*mc=nullptr; tc->SetBranchStatus("*",0); tc->SetBranchStatus("MCTrack*",1); tc->SetBranchAddress("MCTrack",&mc);
 TFile*fi=TFile::Open(reco); auto*t=(TTree*)fi->Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchAddress("AtPatternEvent",&pe); TFile*fo=new TFile(out,"RECREATE","",1); auto*nt=t->CloneTree(0); FILE*o=fopen(Form("%s.txt",out),"w"); TRandom3 R(seed); long n=0,found=0,tot=0; double wmax=0;
 for(Long64_t i=0;i<t->GetEntries();++i){ t->GetEntry(i); tc->GetEntry(i); if(pe->GetEntries()){ auto*p=(AtPatternEvent*)pe->At(0); double z=-1; for(int k=0;k<mc->GetEntriesFast();++k){auto*m=(AtMCTrack*)mc->At(k); if(m->GetMotherId()==-1&&m->GetPdgCode()==1000010030)z=m->GetStartZ()*10;}
   std::vector<AtHit*> S; auto pick=[&](AtHit&h){auto&m=h.GetMCSimPointArray(); if(!m.empty()&&m[0].Z==1&&m[0].A==3)S.push_back(&h);}; for(auto&tr:p->GetTrackCand())for(auto&h:tr.GetHitArray())pick(*h); for(auto&h:p->GetNoiseHits())pick(*h);
   AtEvent in; std::vector<char> isT; for(auto*h:S){auto c=h->Clone();c->SetHitID(-1);in.AddHit(std::move(c));isT.push_back(1);} int nT=S.size(); const Host*B=nullptr;
   if(mode&&nT){ double ph=Phi(S),w=1; std::vector<int> C; for(;;w*=1.5){C.clear(); for(size_t k=0;k<A.size();++k)if(fabs(A[k].z-z)<40*w&&fabs(TVector2::Phi_mpi_pi((A[k].phi-ph)/57.29578))*57.29578<25*w)C.push_back(k); if(C.size()>=5||w>20)break;} wmax=std::max(wmax,w); B=&A[C[R.Integer(C.size())]]; for(auto&h:B->h){auto c=h->Clone();c->SetHitID(-1);in.AddHit(std::move(c));isT.push_back(0);}}
   std::vector<AtTrack> keep; double bc=0,bp=0; if(nT){auto q=F.FindTracks(in); for(auto&tr:q->GetTrackCand()){int a=0,N=tr.GetHitArray().size(); for(auto&h:tr.GetHitArray())a+=isT[h->GetHitID()]; if(N&&double(a)/nT>bc){bc=double(a)/nT;bp=double(a)/N;} if(N&&a>=.5*N)keep.push_back(tr);} ++n; bool ok=bc>=.6&&bp>=.6; found+=ok;}
   if(nT)fprintf(o,"%lld %.1f %d %d %.3f %.3f %d %d %.2f\n",i,z,nT,(int)in.GetNumHits()-nT,bc,bp,B?B->run:0,B?B->ev:0,B?B->ex:0.); p->SetTrackCand(std::move(keep));}
  nt->Fill();}
 fclose(o); fo->cd(); nt->Write(); TList bl; for(auto b:*nt->GetListOfBranches())bl.Add(new TObjString(b->GetName())); bl.Write("BranchList",TObject::kSingleKey); TList e; e.Write("TimeBasedBranchList",TObject::kSingleKey);
 if(auto*h=fi->Get("FileHeader")){fo->cd();h->Write("FileHeader");} if(auto*c=fi->Get("cbmout")){fo->cd();c->Write("cbmout",TObject::kSingleKey);} fo->Close(); printf("EMBED OK mode %d tritons %ld recovered %ld (%.1f %%) window max x%.1f\n",mode,n,found,100.*found/n,wmax);}
