// hosts = real 12Be(p,t) events of the new baseline (reco_s1). Writes hosts/run_R.root (AtPatternEvent) + hosts/run_R.txt:
// entry(in file) run ev Ex ke th z(sim frame = vz-116.1) phi tritonTrack tritonHits otherHits
#include "/home/yassid/spyral_be12/embed/util.h"
void mkhosts(int run){
 const double u=931.49401,M1=12.026921*u,M2=1.007825*u,M3=3.016049*u,M4=10.013534*u; auto Ex=[&](double Eb,double th,double ke){double E1=Eb+M1,p1=sqrt(E1*E1-M1*M1),E3=ke+M3,p3=sqrt(E3*E3-M3*M3),E4=E1+M2-E3; return sqrt(std::max(0.,E4*E4-(p1*p1+p3*p3-2*p1*p3*cos(th*TMath::DegToRad()))))-M4;};
 auto*cut=Cut("/home/yassid/a1954_Be12_reco_int/triton_12Be_int_v2.json"); AtTools::AtSpyralPID spy; spy.SetBField(2.85); spy.SetUseTraceIntegral(true); spy.SetMinPoints(30);
 TFile f(Form("/home/yassid/a1954_Be12_reco_s1/run_%04d_reco.root",run)); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe);
 TFile fo(Form("hosts/run_%d.root",run),"RECREATE"); auto*nt=t->CloneTree(0); FILE*o=fopen(Form("hosts/run_%d.txt",run),"w"); std::ifstream in(Form("/home/yassid/spyral_be12/fallback/maps/s1_%d.csv",run)); std::string l; int r,e,n=0,miss=0; double ke,th,vz;
 while(std::getline(in,l)){ if(sscanf(l.c_str(),"%d,%d,%lf,%lf,%lf",&r,&e,&ke,&th,&vz)!=5)continue; double tc=th-.65+.041*(ke-20); if(ke<8||ke>32||tc<8||tc>45||vz<90)continue;
  t->GetEntry(e); auto*p=(AtPatternEvent*)pe->At(0); int b=-1,k=0,nh=0; double bd=10; for(auto&tr:p->GetTrackCand()){auto q=spy.Estimate(tr); nh+=tr.GetHitArray().size(); if(q.valid&&cut->IsInside(q.sqrtdEdx,q.brho)){double d=fabs(180-q.polar*57.29578-th); if(d<bd){bd=d;b=k;}} ++k;} if(b<0){++miss;continue;}
  std::vector<AtHit*> H; for(auto&h:p->GetTrackCand()[b].GetHitArray())H.push_back(h.get()); nt->Fill(); fprintf(o,"%d %d %d %.3f %.2f %.2f %.1f %.1f %d %zu %zu\n",n++,run,e,Ex(155-9.1*(vz-616.1)/1000,tc,ke),ke,tc,vz-116.1,Phi(H),b,H.size(),nh-H.size()+p->GetNoiseHits().size());}
 fclose(o); fo.cd(); nt->Write(); fo.Close(); printf("HOSTS run %d kept %d no-track %d\n",run,n,miss);}
