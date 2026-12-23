// fate of each Spyral tag in the new production: best track overlap with the Spyral triton, PID, gate
#include "/home/yassid/spyral_be12/embed/util.h"
void fate(int run){ auto*cut=Cut("/home/yassid/a1954_Be12_reco_int/triton_12Be_int_v2.json"); AtTools::AtSpyralPID spy; spy.SetBField(2.85); spy.SetUseTraceIntegral(true); spy.SetMinPoints(30);
 TFile f(Form("/home/yassid/a1954_Be12_reco_s1/run_%04d_reco.root",run)); auto*t=(TTree*)f.Get("cbmsim"); TClonesArray*pe=nullptr; t->SetBranchStatus("*",0); t->SetBranchStatus("AtPatternEvent*",1); t->SetBranchAddress("AtPatternEvent",&pe); std::ifstream in(Form("hostsB/sel_%d.txt",run)); if(!in)return; FILE*o=fopen(Form("out/fate_%d.txt",run),"w"); int e,m; double x,ke,th,z;
 while(in>>e>>x>>ke>>th>>z>>m){ std::vector<std::array<double,3>> C(m); for(auto&c:C)in>>c[0]>>c[1]>>c[2]; t->GetEntry(e); if(!pe->GetEntries())continue; auto*p=(AtPatternEvent*)pe->At(0); auto isT=[&](AtHit&h){auto q=h.GetPosition(); for(auto&c:C)if(hypot(q.X()-c[0],q.Y()-c[1])<1.5&&fabs(q.Z()-c[2])<8)return true; return false;};
  int nT=0,best=0,bn=0; AtTrack*B=nullptr; for(auto&tr:p->GetTrackCand()){int a=0; for(auto&h:tr.GetHitArray())a+=isT(*h); nT+=a; if(a>best){best=a;bn=tr.GetHitArray().size();B=&tr;}} for(auto&h:p->GetNoiseHits())nT+=isT(*h);
  double sq=0,br=0,po=0; int v=0,g=0; if(B){auto r=spy.Estimate(*B); v=r.valid; sq=r.sqrtdEdx;br=r.brho;po=180-r.polar*57.29578; g=v&&cut->IsInside(sq,br);}
  fprintf(o,"%d %d %.3f %.2f %.2f %.1f %d %d %d %d %d %d %.2f %.4f %.1f\n",run,e,x,ke,th,z,m,nT,best,bn,v,g,sq,br,po);} fclose(o);}
