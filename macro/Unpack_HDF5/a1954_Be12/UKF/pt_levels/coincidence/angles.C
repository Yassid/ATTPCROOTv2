// Spyral-style estimate (brho, theta, azimuth, vertex) of EVERY track in the events listed in ang/list_RUN.txt
#include "/home/yassid/a1954_Be12_finder_test/hi2.C"
void angles(int r){TFile fs(Form("/home/yassid/a1954_Be12_finder_test/tc/slim/run_%04d_slim.root",r));auto*s=(TTree*)fs.Get("cbmsim");TClonesArray*a=nullptr;s->SetBranchStatus("*",0);s->SetBranchStatus("AtPatternEvent*",1);s->SetBranchAddress("AtPatternEvent",&a);
 AtTools::AtSpyralPID spy;spy.SetBField(2.85);spy.SetMinPoints(15);std::ifstream l(Form("ang/list_%d.txt",r));FILE*o=fopen(Form("ang/run_%d.csv",r),"w");int i;
 while(l>>i){s->GetEntry(i);if(!a->GetEntries())continue;for(auto&t:((AtPatternEvent*)a->At(0))->GetTrackCand()){double q=0;for(auto&h:t.GetHitArray())q+=h->GetCharge();auto e=spy.Estimate(t);
  fprintf(o,"%d,%d,%zu,%.0f,%d,%.5f,%.4f,%.4f,%.2f,%.2f,%.2f\n",r,i,t.GetHitArray().size(),q,(int)e.valid,e.brho,180-e.polar*57.29578,e.azimuthal*57.29578,e.vertex.X(),e.vertex.Y(),1000-e.vertex.Z());}}fclose(o);}
