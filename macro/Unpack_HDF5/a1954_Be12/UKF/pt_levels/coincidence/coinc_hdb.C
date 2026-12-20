// for every fitted triton (GENFIT, chi2/ndf<5): all OTHER tracks of the same event, with PID. Event = slim entry (hit matching).
#include "/home/yassid/a1954_Be12_finder_test/hi2.C"
void coinc_hdb(int r,TString D="/home/yassid/a1954_Be12_finder_test/tc/",TString out="csv/"){
 if(gSystem->AccessPathName(D+Form("fit/run_%04d_genfit.root",r)))return;
 auto key=[](const AtTrack&tt){auto&t=const_cast<AtTrack&>(tt);auto&h=t.GetHitArray();if(h.empty())return TString("");auto p=h.front()->GetPosition(),q=h.back()->GetPosition();return TString(Form("%zu_%.3f_%.3f_%.3f_%.3f",h.size(),p.X(),p.Y(),p.Z(),q.Z()));};
 TFile fi(D+Form("fit/in/run_%04d_reco.root",r)),ff(D+Form("fit/run_%04d_genfit.root",r));auto*ti=(TTree*)fi.Get("cbmsim");auto*tf=(TTree*)ff.Get("cbmsim");TClonesArray*b=nullptr,*c=nullptr;ti->SetBranchAddress("AtPatternEvent",&b);tf->SetBranchAddress("AtTrackingEvent",&c);
 struct T{double ex,th,ke,vz,phi;};std::map<TString,T> want;
 for(int i=0;i<ti->GetEntries();++i){ti->GetEntry(i);tf->GetEntry(i);if(!b->GetEntries()||!c->GetEntries())continue;auto&cand=((AtPatternEvent*)b->At(0))->GetTrackCand();
  for(auto&t:((AtTrackingEvent*)c->At(0))->GetFittedTracks()){if(!t)continue;auto&m=t->GetTrackMetadata();if(m->GetNdf()<=0||m->GetChi2()/m->GetNdf()>5)continue;auto&k=t->GetKinematics();double ke=k.kineticEnergy,th=k.theta*57.29578-.65+.041*(ke-20),vz=t->GetVertex(0).Z();
   const AtTrack*s=nullptr;for(auto&q:cand)if(cand.size()==1||q.GetTrackID()==t->GetTrackID())s=&q;if(!s)continue;want[key(*s)]={Ex(155-9.1*(vz-500)/1000,th,ke),th,ke,vz,k.phi*57.29578};}}
 AtTools::AtSpyralPID spy;spy.SetBField(2.85);spy.SetMinPoints(15);
 TFile fs(D+Form("slim/run_%04d_slim.root",r));auto*s=(TTree*)fs.Get("cbmsim");TClonesArray*a=nullptr;s->SetBranchAddress("AtPatternEvent",&a);
 FILE*o=fopen(out+Form("run_%04d.csv",r),"w");int nt=0,nx=0;
 for(int i=0;i<s->GetEntries();++i){s->GetEntry(i);if(!a->GetEntries())continue;auto&v=((AtPatternEvent*)a->At(0))->GetTrackCand();
  for(size_t j=0;j<v.size();++j){auto it=want.find(key(v[j]));if(it==want.end())continue;++nt;auto&w=it->second;
   fprintf(o,"T,%d,%d,%.3f,%.2f,%.2f,%.1f,%.1f,%zu\n",r,i,w.ex,w.th,w.ke,w.vz,w.phi,v.size()-1);
   for(size_t l=0;l<v.size();++l){if(l==j)continue;auto&t=const_cast<AtTrack&>(v[l]);double q=0,rmin=1e9,rmax=0,zmin=1e9,zmax=-1e9,pb=0;for(auto&h:t.GetHitArray()){auto p=h->GetPosition();double R=std::hypot(p.X(),p.Y()),z=1000-p.Z();q+=h->GetCharge();rmin=std::min(rmin,R);if(R>rmax){rmax=R;pb=atan2(p.Y(),p.X())*57.29578;}zmin=std::min(zmin,z);zmax=std::max(zmax,z);}
    auto e=spy.Estimate(t);++nx;fprintf(o,"X,%d,%d,%zu,%.0f,%.1f,%.1f,%.1f,%.1f,%.1f,%d,%.2f,%.4f,%.2f\n",r,i,t.GetHitArray().size(),q,rmin,rmax,zmin,zmax,pb,(int)e.valid,e.sqrtdEdx,e.brho,180-e.polar*57.29578);}}}
 fclose(o);printf("run %d tritons %zu found %d extra tracks %d\n",r,want.size(),nt,nx);}
