#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF/pp/ex_Be12.C"
void dmp(TString dir,TString out){
 const double u=931.49401,mB=12.026921*u,mp=1.007825*u,m3=1.007825*u,m4=12.026921*u;
 TFile fo(out,"RECREATE"); TNtuple nt("t","","run:entry:evid:tid:fitter:ke:theta:phi:ex:c2n:ndf:vz:nsm:ntr");
 long nd=0;
 for(int f=1;f<2;++f){ void*dp=gSystem->OpenDirectory(dir); const char*e; std::vector<TString> v; TString suf=f?"_genfit.root":"_ukf.root";
  while((e=gSystem->GetDirEntry(dp))){TString s(e); if(s.EndsWith(suf))v.push_back(s);}
  for(auto&fn:v){ if(gSystem->AccessPathName(dir+fn(0,8)+".ok"))continue; float run=TString(fn(4,4)).Atof(); auto*fu=TFile::Open(dir+fn); auto*t=(TTree*)fu->Get("cbmsim"); TClonesArray*te=nullptr; t->SetBranchAddress("AtTrackingEvent",&te);
   for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); if(!te->GetEntries())continue; auto*ev=(AtTrackingEvent*)te->At(0); if(!ev)continue; int ntr=ev->GetFittedTracks().size();
    for(auto&ft:ev->GetFittedTracks()){ if(!ft)continue; auto&k=ft->GetKinematics(); auto&md=ft->GetTrackMetadata(); double ndf=md->GetNdf(),ke=k.kineticEnergy,ex=-999; if(ke>0&&ke<1000)ex=std::get<0>(kine_2b(mB,mp,m3,m4,155.,k.theta,ke));
     nt.Fill(run,i,ev->GetEventID(),ft->GetTrackID(),f,ke,k.theta*57.29578,k.phi*57.29578,ex,ndf>0?md->GetChi2()/ndf:1e9,ndf,ft->GetVertex(0).Z(),ft->GetSmoothedPositions().size(),ntr);}}
   fu->Close();}}
 fo.cd(); nt.Write(); printf("%lld\n",nt.GetEntries());}
