#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF/pp/ex_Be12.C"
// every fitted triton, NO chi2 cut: ke theta ex chi2ndf ndf conv nsm vz fitter(0 ukf,1 genfit)
void dump_pt_chi2(TString dir="/home/yassid/a1954_Be12_fit_pt_600torr/", TString out="pt_chi2_all.root"){
  const double u=931.49401, mB=12.026921*u, mp=1.007825*u, m3=3.016049*u, m4=10.013534*u;
  TFile fo(out,"RECREATE"); TNtuple nt("t","","ke:theta:ex:c2n:ndf:conv:nsm:vz:fitter:run:thcm");
  long nIn[2]={0,0};
  for(int f=0;f<2;++f){ TString fit=f?"genfit":"ukf";
    void *dp=gSystem->OpenDirectory(dir); const char*e; std::vector<TString> files;
    while((e=gSystem->GetDirEntry(dp))){TString s(e); if(s.EndsWith("_"+fit+".root")) files.push_back(s);} gSystem->FreeDirectory(dp);
    for(auto &fn:files){ TString rs=fn(4,4); float runNo=rs.Atof();
      TFile *fu=TFile::Open(dir+fn); TTree*tu=(TTree*)fu->Get("cbmsim"); TClonesArray*te=nullptr; tu->SetBranchAddress("AtTrackingEvent",&te);
      for(Long64_t i=0;i<tu->GetEntries();++i){ tu->GetEntry(i); if(!te->GetEntries())continue; auto*ev=(AtTrackingEvent*)te->At(0); if(!ev)continue;
        for(auto &ft:ev->GetFittedTracks()){ if(!ft)continue; ++nIn[f];
          auto &k=ft->GetKinematics(); auto &md=ft->GetTrackMetadata();
          double ndf=md->GetNdf(), c2n=ndf>0?md->GetChi2()/ndf:1e9, ke=k.kineticEnergy, th=k.theta;
          double ex=NAN,tcm=NAN; if(ke>0&&ke<1000){auto r=kine_2b(mB,mp,m3,m4,155.,th,ke); ex=std::get<0>(r); tcm=std::get<1>(r);}
          nt.Fill(ke,th*TMath::RadToDeg(),ex,c2n,ndf,md->GetFitConverged(),ft->GetSmoothedPositions().size(),ft->GetVertex(0).Z(),f,runNo,tcm);}}
      fu->Close();}
  }
  printf("fitted-track entries: ukf %ld genfit %ld\n",nIn[0],nIn[1]); fo.cd(); nt.Write();}
