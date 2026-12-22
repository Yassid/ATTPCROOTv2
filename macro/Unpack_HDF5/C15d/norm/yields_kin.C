// step 3 (direct from the per-run kin ntuples, any fit directory): per-run g.s. yield with the user's explorer transforms,
// adopted vz [300,900], IC [1074,1201] npulse 1 (ATTPCROOT IC summary joined on evtid), |Ex|<1, corrected theta_lab 70-85.
#include "../../C15p/levels_15C/scripts/exlib.h"
void yields_kin(TString dir="/home/yassid/Data/C15d_fit_mfi_find10/", TString tag="find10", double chi2=5, double thLo=70, double thHi=85){
  Pars p; p.ebeam=191.25; p.keLo=0.5; p.keHi=18; p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  FILE* o=fopen(Form("yields_gs_%s_chi%g.txt",tag.Data(),chi2),"w"); fprintf(o,"# %s chi2<%g run Ngs Nall\n",dir.Data(),chi2);
  void* d=gSystem->OpenDirectory(dir); const char* en; std::vector<TString> fs;
  while((en=gSystem->GetDirEntry(d))){ TString s(en); if(s.EndsWith("_kin_d.root")) fs.push_back(s);} std::sort(fs.begin(),fs.end());
  for(auto& fn: fs){ TString run=fn(0,8); int rn=TString(run(4,4)).Atoi();
    std::map<int,std::pair<float,int>> ic; { TFile fi(Form("/home/yassid/C15d_ic/%s_ic.root",run.Data())); TTree* ti=(TTree*)fi.Get("ic"); if(!ti) continue;
      int e,np; float v; ti->SetBranchAddress("evtid",&e); ti->SetBranchAddress("icmax",&v); ti->SetBranchAddress("npulse",&np);
      for(Long64_t i=0;i<ti->GetEntries();i++){ti->GetEntry(i); ic[e]={v,np};} }
    TFile f(dir+fn); TTree* t=(TTree*)f.Get("kin"); int ev; double ke,th,vz,c2;
    t->SetBranchAddress("event",&ev); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th); t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
    long ng=0,na=0;
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      if(!(ke>0)||c2>chi2||ke<p.keLo||ke>p.keHi||vz<300||vz>900) continue;
      auto it=ic.find(ev); if(it==ic.end()||it->second.first<1074||it->second.first>1201||it->second.second!=1) continue;
      double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); double e=exOf(p,ebAt(p,vz,true),thc,ke);
      if(!std::isfinite(e)) continue; na++; if(fabs(e)<1&&thc>=thLo&&thc<thHi) ng++; }
    fprintf(o,"%d %ld %ld\n",rn,ng,na); }
  fclose(o);
}
