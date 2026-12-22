// FIND vs no-FIND on the same runs, judged on Ex (never chi2). Ex with the user's saved explorer parameters
// (C15p/levels_15C/scripts/params_attpcroot.json via exlib.h): Ebeam 191.25, kc 3913/-1.5, ebz 11/500, KE 0.5-18,
// IC [1074,1201] npulse==1 (ATTPCROOT IC summary joined on evtid). chi2 cut is an argument.
#include "../../C15p/levels_15C/scripts/exlib.h"
struct Res { long n=0; double mu=0, fw=0, emu=0; };
std::map<long,std::pair<float,int>> loadIC(const char* run){
  std::map<long,std::pair<float,int>> m; TFile f(Form("/home/yassid/C15d_ic/%s_ic.root",run)); TTree* t=(TTree*)f.Get("ic");
  int e,np; float ic; t->SetBranchAddress("evtid",&e); t->SetBranchAddress("icmax",&ic); t->SetBranchAddress("npulse",&np);
  for(Long64_t i=0;i<t->GetEntries();i++){t->GetEntry(i); m[e]={ic,np};} return m; }
Res gsfit(TH1D* h){ Res r; TF1 g("g","gaus(0)+pol1(3)",-2.0,2.0); g.SetParameters(h->GetMaximum(),0,0.5,1,0); g.SetParLimits(2,0.08,3.0);
  h->Fit(&g,"RQ0NL"); r.mu=g.GetParameter(1); r.emu=g.GetParError(1); r.fw=2.355*fabs(g.GetParameter(2)); return r; }
void cmp_find(double chi2=0.2, TString runs="run_0050,run_0070,run_0100,run_0120", double vzLo=0, double vzHi=1100){
  Pars p; p.ebeam=191.25; p.chi2=chi2; p.keLo=0.5; p.keHi=18; p.vzLo=vzLo; p.vzHi=vzHi; p.icLo=1074; p.icHi=1201;
  p.kcDenom=3913; p.kcPivot=-1.5; p.kcOn=true; p.ebzSlope=11; p.ebzPivot=500; p.ebzOn=true;
  std::vector<std::pair<TString,TString>> V={{"noFIND","/home/yassid/Data/C15d_fit_mfi/"},
    {"FIND0.2","/home/yassid/Data/C15d_fit_mfi_findtest/c2_0.2/"},{"FIND1.0","/home/yassid/Data/C15d_fit_mfi_findtest/c2_1.0/"}};
  double sl[4]={40,55,70,85};
  TObjArray* ra=runs.Tokenize(",");
  TFile out(Form("cmp_find_chi%g.root",chi2),"RECREATE");
  printf("chi2/ndf < %g, vz [%g,%g], runs %s\n",chi2,vzLo,vzHi,runs.Data());
  printf("%-8s %7s %8s %7s %6s | FWHM th 40-55 55-70 70-85 | Ex 3-10 counts\n","version","N","g.s.mu","FWHM","N|gs|<1");
  for(auto& v: V){
    TH1D* h=new TH1D("h_"+v.first,v.first+";E_{x} [MeV]",280,-5,23); TH1D* hs[3];
    for(int k=0;k<3;k++) hs[k]=new TH1D(Form("h_%s_%d",v.first.Data(),k),"",280,-5,23);
    long n=0,ngs=0,nmid=0;
    for(int ir=0;ir<ra->GetEntries();ir++){ TString run=((TObjString*)ra->At(ir))->String();
      auto ic=loadIC(run); TFile f(v.second+run+"_kin_d.root"); TTree* t=(TTree*)f.Get("kin"); if(!t){printf("missing %s\n",run.Data());continue;}
      int ev; double ke,th,vz,c2; t->SetBranchAddress("event",&ev); t->SetBranchAddress("keXtr",&ke); t->SetBranchAddress("thetaXtr",&th);
      t->SetBranchAddress("vz",&vz); t->SetBranchAddress("chi2ndf",&c2);
      for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
        if(!(ke>0)||c2>p.chi2||ke<p.keLo||ke>p.keHi||vz<p.vzLo||vz>p.vzHi) continue;
        auto it=ic.find(ev); if(it==ic.end()) continue; if(it->second.first<p.icLo||it->second.first>p.icHi||it->second.second!=1) continue;
        double thf=fabs(th); if(thf>90) thf=180-thf; double thc=thCorr(p,thf,ke); double e=exOf(p,ebAt(p,vz,true),thc,ke);
        if(!std::isfinite(e)) continue; h->Fill(e); n++; if(fabs(e)<1) ngs++; if(e>3&&e<10) nmid++;
        for(int k=0;k<3;k++) if(thf>=sl[k]&&thf<sl[k+1]) hs[k]->Fill(e); } }
    Res r=gsfit(h); double f[3]; for(int k=0;k<3;k++) f[k]=hs[k]->GetEntries()>50?gsfit(hs[k]).fw:-1;
    printf("%-8s %7ld %+8.3f %7.3f %6ld | %5.2f %5.2f %5.2f | %ld\n",v.first.Data(),n,r.mu,r.fw,ngs,f[0],f[1],f[2],nmid);
    out.cd(); h->Write(); for(auto x:hs) x->Write(); }
}
