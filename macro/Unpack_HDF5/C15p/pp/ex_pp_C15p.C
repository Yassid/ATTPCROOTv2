static double exOf(double Eb,double th,double ke){
  const double u=931.49401; double m1=15.0105993*u,m2=1.00782503*u,m3=m2,m4=m1;
  double E1=Eb+m1,p1=sqrt(E1*E1-m1*m1),E3=ke+m3,p3=sqrt(E3*E3-m3*m3),E4=E1+m2-E3;
  double px=p3*sin(th),pz=p3*cos(th),m4x2=E4*E4-(px*px+(p1-pz)*(p1-pz));
  return (m4x2>0)? sqrt(m4x2)-m4 : -999; }
void ex_pp(TString cache, TString png, double Eb=198, double icLo=979.508, double icHi=1278.8, TString dropRuns="151", bool puVeto=true){
  // dropRuns: comma list of runs to exclude. 151 by default: its IC is offset by -1399 events
  // (FRIB stream lost its FIRST 1399 events), so its beam gate is meaningless.
  std::set<int> drop; { auto*tok=dropRuns.Tokenize(","); for(auto*o:*tok) drop.insert(((TObjString*)o)->String().Atoi()); delete tok; }
  gStyle->SetOptStat(0);
  TFile*F=TFile::Open(cache); TTree*t=(TTree*)F->Get("dd");
  double ke,th,vz,c2; float ic; int np,run;
  t->SetBranchAddress("run",&run);
  // puVeto: drop tracks whose IC trace has a heavier ion OUTSIDE the counted window (the 1372
  // contaminant arriving after the trigger), flagged by pp/pileup_veto_C15p.C. Ignored if absent.
  int puv=0; const bool hasPU=t->GetBranch("puveto")!=nullptr; if(hasPU) t->SetBranchAddress("puveto",&puv);
  if(puVeto&&!hasPU) printf("NOTE: no puveto branch in %s -- pile-up veto NOT applied\n",cache.Data());
  t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);t->SetBranchAddress("vz",&vz);
  t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic);t->SetBranchAddress("npulse",&np);
  auto*h=new TH1D("h","15C(p,p') E_{x}, E_{beam} 198 MeV;E_{x} [MeV];counts / 50 keV",360,-3,15);
  auto*h2=new TH2D("h2",";#theta_{lab} [deg];E_{x} [MeV]",60,0,90,180,-3,15);
  long nAll=0,nIC=0,nVz=0,nDrop=0,nPU=0;
  const int NS=6; double edges[NS+1]={40,50,60,65,70,75,80}; TH1D* hs[NS];
  for(int k=0;k<NS;k++) hs[k]=new TH1D(Form("hs%d",k),"",160,-2,2);
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); nAll++;
    if(drop.count(run)){nDrop++; continue;}
    if(!(ic>icLo&&ic<icHi&&np==1)) continue; nIC++;
    if(puVeto&&hasPU&&puv!=0){nPU++; continue;}
    if(vz<0||vz>1000) continue; nVz++;
    double ex=exOf(Eb,th*TMath::DegToRad(),ke); if(ex<-900) continue;
    h->Fill(ex); h2->Fill(th,ex);
    for(int k=0;k<NS;k++) if(th>=edges[k]&&th<edges[k+1]) hs[k]->Fill(ex); }
  printf("dropped %ld (runs %s)\n",nDrop,dropRuns.Data());
  printf("tracks %ld  IC-gated %ld  pile-up vetoed %ld  +vz[0,1000] %ld\n",nAll,nIC,nPU,nVz);
  auto*fg=new TF1("fg","gaus(0)+pol1(3)",-0.8,0.8); fg->SetParameters(h->GetMaximum(),0.1,0.2,10,0);
  h->Fit(fg,"RQ0");
  printf("ELASTIC (all theta)  mean %+.3f  sigma %.3f  FWHM %.3f MeV  counts~%.0f\n",fg->GetParameter(1),fabs(fg->GetParameter(2)),2.3548*fabs(fg->GetParameter(2)),fg->GetParameter(0)*fabs(fg->GetParameter(2))*2.5066/0.05);
  for(int k=0;k<NS;k++){ auto*f=new TF1(Form("f%d",k),"gaus",-0.8,0.8); f->SetParameters(hs[k]->GetMaximum(),0,0.2);
    if(hs[k]->GetEntries()<100) continue; hs[k]->Fit(f,"RQ0");
    printf("  theta %2.0f-%2.0f  N %6.0f  mean %+.3f  FWHM %.3f\n",edges[k],edges[k+1],hs[k]->GetEntries(),f->GetParameter(1),2.3548*fabs(f->GetParameter(2))); }
  auto*c=new TCanvas("c","",1400,600); c->Divide(2,1); c->cd(1); gPad->SetLogy(); h->Draw("hist"); fg->SetLineColor(kRed); fg->Draw("same");
  double lv[]={0.740,4.55,5.05,6.10,6.80,7.50,8.40}; for(double x:lv){auto*l=new TLine(x,1,x,h->GetMaximum()); l->SetLineColor(kGray+1); l->SetLineStyle(2); l->Draw();}
  c->cd(2); gPad->SetLogz(); h2->Draw("colz"); c->SaveAs(png);
  TFile o(TString(png).ReplaceAll(".png",".root"),"RECREATE"); h->Write(); h2->Write();
}
