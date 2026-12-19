// Ex-vs-theta ridge per config: medians in 5-deg bins (10-40), weighted line fit, per fitter.
// args: "label=file[:runlo-runhi]" comma-separated
double qv(std::vector<double> v,double q){ std::sort(v.begin(),v.end()); return v[(size_t)(q*(v.size()-1))]; }
void ridge_cmp(TString specs, double c2max=5, double thLo=10, double thHi=40){
 auto*a=specs.Tokenize(",");
 for(int F=0;F<2;++F){ printf("\n===== %s  (chi2/ndf < %g) =====\n",F?"GENFIT":"UKF",c2max);
  printf("%-8s %6s %6s |","cfg","Ntot","Ngood"); for(double t=thLo;t<thHi;t+=5) printf("  %2.0f-%-2.0f      ",t,t+5); printf("| slope MeV/deg   KE-ridge(med KE 15-30)\n");
  for(int i=0;i<a->GetEntries();++i){ TString s=((TObjString*)a->At(i))->GetString(); TString lab=s(0,s.Index("=")); TString rest=s(s.Index("=")+1,999);
   int rlo=0,rhi=99999; if(rest.Contains(":")){ TString rr=rest(rest.Index(":")+1,99); rest=rest(0,rest.Index(":")); sscanf(rr.Data(),"%d-%d",&rlo,&rhi);}
   TFile f(rest); auto*t=(TTree*)f.Get("t"); float ke,th,ex,c2,ndf,fi,run; t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);t->SetBranchAddress("ex",&ex);
   t->SetBranchAddress("c2n",&c2);t->SetBranchAddress("ndf",&ndf);t->SetBranchAddress("fitter",&fi);t->SetBranchAddress("run",&run);
   int NB=(int)((thHi-thLo)/5); std::vector<std::vector<double>> e(NB); std::vector<double> kk; long ntot=0,ng=0;
   for(Long64_t j=0;j<t->GetEntries();++j){ t->GetEntry(j); if(fi!=F||run<rlo||run>rhi)continue; ++ntot; if(!(ndf>0)||c2>c2max||std::isnan(ex))continue; ++ng;
     if(th>=15&&th<30) kk.push_back(ke); int b=(int)((th-thLo)/5); if(th>=thLo&&b>=0&&b<NB) e[b].push_back(ex);}
   TGraphErrors g; printf("%-8s %6ld %6ld |",lab.Data(),ntot,ng);
   for(int b=0;b<NB;++b){ if(e[b].size()<5){printf("    -         ");continue;} double md=qv(e[b],.5), w=(qv(e[b],.75)-qv(e[b],.25))/1.349, er=1.2533*w/sqrt(e[b].size());
     printf(" %6.2f(%4.2f)",md,er); int k=g.GetN(); g.SetPoint(k,thLo+5*b+2.5,md); g.SetPointError(k,0,er);}
   double sl=NAN,se=NAN; if(g.GetN()>=3){ auto r=g.Fit("pol1","QS0"); sl=r->Parameter(1); se=r->ParError(1);}
   printf(" | %6.3f +- %5.3f   %6.2f\n",sl,se,kk.empty()?NAN:qv(kk,.5)); }
 }}
