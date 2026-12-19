// theta and Ex spectra of slow-branch tritons, data vs simulated 10Be g.s. / 3.368
TH1D* H(TTree*t,const char*n,const char*v,TString c,int nb,double a,double b){ auto*h=new TH1D(n,"",nb,a,b); h->SetDirectory(gROOT); gROOT->cd(); t->Draw(Form("%s>>%s",v,n),c,"goff"); return h;}
void pr(const char*l,TH1D*h){ printf("%-26s",l); for(int i=1;i<=h->GetNbinsX();++i)printf(" %g",h->GetBinContent(i)); puts("");}
void lev(){ gStyle->SetOptStat(0); TString A="/home/yassid/a1954_Be12_pt_sim/ana/"; auto*c=new TCanvas("c","",1400,1000); c->Divide(2,2); int pad=0;
 for(TString fd:{"hdb","tc"}) for(int F:{1,0}){ TString ft=F?"genfit":"ukf"; printf("\n=== %s %s\n",fd.Data(),ft.Data());
  TFile*f=TFile::Open(fd=="tc"?"mtc.root":"mprod.root"); auto*t=(TTree*)f->Get("t"); TString d=Form("fitter==%d&&ndf>0&&c2n<5&&ke>10&&ke<30",F), s="fit>0&&c2<5&&ke>10&&ke<30";
  auto tag=[&](const char*x){return TString(Form("%s_%s_%s",x,fd.Data(),ft.Data()));};
  puts("theta 24..44 in 0.5 deg"); auto*hd=H(t,tag("d"),"theta",d,40,24,44); pr("data",hd);
  pr(" vz<350",H(t,tag("v1"),"theta",d+"&&vz<350",40,24,44)); pr(" vz>350",H(t,tag("v2"),"theta",d+"&&vz>350",40,24,44));
  pr(" run<=180",H(t,tag("r1"),"theta",d+"&&run<=180",40,24,44)); pr(" run>180",H(t,tag("r2"),"theta",d+"&&run>180",40,24,44));
  TH1D*hs[2]; int k=0; for(TString st:{"gs","ex3368"}){ auto*g=TFile::Open(A+st+"_"+fd+"_pid_"+ft+".root"); auto*u=(TTree*)g->Get("ev"); hs[k]=H(u,tag(st),"th",s,40,24,44); pr("sim "+st,hs[k]);
    auto*e=H(u,tag("e"+st),"ex",s+"&&th>25&&th<45",400,-20,20); double q[3],p[3]={.16,.5,.84}; e->GetQuantiles(3,q,p); printf("   sim Ex med %.2f [%.2f %.2f]\n",q[1],q[0],q[2]); k++; }
  puts("Ex -3..9 in 0.25, theta 25-42"); pr("data",H(t,tag("x"),"ex",d+"&&theta>25&&theta<42",48,-3,9)); pr(" theta 37.5-40",H(t,tag("x1"),"ex",d+"&&theta>37.5&&theta<40",48,-3,9)); pr(" theta 32.5-35",H(t,tag("x2"),"ex",d+"&&theta>32.5&&theta<35",48,-3,9));
  c->cd(++pad); hd->SetTitle(fd+" "+ft+": KE 10-30 MeV;#theta_{lab} (deg);counts / 0.5 deg"); hd->SetLineColor(kBlack); hd->SetLineWidth(2); hd->Draw("hist"); int col[2]={kRed,kBlue}; double lo[2]={37,32}; for(k=0;k<2;++k){ double n=hd->Integral(hd->FindBin(lo[k]+.01),hd->FindBin(lo[k]+3.49)), m=hs[k]->Integral(hs[k]->FindBin(lo[k]+.01),hs[k]->FindBin(lo[k]+3.49)); hs[k]->Scale(m>0?n/m:1); hs[k]->SetLineColor(col[k]); hs[k]->Draw("hist same"); }
  double y=hd->GetMaximum(); int j=0; for(double x:{38.57,33.90,30.04}){ auto*l=new TLine(x,0,x,y); l->SetLineStyle(2); l->Draw(); }
 }
 c->SaveAs("levels_theta.png"); }
