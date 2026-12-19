void explot(){gStyle->SetOptStat(0);auto*c=new TCanvas("c","",1500,1050);c->Divide(2,2);int p=0;
 for(double tm:{15.,10.})for(TString n:{"hdb_genfit","tc_genfit"}){c->cd(++p);gPad->SetLeftMargin(.11);gPad->SetBottomMargin(.12);gPad->SetRightMargin(.03);gPad->SetTicks();
  auto*h=new TH1D(Form("h%d",p),Form("%s + GENFIT, corrected, #theta_{lab} > %g#circ;E_{x} (MeV);counts / 0.25 MeV",n.BeginsWith("hdb")?"HDBSCAN":"TC",tm),64,-2,14);
  std::ifstream f("csv/data_"+n+".csv");std::string s;std::getline(f,s);double x,t,k;while(std::getline(f,s)){sscanf(s.c_str(),"%lf,%lf,%lf",&x,&t,&k);if(t>tm&&t<42&&k>10&&k<30)h->Fill(x);}
  h->SetLineWidth(2);h->SetLineColor(p%2?kBlue+1:kGray+2);h->GetXaxis()->SetTitleSize(.05);h->GetYaxis()->SetTitleSize(.05);double m=h->GetMaximum()*1.4;h->SetMaximum(m);h->Draw("hist");
  struct L{double x;const char*t;};for(L l:{L{0,"g.s."},L{3.368,"3.37"},L{5.96,"5.96"},L{7.542,"7.54"},L{9.56,"9.56"}}){auto*q=new TLine(l.x,0,l.x,m);q->SetLineColor(kRed+1);q->SetLineStyle(2);q->Draw();auto*w=new TLatex(l.x+.1,m*.9,l.t);w->SetTextSize(.04);w->SetTextColor(kRed+1);w->Draw();}
  printf("%s th>%g N %g:",n.Data(),tm,h->GetEntries());for(int i=29;i<=52;++i)printf(" %g",h->GetBinContent(i));puts("  (5 to 11 MeV)");}
 c->SaveAs("ex_hdb_vs_tc.png");}
