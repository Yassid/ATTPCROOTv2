// Spyral Ex by sqrt(dE/dx) band relative to the Spyral triton ridge (band.py)
void bandplot(){gStyle->SetOptStat(0);const char*B[]={"0.00_0.75","0.75_0.85","0.85_0.92","0.92_1.10","1.10_1.25","1.25_9.00"};auto*c=new TCanvas("c","",1800,1000);c->Divide(3,2,.002,.002);
 for(int i=0;i<6;++i){c->cd(i+1);gPad->SetTicks();gPad->SetBottomMargin(.12);auto*h=new TH1F(Form("h%d",i),Form("Spyral, ridge ratio %s;E_{x} (MeV);counts / 0.25 MeV",B[i]),56,-2,12);std::ifstream f(Form("ex_%s.txt",B[i]));double x;while(f>>x)h->Fill(x);h->SetLineWidth(2);h->SetLineColor(kBlack);h->Draw("hist");
  for(double e:{0.,3.368,5.96,7.54,9.56}){auto*l=new TLine(e,0,e,h->GetMaximum()*1.05);l->SetLineColor(kRed);l->SetLineStyle(2);l->Draw();}}
 c->SaveAs("spyral_bands_ex.png");}
