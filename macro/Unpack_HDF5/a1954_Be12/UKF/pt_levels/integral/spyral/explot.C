void explot(TString d="/home/yassid/spyral_be12/overnight/"){gStyle->SetOptStat(0); auto*a=new TH1D("a","12Be(p,t), KE 10-30, #theta_{lab} 10-42, vz cut;E_{x}(^{10}Be) [MeV];counts / 0.25 MeV",64,-2,14); auto*b=(TH1D*)a->Clone("b"); double x;
 {std::ifstream f(d+"ex_spyral.txt"); while(f>>x)a->Fill(x);} {std::ifstream f(d+"ex_genfit.txt"); while(f>>x)b->Fill(x);}
 auto*c=new TCanvas("c","",1100,650); a->SetLineColor(kRed+1); a->SetLineWidth(2); b->SetLineColor(kBlue+1); b->SetLineWidth(2); a->SetMaximum(1.25*std::max(a->GetMaximum(),b->GetMaximum())); a->Draw("hist"); b->Draw("hist same");
 auto*l=new TLegend(.55,.75,.88,.88); l->AddEntry(a,Form("Spyral InterpSolver (%.0f)",a->GetEntries()),"l"); l->AddEntry(b,Form("GENFIT integral gate (%.0f)",b->GetEntries()),"l"); l->Draw();
 for(double e:{0.,3.368,5.96,7.542,9.56}){auto*t=new TLine(e,0,e,a->GetMaximum()*.95); t->SetLineStyle(2); t->SetLineColor(kGray+1); t->Draw();} c->SaveAs(d+"spyral_vs_genfit_ex.png");}
