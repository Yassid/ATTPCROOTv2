void pidplot(TString dir="/home/yassid/spyral_be12/overnight/"){gStyle->SetOptStat(0);std::ifstream i(dir+"pid_all.txt");std::vector<double> D,B;double d,b,p,q;while(i>>d>>b>>p){D.push_back(d);B.push_back(b);}auto s=D;std::sort(s.begin(),s.end());double m=s[(int)(.97*s.size())];
 auto*c=new TCanvas("c","",1600,760);c->Divide(2,1);auto*h=new TH2D("h",Form("Spyral PID, %zu estimates, IC 500-800;#sqrt{dE/dx};B#rho (Tm)",D.size()),220,0,m,200,0,3);for(size_t k=0;k<D.size();++k)h->Fill(D[k],B[k]);
 auto*g=new TGraph;std::ifstream t(dir+"pid_tri.txt");while(t>>d>>b>>p>>q)g->AddPoint(d,b);
 auto*G=new TGraph; {std::ifstream j(dir+"gate_vertices.txt"); double x,y; while(j>>x>>y)G->AddPoint(x,y);}
 for(int k=1;k<=2;++k){c->cd(k);gPad->SetLeftMargin(.11);gPad->SetRightMargin(.12);gPad->SetBottomMargin(.12);gPad->SetLogz();h->Draw("colz");G->SetLineColor(kMagenta+1);G->SetLineWidth(2);G->Draw("L");if(k==2){g->SetMarkerStyle(24);g->SetMarkerSize(.5);g->SetMarkerColor(kRed);g->Draw("P");}}
 c->cd(2);auto*l=new TLegend(.40,.80,.87,.88);l->AddEntry(g,"tritons from GENFIT (integral gate)","p");l->AddEntry(G,"provisional Spyral gate","l");l->Draw();c->SaveAs(dir+"spyral_pid_all.png");}
