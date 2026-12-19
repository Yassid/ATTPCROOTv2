void plot(){gStyle->SetOptStat(0);gStyle->SetTitleFontSize(.055);
 auto*c=new TCanvas("c","",1500,1050);c->Divide(2,2);
 auto*ha=new TH1D("ha","12Be(p,t)10Be, all tritons;E_{x} (MeV);counts / 0.25 MeV",72,-2,16);auto*ht=new TH1D("ht","with a forward Z=2 track at the same vertex;E_{x} (MeV);counts / 0.5 MeV",36,-2,16);
 auto*hz=new TH1D("hz","vertex check;track start z #minus triton vertex z (mm);tracks / 20 mm",40,-400,400);auto*g=new TGraph,*g2=new TGraph;
 double e,b,s,z;int o,a;{std::ifstream f("p_all.txt");while(f>>e)ha->Fill(e);}{std::ifstream f("p_trk.txt");while(f>>e>>o>>b>>s>>z>>a){if(a&&o)ht->Fill(e);if(s>14&&s<22)hz->Fill(z);(a?g:g2)->AddPoint(b,s);}}
 printf("all %g tagged %g (th 10-42, KE 10-30) tracks sel %d other %d dz %g\n",ha->GetEntries(),ht->GetEntries(),g->GetN(),g2->GetN(),hz->GetEntries());
 for(int i=1;i<=4;++i){c->cd(i);gPad->SetLeftMargin(.12);gPad->SetBottomMargin(.12);gPad->SetRightMargin(.03);gPad->SetTicks();}
 for(auto*h:{ha,ht,hz}){h->SetLineWidth(2);h->SetLineColor(kBlue+1);h->GetXaxis()->SetTitleSize(.05);h->GetYaxis()->SetTitleSize(.05);}
 auto line=[](double x,double y,const char*t,int col,int st,double ty){auto*l=new TLine(x,0,x,y);l->SetLineColor(col);l->SetLineStyle(st);l->SetLineWidth(2);l->Draw();auto*q=new TLatex(x+.08,ty,t);q->SetTextSize(.036);q->SetTextColor(col);q->SetTextAngle(90);q->SetTextAlign(13);q->Draw();};
 c->cd(1);double m=ha->GetMaximum()*1.45;ha->SetMaximum(m);ha->Draw("hist");struct L{double x;const char*t;};for(L l:{L{0,"g.s."},L{3.368,"3.37"},L{5.96,"5.96"},L{7.542,"7.54"},L{9.56,"9.56"}})line(l.x,m*.98,l.t,kRed+1,2,m*.86);
 c->cd(2);m=ht->GetMaximum()*1.45;ht->SetMaximum(m);ht->SetFillColorAlpha(kBlue+1,.25);ht->Draw("hist");line(7.41,m*.98,"^{6}He+#alpha",kGreen+3,1,m*.74);line(9.206,m*.98,"^{6}He(2^{+})+#alpha",kGreen+3,2,m*.66);
 c->cd(3);auto*fr=gPad->DrawFrame(.7,0,1.9,50,"extra tracks: particle identification;B#rho (Tm);#sqrt{dE/dx} (arb.)");fr->GetXaxis()->SetTitleSize(.05);fr->GetYaxis()->SetTitleSize(.05);
 g->SetMarkerStyle(20);g->SetMarkerSize(.8);g->SetMarkerColor(kBlue+1);g2->SetMarkerStyle(24);g2->SetMarkerSize(.8);g2->SetMarkerColor(kGray+2);g2->Draw("P");g->Draw("P");
 auto*lg=new TLegend(.60,.66,.96,.88);lg->SetBorderSize(0);lg->AddEntry(g,"selected","p");lg->AddEntry(g2,"not selected","p");struct S{const char*n;int Z;double m;int c;};for(S q:{S{"#alpha",2,3727.4,kRed+1},S{"^{6}He",2,5605.5,kOrange+7},S{"^{9}Be",4,8392.7,kGreen+3}}){auto*f=new TF1(Form("f%d%d",q.Z,q.c),Form("%d*1.5*sqrt(pow(x*%d*299.792,2)+%g)/(x*%d*299.792)",q.Z,q.Z,q.m*q.m,q.Z),.7,1.9);f->SetLineColor(q.c);f->Draw("same");lg->AddEntry(f,Form("%s expected",q.n),"l");}lg->Draw();
 c->cd(4);hz->Draw("hist");c->SaveAs("alpha_coincidences.png");}
