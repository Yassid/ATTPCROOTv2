void disp3(){ gStyle->SetOptStat(0); gStyle->SetTitleFontSize(.06); std::ifstream f("disp3.txt"); int n,r,e,m,l; double x,y,z; std::map<int,std::array<std::vector<std::array<double,4>>,3>> D; std::map<int,std::pair<int,int>> id;
 while(f>>n>>r>>e>>m>>x>>y>>z>>l){D[n][m].push_back({x,y,z,(double)l}); id[n]={r,e};}
 int N=D.size(); int col[]={kBlue+1,kGreen+2,kOrange+1,kMagenta+1,kCyan+2,kViolet+1,kYellow+2}; const char*M[]={"previous (GENFIT finder)","new (single OFF + fallback)","Spyral"};
 for(int v=0;v<2;++v){ auto*c=new TCanvas(Form("c%d",v),"",430*N,1230); c->Divide(N,3,.001,.001);
  for(int i=0;i<N;++i)for(int k=0;k<3;++k){ c->cd(1+i+k*N); gPad->SetLeftMargin(.15); gPad->SetBottomMargin(.13); gPad->SetRightMargin(.04);
   auto*h=gPad->DrawFrame(v?0:-270,v?0:-270,v?1050:270,270,Form("run %d ev %d: %s;%s;%s",id[i].first,id[i].second,M[k],v?"z (mm)":"x (mm)",v?"r (mm)":"y (mm)")); for(auto*a:{h->GetXaxis(),h->GetYaxis()}){a->SetTitleSize(.055);a->SetLabelSize(.045);a->SetNdivisions(505);} h->GetYaxis()->SetTitleOffset(1.35);
   for(int pass:{0,1,2}){auto*g=new std::map<int,TGraph*>; for(auto&p:D[i][k]){int q=p[3]; if((q<0?0:q>0?1:2)!=pass)continue; auto*&G=(*g)[q]; if(!G)G=new TGraph; G->SetPoint(G->GetN(),v?p[2]:p[0],v?std::hypot(p[0],p[1]):p[1]);}
    for(auto&[q,G]:*g){G->SetMarkerStyle(20);G->SetMarkerSize(q<0?.35:.5);G->SetMarkerColor(q<0?kGray+1:q==0?kRed+1:col[(q-1)%7]);G->Draw("P");}}}
  c->SaveAs(v?"disp3_rz.png":"disp3_xy.png");}}
