// lost events: ATTPCROOT hits coloured by cluster, production (top) vs AllowSingleCluster off (bottom); Spyral triton = black open circles
void disp(){ gStyle->SetOptStat(0); std::ifstream f("disp.txt"); int n,r,e,t,l1,l2; double x,y,z; std::map<int,std::vector<std::array<double,6>>> D; std::map<int,std::pair<int,int>> id;
 while(f>>n>>r>>e>>t>>x>>y>>z>>l1>>l2){D[n].push_back({(double)t,x,y,z,(double)l1,(double)l2}); id[n]={r,e};}
 int N=D.size(); auto*c=new TCanvas("c","",350*N,1400); c->Divide(N,4,0.002,0.002); int col[]={kRed+1,kBlue+1,kGreen+2,kMagenta+1,kOrange+1,kCyan+2,kViolet,kPink+5};
 for(int i=0;i<N;++i) for(int row=0;row<4;++row){ c->cd(1+i+row*N); bool zr=row%2; int which=row/2;
  auto*fr=gPad->DrawFrame(zr?0:-260,zr?0:-260,zr?1000:260,zr?260:260,Form("run %d ev %d: %s;%s;%s",id[i].first,id[i].second,which?"single cluster OFF":"production",zr?"z (mm)":"x (mm)",zr?"r (mm)":"y (mm)"));
  fr->GetXaxis()->SetTitleSize(.05); fr->GetYaxis()->SetTitleSize(.05);
  for(auto&p:D[i]){ if(p[0]!=0)continue; int lab=(int)(which?p[5]:p[4]); auto*m=new TMarker(zr?p[3]:p[1],zr?std::hypot(p[1],p[2]):p[2],20); m->SetMarkerSize(.45); m->SetMarkerColor(lab<0?kGray:col[lab%8]); m->Draw();}
  for(auto&p:D[i]){ if(p[0]!=1)continue; auto*m=new TMarker(zr?p[3]:p[1],zr?std::hypot(p[1],p[2]):p[2],24); m->SetMarkerSize(.6); m->Draw();}}
 c->SaveAs("lost_events_singlecluster.png");}
