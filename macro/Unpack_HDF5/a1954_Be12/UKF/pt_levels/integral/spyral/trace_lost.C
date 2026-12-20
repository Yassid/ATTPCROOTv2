// For each Spyral (p,t) track in cuts: what did the ATTPCROOT chain do with that event?
static TCutG *LoadCut(const char *path){ std::ifstream f(path); std::string s((std::istreambuf_iterator<char>(f)),{}); auto pos=s.find('[',s.find("vertices")); std::vector<double> v; std::string num; int depth=0;
 for(size_t i=pos;i<s.size();++i){char c=s[i]; if(c=='[')depth++; else if(c==']'){if(!num.empty()){v.push_back(atof(num.c_str()));num.clear();} if(--depth==0)break;} else if(c==','||isspace(c)){if(!num.empty()){v.push_back(atof(num.c_str()));num.clear();}} else num+=c;}
 auto*g=new TCutG("g",v.size()/2); for(size_t i=0;i<v.size()/2;++i)g->SetPoint(i,v[2*i],v[2*i+1]); return g;}
static int CountPulses(const std::vector<Double_t>&adc,double thr,int lo,int hi){int n=0;bool above=false;for(int b=lo;b<hi&&b<(int)adc.size();++b){bool a=adc[b]>thr; if(a&&!above)++n; above=a;}return n;}
void trace(){
 gSystem->Load("libAtTools.so"); gSystem->Load("libAtReconstruction.so");
 TString B="/home/yassid/a1954_Be12_reco_int/"; auto*cut=LoadCut((B+"triton_12Be_int.json").Data());
 std::set<std::pair<int,int>> fitted; {std::ifstream m("/home/yassid/spyral_be12/overnight/map.csv"); std::string l; while(std::getline(m,l)){int r,e; if(sscanf(l.c_str(),"%d,%d",&r,&e)==2)fitted.insert({r,e});}}
 AtTools::AtSpyralPID spy; spy.SetBField(2.85); spy.SetUseTraceIntegral(true); spy.SetMinPoints(30);
 AtTools::AtSpyralPID spy0; spy0.SetBField(2.85); spy0.SetUseTraceIntegral(true); spy0.SetMinPoints(1);
 std::ifstream in("/tmp/claude-1000/s/657620419175/scratchpad/lost/spyral_in_cuts.txt"); FILE*o=fopen("/tmp/claude-1000/s/657620419175/scratchpad/lost/trace.txt","w");
 int cr=-1; TFile*fF=nullptr,*fR=nullptr; TTree*tF=nullptr,*tR=nullptr; TClonesArray*ra=nullptr,*pe=nullptr;
 int r,e,icm; double ke,th,vz,br,sd,ica,pe_;
 while(in>>r>>e>>ke>>th>>vz>>br>>sd>>ica>>icm>>pe_){
  if(r!=cr){ cr=r; fF=TFile::Open(B+Form("in_links/run_%04d_FRIB.root",r)); tF=(TTree*)fF->Get("cbmsim"); tF->SetBranchAddress("AtRawEvent",&ra);
    fR=TFile::Open(B+Form("in_links/run_%04d_slim.root",r)); tR=(TTree*)fR->Get("cbmsim"); tR->SetBranchStatus("*",0); tR->SetBranchStatus("AtPatternEvent*",1); tR->SetBranchAddress("AtPatternEvent",&pe);}
  tF->GetEntry(e); double mx=-1; int np=-1; if(ra->GetEntries()){auto*raw=(AtRawEvent*)ra->At(0); if(!raw->GetGenTraces().empty()){auto&adc=raw->GetGenTraces()[0]->GetADC(); for(int b=1050;b<1250&&b<(int)adc.size();++b)mx=std::max(mx,(double)adc[b]); np=CountPulses(adc,200,800,1500);}}
  tR->GetEntry(e); int ntr=0; double best=1e9; int bn=-1,bv=0,bin=0; double bb=0,bs=0,bp=0;
  if(pe->GetEntries()){auto*p=(AtPatternEvent*)pe->At(0); for(auto&t:p->GetTrackCand()){++ntr; AtTrack&tr=const_cast<AtTrack&>(t); auto r0=spy0.Estimate(tr); if(!r0.valid)continue; double pol=180-r0.polar*TMath::RadToDeg(); double d=fabs(pol-pe_)/3+fabs(r0.brho/br-1)/0.15;
    if(d<best){best=d; bn=r0.nPoints; bb=r0.brho; bs=r0.sqrtdEdx; bp=pol; auto r1=spy.Estimate(tr); bv=r1.valid; bin=r1.valid&&cut->IsInside(r1.sqrtdEdx,r1.brho);}}}
  int fit=fitted.count({r,e});
  fprintf(o,"%d %d %.2f %.2f %.1f | IC %.0f pulses %d | ntrk %d best %.2f npts %d brho %.3f sqd %.2f pol %.1f valid30 %d ingate %d fitted %d\n",r,e,ke,th,vz,mx,np,ntr,best,bn,bb,bs,bp,bv,bin,fit);}
 fclose(o);}
