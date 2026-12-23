// pidloss2: are the in-gate tracks of the migrant band protons? (x = sqrtdEdx relative to the run's deuteron C/brho)
// Is the early-run g.s. deficit a PID-gate loss? Uses the UNGATED pattern-level PID cache (run_XXXX_pid.root: brho,
// polar, sqrt dE/dx per track). Tracks are put on (d,d') kinematics with KE from Brho as a deuteron and the pattern polar
// angle (no fit), Ebeam 191.25 flat. For tracks in the g.s. region (|Ex|<1) at 70-88 deg and in the migrant band
// (Ex 4-10, 40-60 deg), count the fraction inside the deuteron gate (pid/deuteron_C15d.json), per run.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
#include "TGraph.h"
void pidloss2(){
  // gate polygon
  std::ifstream js("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d/pid/deuteron_C15d.json");
  std::string s((std::istreambuf_iterator<char>(js)),{}); auto p0=s.find("\"vertices\""); std::string v=s.substr(p0);
  std::vector<double> X,Y; size_t i=v.find('[')+1; 
  while(true){ auto a=v.find('[',i); auto c=v.find(']',a); if(a==std::string::npos||c==std::string::npos) break;
    double x,y; if(sscanf(v.substr(a+1,c-a-1).c_str(),"%lf, %lf",&x,&y)==2){X.push_back(x);Y.push_back(y);} i=c+1; if(v[c+1]==']') break; }
  auto inside=[&](double x,double y){ bool in=false; for(size_t k=0,j=X.size()-1;k<X.size();j=k++)
      if(((Y[k]>y)!=(Y[j]>y))&&(x<(X[j]-X[k])*(y-Y[k])/(Y[j]-Y[k])+X[k])) in=!in; return in; };
  printf("gate: %zu vertices\n",X.size());
  Pars A; A.ebeam=191.25; const double md=1875.613;
  int runs[]={14,15,17,18,23,26,30,50,70,104,118,131};
  printf("run | in-gate migrant-band tracks: N   x=sqrtdEdx/dmed(brho): frac x<0.7 (proton-like)  | in-gate g.s.: frac x<0.7\n");
  for(int r:runs){
    TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); if(f.IsZombie()) continue; TTree* t=(TTree*)f.Get("pid");
    int val; double br,pol,sq; t->SetBranchAddress("valid",&val);t->SetBranchAddress("brho",&br);
    t->SetBranchAddress("polar",&pol);t->SetBranchAddress("sqrtdEdx",&sq);
    std::vector<std::pair<double,double>> ref; // (brho, sq) of g.s.-region tracks = deuterons
    struct T{double br,sq,th,e;}; std::vector<T> all;
    for(Long64_t k=0;k<t->GetEntries();k++){ t->GetEntry(k); if(!val||br<=0) continue;
      double th=pol*180/M_PI; if(th>90) th=180-th; double pp=br*299.792458; double ke=std::sqrt(pp*pp+md*md)-md;
      double e=exOf(A,A.ebeam,th,ke); if(!std::isfinite(e)) continue; all.push_back({br,sq,th,e});
      if(std::fabs(e)<1&&th>70&&th<88) ref.push_back({br,sq}); }
    // deuteron reference: sqrtdEdx ~ C/brho (dE/dx ~ 1/v^2 ~ 1/brho^2 at fixed mass) -> C = median(sq*brho)
    std::vector<double> cs; for(auto&q:ref) cs.push_back(q.second*q.first); std::nth_element(cs.begin(),cs.begin()+cs.size()/2,cs.end()); double C=cs[cs.size()/2];
    long nm=0,pm=0,ng=0,pg=0; TH1D hx(Form("hx%d",r),"",30,0,1.5);
    for(auto&q:all){ double x=q.sq/(C/q.br); bool ing=inside(q.sq,q.br);
      if(q.e>4&&q.e<10&&q.th>40&&q.th<60&&ing){ nm++; if(x<0.7) pm++; hx.Fill(x); }
      if(std::fabs(q.e)<1&&q.th>70&&q.th<88&&ing){ ng++; if(x<0.7) pg++; } }
    printf("%3d | %6ld  C=%.2f  proton-like %.3f | %.3f   x-hist:",r,nm,C,nm?double(pm)/nm:0,ng?double(pg)/ng:0);
    for(int b=4;b<=24;b+=2) printf(" %d",(int)(hx.GetBinContent(b)+hx.GetBinContent(b+1))); printf("\n");
  }
}
