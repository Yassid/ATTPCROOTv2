// pidloss_all: same as pidloss.C for every run 13-60.
// Is the early-run g.s. deficit a PID-gate loss? Uses the UNGATED pattern-level PID cache (run_XXXX_pid.root: brho,
// polar, sqrt dE/dx per track). Tracks are put on (d,d') kinematics with KE from Brho as a deuteron and the pattern polar
// angle (no fit), Ebeam 191.25 flat. For tracks in the g.s. region (|Ex|<1) at 70-88 deg and in the migrant band
// (Ex 4-10, 40-60 deg), count the fraction inside the deuteron gate (pid/deuteron_C15d.json), per run.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
#include "TGraph.h"
void pidloss_all(){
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
  std::vector<int> runs; for(int q=13;q<=133;q++) runs.push_back(q);
  printf("run  | g.s. 70-88: N  in-gate | migrant 40-60: N  in-gate | all valid N\n");
  for(int r:runs){
    TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); if(f.IsZombie()) continue; TTree* t=(TTree*)f.Get("pid");
    int val; double br,pol,sq; t->SetBranchAddress("valid",&val);t->SetBranchAddress("brho",&br);
    t->SetBranchAddress("polar",&pol);t->SetBranchAddress("sqrtdEdx",&sq);
    long n[2]={0,0},g[2]={0,0},nv=0;
    for(Long64_t k=0;k<t->GetEntries();k++){ t->GetEntry(k); if(!val||br<=0) continue; nv++;
      double th=pol*180/M_PI; if(th>90) th=180-th; double pp=br*299.792458; double ke=std::sqrt(pp*pp+md*md)-md;
      double e=exOf(A,A.ebeam,th,ke); if(!std::isfinite(e)) continue;
      int c=-1; if(std::fabs(e)<1&&th>70&&th<88) c=0; else if(e>4&&e<10&&th>40&&th<60) c=1; if(c<0) continue;
      n[c]++; if(inside(sq,br)) g[c]++; }
    printf("%4d | %8ld  %.3f      | %8ld  %.3f        | %ld\n",r,n[0],n[0]?double(g[0])/n[0]:0,n[1],n[1]?double(g[1])/n[1]:0,nv);
  }
}
