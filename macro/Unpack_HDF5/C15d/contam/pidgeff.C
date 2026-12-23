// Deuteron-gate efficiency vs Brho, measured on tracks with (d,d) g.s. kinematics (|Ex|<0.7, deuteron hypothesis, pattern
// angle 55-88, ungated PID cache): fraction inside pid/deuteron_C15d.json per Brho bin, for run groups.
// The g.s. sample is a nearly pure deuteron population when selected kinematically, so this is a data-driven gate
// efficiency (upper-bound purity caveat: other particles on the same kinematic line lower it).
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/exlib.h"
void pidgeff(){
  std::ifstream js("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15d/pid/deuteron_C15d.json");
  std::string s((std::istreambuf_iterator<char>(js)),{}); std::string v=s.substr(s.find("\"vertices\""));
  std::vector<double> X,Y; size_t i=v.find('[')+1;
  while(true){ auto a=v.find('[',i); auto c=v.find(']',a); if(a==std::string::npos||c==std::string::npos) break;
    double x,y; if(sscanf(v.substr(a+1,c-a-1).c_str(),"%lf, %lf",&x,&y)==2){X.push_back(x);Y.push_back(y);} i=c+1; if(v[c+1]==']') break; }
  auto inside=[&](double x,double y){ bool in=false; for(size_t k=0,j=X.size()-1;k<X.size();j=k++)
      if(((Y[k]>y)!=(Y[j]>y))&&(x<(X[j]-X[k])*(y-Y[k])/(Y[j]-Y[k])+X[k])) in=!in; return in; };
  Pars D; D.ebeam=191.25; const double md=1875.613;
  std::vector<std::pair<const char*,std::vector<int>>> G={{"13-30",{14,15,17,18,23,26,30}},{"49-87",{50,53,60,63,70,75,86}},{"99-133",{104,111,118,124,131}}};
  const double BB[]={0.15,0.18,0.21,0.24,0.27,0.30,0.35,0.40,0.50,0.60};
  printf("Brho bin       "); for(int b=0;b<9;b++) printf(" %4.2f-%4.2f",BB[b],BB[b+1]); printf("\n");
  for(auto& [nm,runs]:G){ long n[9]={0},g[9]={0};
    for(int r:runs){ TFile f(Form("/home/yassid/Data/C15d_reco_mfi/run_%04d_pid.root",r)); if(f.IsZombie()) continue; TTree* t=(TTree*)f.Get("pid");
      int val; double br,pol,sq; t->SetBranchAddress("valid",&val);t->SetBranchAddress("brho",&br);t->SetBranchAddress("polar",&pol);t->SetBranchAddress("sqrtdEdx",&sq);
      for(Long64_t k=0;k<t->GetEntries();k++){ t->GetEntry(k); if(!val||br<=0) continue;
        double th=pol*180/M_PI; if(th>90) th=180-th; if(th<55||th>88) continue; double pp=br*299.792458;
        double e=exOf(D,D.ebeam,th,std::sqrt(pp*pp+md*md)-md); if(!std::isfinite(e)||std::fabs(e)>0.7) continue;
        int b=-1; for(int q=0;q<9;q++) if(br>=BB[q]&&br<BB[q+1]) b=q; if(b<0) continue; n[b]++; if(inside(sq,br)) g[b]++; } }
    printf("%-6s eff      ",nm); for(int b=0;b<9;b++) printf("  %5.3f    ",n[b]?double(g[b])/n[b]:-1); printf("\n");
    printf("%-6s N        ",nm); for(int b=0;b<9;b++) printf("  %6ld   ",n[b]); printf("\n"); }
}
