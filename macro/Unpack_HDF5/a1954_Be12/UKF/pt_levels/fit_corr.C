// Unbinned fit of the explorer's correction knobs at FIXED Ebeam=155 (a1954 12Be(p,t)).
// theta' = theta - b*(KE'-20) - a ; KE' = KE+k ; Ebeam(vz)=155-s*(vz-500)/1000. Page: N=360/b, kethe=20-a/b.
// g.s. and 3.368 fixed at their energies (common sigma); the ~6 MeV group mean is FREE (the check); 7.371 fixed.
#include "TFile.h"
#include "TTree.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TString.h"
#include <vector>
#include <array>
#include <memory>
#include <algorithm>
#include "Math/Factory.h"
#include "Math/Minimizer.h"
#include "Math/Functor.h"
double SMAX=.5,VLO=0;
struct E{double ke,th,vz;int run;};
const double U=931.49401,M1=12.026921*U,M2=1.007825*U,M3=3.016049*U,M4=10.013534*U;
double Ex(double Eb,double th,double ke){ double E1=Eb+M1,p1=sqrt(E1*E1-M1*M1),E3=ke+M3,p3=sqrt(E3*E3-M3*M3),E4=E1+M2-E3; return sqrt(E4*E4-(p1*p1+p3*p3-2*p1*p3*cos(th*TMath::DegToRad())))-M4; }
double G(double x,double m,double s){return exp(-.5*pow((x-m)/s,2))/(s*2.5066283);}
// p: 0 a,1 b,2 k,3 slope, 4 sig,5 m6,6 s6, 7..11 raw weights (gs,337,six,737,bgHi) rel. to bgLo=1
double nll(const std::vector<E>&v,const double*p){ double w[6]={p[7]*p[7],p[8]*p[8],p[9]*p[9],p[10]*p[10],p[11]*p[11],1},S=0; for(double x:w)S+=x; double L=0;
 for(auto&e:v){ double k=e.ke+p[2],x=Ex(155-p[3]*(e.vz-500)/1000,e.th-p[1]*(k-20)-p[0],k); x=std::min(std::max(x,-7.99),10.99);
  double f=w[0]*G(x,0,p[4])+w[1]*G(x,3.368,p[4])+w[2]*G(x,p[5],p[6])+w[3]*G(x,7.371,p[4])+(x>4.8?w[4]/6.2:w[5]/12.8); L-=log(f/S+1e-12);} return L;}
struct F{double n;double p[12],e[12];};
F fit(const std::vector<E>&v,bool fa,bool fb,bool fk,double k0,double sl,const double*st=nullptr){ F best; best.n=1e99;
 for(double a0:{0.,.5,1.}){ std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad")); m->SetErrorDef(.5); m->SetPrintLevel(-1); m->SetMaxFunctionCalls(20000);
  ROOT::Math::Functor fn([&](const double*p){return nll(v,p);},12); m->SetFunction(fn);
  m->SetLimitedVariable(0,"a",fa?(st?st[0]:a0):0,.1,-3,3); m->SetLimitedVariable(1,"b",fb&&st?st[1]:0,.02,-.5,.5); m->SetLimitedVariable(2,"k",k0,.2,-6,6); m->SetFixedVariable(3,"s",sl);
  if(!fa)m->FixVariable(0); if(!fb)m->FixVariable(1); if(!fk)m->FixVariable(2);
  m->SetLimitedVariable(4,"sig",.3,.05,.12,SMAX); m->SetLimitedVariable(5,"m6",6,.1,5.2,6.8); m->SetLimitedVariable(6,"s6",.3,.05,.12,.6); for(int i=7;i<12;++i)m->SetLimitedVariable(i,Form("w%d",i),1,.1,0,20);
  m->Minimize(); if(m->MinValue()<best.n){best.n=m->MinValue(); for(int i=0;i<12;++i){best.p[i]=m->X()[i];best.e[i]=m->Errors()[i];}} if(st)break; } return best;}
void P(const char*l,const F&f,size_t n){ double b=f.p[1],a=f.p[0]; double w=1;for(int i=7;i<12;++i)w+=f.p[i]*f.p[i];
 printf("%-30s n%4zu -lnL %8.2f a %.2f(%.2f) b %+.3f(%.3f) k %+.2f(%.2f) s %.1f | sig %.2f(%.2f) m6 %.2f(%.2f) s6 %.2f | Ngs %.0f N337 %.0f | N %.0f kethe %.1f\n",l,n,f.n,a,f.e[0],b,f.e[1],f.p[2],f.e[2],f.p[3],f.p[4],f.e[4],f.p[5],f.e[5],f.p[6],n*f.p[7]*f.p[7]/w,n*f.p[8]*f.p[8]/w,fabs(b)>1e-6?360/b:0,fabs(b)>1e-6?20-a/b:0);}
std::vector<E> load(const char*f,int F,double klo=10,double khi=30,double tlo=25,double thi=43){ TFile x(f);auto*t=(TTree*)x.Get("t"); float b[8];const char*n[]={"run","fitter","ke","theta","c2n","ndf","vz"};for(int i=0;i<7;++i)t->SetBranchAddress(n[i],&b[i]); std::vector<E> v; for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); if(b[1]!=F||!(b[5]>0)||b[4]>5||b[2]<klo||b[2]>khi||b[3]<tlo||b[3]>thi||b[6]<VLO)continue; v.push_back({b[2],b[3],b[6],(int)b[0]});} return v;}
void fit_corr(){ for(double vl:{-1000.,0.,200.}){ VLO=vl; printf("\n######## vz > %g\n",vl); std::vector<E> S[4]={load("mprod.root",1),load("mprod.root",0),load("mtc.root",1),load("mtc.root",0)}; const char*N[]={"HDB GENFIT","HDB UKF","TC GENFIT","TC UKF"};
  for(int j=0;j<4;++j){auto&v=S[j]; P(Form("%s none",N[j]),fit(v,0,0,0,0,0),v.size()); P(Form("%s shift",N[j]),fit(v,1,0,0,0,0),v.size()); P(Form("%s shift+slope",N[j]),fit(v,1,1,0,0,0),v.size());}
  auto&v=S[0]; size_t n=v.size(); P("HDB GENFIT KE only",fit(v,0,0,1,0,0),n); P("HDB GENFIT shift+slope+KE",fit(v,1,1,1,0,0),n); for(double s:{-9.1,-4.5,4.5,9.1,14.})P(Form("beam loss %g",s),fit(v,1,1,0,0,s),n);
  std::vector<E> a,b,c,d; for(auto&e:v){(e.run<=180?a:b).push_back(e);(e.vz<450?c:d).push_back(e);} P("run<=180",fit(a,1,1,0,0,0),a.size());P("run>180",fit(b,1,1,0,0,0),b.size());P("vz<450",fit(c,1,1,0,0,0),c.size());P("vz>450",fit(d,1,1,0,0,0),d.size());
  for(double sm:{.35,.7}){SMAX=sm;P(Form("sigma cap %g",sm),fit(v,1,1,0,0,0),n);} SMAX=.5;
  F f0=fit(v,1,1,0,0,0); TRandom3 r(1); std::vector<double> A,B,M; for(int i=0;i<200;++i){std::vector<E> w;for(size_t j=0;j<n;++j)w.push_back(v[r.Integer(n)]);F f=fit(w,1,1,0,0,0,f0.p);A.push_back(f.p[0]);B.push_back(f.p[1]);M.push_back(f.p[5]);} for(auto*x:{&A,&B,&M}){std::sort(x->begin(),x->end());printf(" boot med %.3f [%.3f %.3f]\n",(*x)[100],(*x)[32],(*x)[168]);}
 }}
