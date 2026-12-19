#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TMath.h"
#include "TRandom3.h"
#include "Math/Factory.h"
#include "Math/Minimizer.h"
#include "Math/Functor.h"
#include <vector>
#include <memory>
// Is there a peak near 7.5 MeV? Binned Poisson likelihood 4.75-10.75 MeV (0.125), theta>20 (cut edge 11.7 MeV), KE 10-30, vz>0.
// null: flat bkg + gaussian (~6.2 group) + continuum from Sn=6.812: A(1-exp(-(E-Sn)/w))exp(-(E-Sn)/L), smeared 0.35. alt: + gaussian.
double Ex(double Eb,double th,double ke){const double U=931.49401,M1=12.026921*U,M2=1.007825*U,M3=3.016049*U,M4=10.013534*U;double E1=Eb+M1,p1=sqrt(E1*E1-M1*M1),E3=ke+M3,p3=sqrt(E3*E3-M3*M3),E4=E1+M2-E3;return sqrt(E4*E4-(p1*p1+p3*p3-2*p1*p3*cos(th*TMath::DegToRad())))-M4;}
const int NB=48;const double LO=4.75,W=.125;
double cont(double x,double w,double L){double s=0,n=0;for(int i=-6;i<=6;++i){double d=i*.175,g=exp(-.5*d*d/.1225),e=x+d-6.812;n+=g;if(e>0)s+=g*(1-exp(-e/w))*exp(-e/L);}return s/n;}
double G(double x,double m,double s){return W*exp(-.5*pow((x-m)/s,2))/(s*2.5066283);}
void model(const double*p,double*mu){for(int i=0;i<NB;++i){double x=LO+(i+.5)*W;mu[i]=p[0]+p[1]*G(x,p[2],p[3])+p[4]*cont(x,p[5],p[6])+p[7]*G(x,p[8],p[9])+1e-6;}}
struct R{double n;double p[10],e[10];};
R fit(const double*d,bool pk){R b;b.n=1e99;for(double w0:{.1,1.})for(double m0:{7.4,7.8}){if(!pk&&m0>7.5)continue;std::unique_ptr<ROOT::Math::Minimizer>m(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad"));m->SetErrorDef(.5);m->SetPrintLevel(-1);m->SetMaxFunctionCalls(10000);
 ROOT::Math::Functor f([&](const double*p){double mu[NB],s=0;model(p,mu);for(int i=0;i<NB;++i)s+=mu[i]-d[i]*log(mu[i]);return s;},10);m->SetFunction(f);
 m->SetLimitedVariable(0,"b",.5,.1,0,20);m->SetLimitedVariable(1,"N6",100,10,0,1000);m->SetLimitedVariable(2,"m6",6.2,.05,5.8,6.6);m->SetLimitedVariable(3,"s6",.35,.05,.2,.6);m->SetLimitedVariable(4,"A",4,1,0,200);m->SetLimitedVariable(5,"w",w0,.1,.02,5);m->SetLimitedVariable(6,"L",10,2,.3,200);
 if(pk){m->SetLimitedVariable(7,"N",30,5,0,500);m->SetLimitedVariable(8,"m",m0,.05,7.0,8.3);m->SetLimitedVariable(9,"s",.3,.05,.2,.6);}else{m->SetFixedVariable(7,"N",0);m->SetFixedVariable(8,"m",7.5);m->SetFixedVariable(9,"s",.3);}
 m->Minimize();if(m->MinValue()<b.n){b.n=m->MinValue();for(int i=0;i<10;++i){b.p[i]=m->X()[i];b.e[i]=m->Errors()[i];}}}return b;}
void fit75(){struct S{const char*f;int F;const char*n;double a,b;};TRandom3 r(3);for(S s:{S{"mprod.root",1,"HDB GENFIT",.65,-.041},S{"mprod.root",0,"HDB UKF",.37,-.02},S{"mtc.root",1,"TC GENFIT",.71,-.013},S{"mtc.root",0,"TC UKF",.38,-.019}}){
 TFile f(s.f);auto*t=(TTree*)f.Get("t");float b[6];const char*n[]={"fitter","ke","theta","c2n","ndf","vz"};for(int i=0;i<6;++i)t->SetBranchAddress(n[i],&b[i]);double d[NB]={0};
 for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i);if(b[0]!=s.F||!(b[4]>0)||b[3]>5||b[5]<0||b[1]<10||b[1]>30)continue;double th=b[2]-s.a-s.b*(b[1]-20);if(th<20||th>42)continue;int k=floor((Ex(155-9.1*(b[5]-500)/1000,th,b[1])-LO)/W);if(k>=0&&k<NB)d[k]++;}
 R n0=fit(d,0),n1=fit(d,1);double q=2*(n0.n-n1.n);int c=0,NT=400;double mu[NB],x[NB];model(n0.p,mu);for(int T=0;T<NT;++T){for(int i=0;i<NB;++i)x[i]=r.Poisson(mu[i]);if(2*(fit(x,0).n-fit(x,1).n)>=q)++c;}
 printf("%-10s q=%.1f  p(toys, position free 7.0-8.3)=%d/%d | peak N %.0f(%.0f) m %.2f(%.2f) s %.2f(%.2f) | m6 %.2f s6 %.2f N6 %.0f | null: w %.2f L %.1f\n",s.n,q,c,NT,n1.p[7],n1.e[7],n1.p[8],n1.e[8],n1.p[9],n1.e[9],n1.p[2],n1.p[3],n1.p[1],n0.p[5],n0.p[6]);fflush(stdout);}}
