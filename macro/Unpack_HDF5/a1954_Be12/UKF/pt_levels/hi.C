// the ~7.5 MeV structure: does it survive opening the theta and KE cuts? Corrected Ex (page knobs), vz>0
double Ex(double Eb,double th,double ke){const double U=931.49401,M1=12.026921*U,M2=1.007825*U,M3=3.016049*U,M4=10.013534*U;double E1=Eb+M1,p1=sqrt(E1*E1-M1*M1),E3=ke+M3,p3=sqrt(E3*E3-M3*M3),E4=E1+M2-E3;return sqrt(E4*E4-(p1*p1+p3*p3-2*p1*p3*cos(th*TMath::DegToRad())))-M4;}
void hi(){ 
 printf("Ex limit at theta_min: "); for(double th:{15.,18.,20.,22.,24.5,26.}){double m=-99;for(double k=10;k<=30;k+=.1)m=std::max(m,Ex(155,th,k));printf(" %g:%.1f",th,m);} puts("");
 struct S{const char*f;int F;const char*n;double a,b;}; for(S s:{S{"mprod.root",1,"HDB GENFIT",.65,-.041},S{"mprod.root",0,"HDB UKF",.37,-.02},S{"mtc.root",1,"TC GENFIT",.71,-.013},S{"mtc.root",0,"TC UKF",.38,-.019}}){
  TFile f(s.f);auto*t=(TTree*)f.Get("t");float b[7];const char*n[]={"fitter","ke","theta","c2n","ndf","vz","run"};for(int i=0;i<7;++i)t->SetBranchAddress(n[i],&b[i]);
  struct C{double t,kl,kh;};for(C c:{C{24.5,10,30},C{22,10,30},C{20,10,30},C{15,10,30},C{20,8,40},C{20,10,20},C{20,20,30}}){TH1D h("h","",36,4,13);
   for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i);if(b[0]!=s.F||!(b[4]>0)||b[3]>5||b[5]<0||b[1]<c.kl||b[1]>c.kh)continue;double th=b[2]-s.a-s.b*(b[1]-20);if(th<c.t||th>42)continue;h.Fill(Ex(155-9.1*(b[5]-500)/1000,th,b[1]));}
   printf("%-10s th>%4.1f KE%2g-%2g |",s.n,c.t,c.kl,c.kh);for(int i=1;i<=36;++i)printf("%s%2g",(i-1)%4==0?" |":" ",h.GetBinContent(i));puts("");}}
 puts("(bins 0.25 MeV from 4 to 13; '|' every 1 MeV)");
}
