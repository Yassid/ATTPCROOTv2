// theta_lab(corr) vs KE per beam ion: early (13-44) minus late (99-133), adopted selection. Writes migmap.txt
// (thl ke early late) for plotting, plus Ex loci.
#include "/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/C15p/levels_15C/scripts/angfinal.C"
void migmap(){
  Pars A=parsOf(CFG[0]); A.chi2=5; A.vzLo=300; A.vzHi=900;
  const char* blk[2]={"13_44","99_133"}; const double neff[2]={1.3424e8,3.2012e8};
  TH2D* H[2]; TH1D* R[2][2];
  for(int k=0;k<2;k++){ H[k]=new TH2D(Form("m%d",k),"",45,0,90,40,0,20);
    for(int g=0;g<2;g++) R[k][g]=new TH1D(Form("r%d%d",k,g),"",60,0,1.5);
    TFile f(Form("/home/yassid/Data/C15d_contam/dd_runs%s.root",blk[k])); TTree* t=(TTree*)f.Get("dd");
    double ke,th,vz,c2; float ic; t->SetBranchAddress("ke",&ke);t->SetBranchAddress("theta",&th);
    t->SetBranchAddress("vz",&vz);t->SetBranchAddress("chi2ndf",&c2);t->SetBranchAddress("ic",&ic);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i);
      if(c2>A.chi2||ke<A.keLo||ke>A.keHi||vz<A.vzLo||vz>A.vzHi||ic<A.icLo||ic>A.icHi) continue;
      double thf=std::fabs(th); if(thf>90) thf=180-thf;
      double thc=thCorr(A,thf,ke), eb=ebAt(A,vz,true), e=exOf(A,eb,thc,ke); if(!std::isfinite(e)) continue;
      H[k]->Fill(thc,ke,1e8/neff[k]);
      // KE relative to the elastic KE at the same angle (bisection on exOf)
      double a=0.01,b=300; for(int it=0;it<60;it++){ double m=0.5*(a+b); double em=exOf(A,eb,thc,m);
        if(!std::isfinite(em)||em>0) a=m; else b=m; }  // Ex decreases with KE
      double rel=ke/(0.5*(a+b)); int g = (e>2.5&&e<12)?0:(std::fabs(e)<0.5?1:-1); if(g>=0) R[k][g]->Fill(rel,1e8/neff[k]); }
  }
  FILE* o=fopen("migmap.txt","w");
  for(int i=1;i<=45;i++) for(int j=1;j<=40;j++) fprintf(o,"%.1f %.2f %.3f %.3f\n",H[0]->GetXaxis()->GetBinCenter(i),
     H[0]->GetYaxis()->GetBinCenter(j),H[0]->GetBinContent(i,j),H[1]->GetBinContent(i,j)); fclose(o);
  o=fopen("migrel.txt","w"); for(int i=1;i<=60;i++) fprintf(o,"%.3f %.2f %.2f %.2f %.2f\n",R[0][0]->GetBinCenter(i),
     R[0][0]->GetBinContent(i),R[1][0]->GetBinContent(i),R[0][1]->GetBinContent(i),R[1][1]->GetBinContent(i)); fclose(o);
  // loci at the median beam energy (vz 500)
  o=fopen("migloci.txt","w"); double eb=ebAt(A,500,true);
  for(double th=5;th<90;th+=1){ fprintf(o,"%.0f",th); for(double ex: {0.0,4.2,6.8,10.0}){
      double a=0.01,b=300; for(int it=0;it<60;it++){ double m=0.5*(a+b); double em=exOf(A,eb,th,m); if(!std::isfinite(em)||em>ex) a=m; else b=m; }
      fprintf(o," %.3f",0.5*(a+b)); } fprintf(o,"\n"); } fclose(o);
}
