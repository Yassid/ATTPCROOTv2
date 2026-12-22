// Deuteron chi2/ndf distribution of the existing integral-plane fits (FIND off): sets FIND_C2MAX.
void chi2dist_find(TString dir="/home/yassid/Data/C15d_fit_mfi/"){
  TChain ch("kin"); ch.Add(dir+"run_00[1-9]*_kin_d.root"); ch.Add(dir+"run_01*_kin_d.root");
  Long64_t n=ch.Draw("chi2ndf","keXtr>0","goff"); ch.SetEstimate(n+1); n=ch.Draw("chi2ndf","keXtr>0","goff");
  std::vector<double> v(ch.GetV1(),ch.GetV1()+n); std::sort(v.begin(),v.end());
  printf("N=%lld\n",n); for(double q: {0.1,0.25,0.5,0.6,0.75,0.8,0.9,0.95}) printf("  p%2.0f = %.3f\n",q*100,v[(size_t)(q*(n-1))]);
  for(double c: {0.1,0.2,0.3,0.5,1.,2.,5.}) printf("  frac > %.1f : %.3f\n",c,1.0-double(std::lower_bound(v.begin(),v.end(),c)-v.begin())/n);
}
