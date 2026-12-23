// Per-run vertex (beam) position from the fit kin trees: median vx, vy of tracks with vz 300-900. -> beampos.txt
void beampos(){
  FILE* o=fopen("beampos.txt","w"); fprintf(o,"# run n med_vx med_vy rms_r\n");
  for(int r=13;r<=133;r++){ TFile f(Form("/home/yassid/Data/C15d_fit_mfi/run_%04d_kin_d.root",r)); if(f.IsZombie()) continue;
    TTree* t=(TTree*)f.Get("kin"); if(!t) continue; double vx,vy,vz; t->SetBranchAddress("vx",&vx);t->SetBranchAddress("vy",&vy);t->SetBranchAddress("vz",&vz);
    std::vector<double> X,Y; for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); if(vz<300||vz>900) continue; X.push_back(vx); Y.push_back(vy); }
    if(X.size()<50) continue; auto med=[](std::vector<double> v){ std::nth_element(v.begin(),v.begin()+v.size()/2,v.end()); return v[v.size()/2]; };
    double mx=med(X),my=med(Y),s=0; for(size_t i=0;i<X.size();i++) s+=std::pow(X[i]-mx,2)+std::pow(Y[i]-my,2);
    fprintf(o,"%d %zu %.2f %.2f %.2f\n",r,X.size(),mx,my,std::sqrt(s/X.size())); }
  fclose(o);
}
