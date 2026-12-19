struct R{float ke,th,phi,ex,c2,ndf,vz,nsm;};
void mt(){ for(TString n:{"mprod","mtc"}){ TFile f(n+".root"); auto t=(TTree*)f.Get("t"); float b[14]; const char*nm[]={"run","entry","evid","tid","fitter","ke","theta","phi","ex","c2n","ndf","vz","nsm","ntr"}; for(int i=0;i<14;++i)t->SetBranchAddress(nm[i],&b[i]);
 std::map<std::tuple<int,int,int>,R> m[2]; std::map<std::tuple<int,int,int>,int> ev; long dup=0;
 for(Long64_t i=0;i<t->GetEntries();++i){t->GetEntry(i); auto k=std::make_tuple((int)b[0],(int)b[1],(int)b[3]); R r{b[5],b[6],b[7],b[8],b[9],b[10],b[11],b[12]}; if(!m[(int)b[4]].emplace(k,r).second)++dup;}
 long both=0; std::vector<double> dth,dke; for(auto&p:m[0]){auto q=m[1].find(p.first); if(q!=m[1].end()){++both; dth.push_back(q->second.th-p.second.th);}}
 std::sort(dth.begin(),dth.end()); printf("\n#### %s ukf %zu genfit %zu matched %ld dup %ld  dtheta med %.3f [16,84]=%.2f %.2f\n",n.Data(),m[0].size(),m[1].size(),both,dup,dth[dth.size()/2],dth[dth.size()*.16],dth[dth.size()*.84]);
 auto good=[](const R&r){return r.ndf>0&&r.c2<5;}; auto sig=[&](const R&r){return good(r)&&r.th>35&&r.th<42&&fabs(r.ex)<.5;};
 for(int A=0;A<2;++A){ int c[6]={0}; printf("-- %s g.s. window events\n run entry tid |   ke    th     ex   c2   vz nsm ||  other ke th ex c2 vz nsm\n",A?"GENFIT":"UKF");
  for(auto&p:m[A]) if(sig(p.second)){ auto&r=p.second; auto q=m[1-A].find(p.first); printf("%d %6d %2d | %6.2f %5.1f %6.2f %5.2f %5.0f %3.0f || ",std::get<0>(p.first),std::get<1>(p.first),std::get<2>(p.first),r.ke,r.th,r.ex,r.c2,r.vz,r.nsm);
   if(q==m[1-A].end()){puts("NO FIT");c[0]++;continue;} auto&s=q->second; const char*w; if(sig(s)){w="SAME";c[1]++;}else if(!good(s)){w="BADCHI2";c[2]++;}else if(s.th<=35||s.th>=42){w="THETA";c[3]++;}else if(s.ex>0){w="EX HIGH";c[4]++;}else{w="EX LOW";c[5]++;}
   printf("%6.2f %5.1f %6.2f %5.2f %5.0f %3.0f %s\n",s.ke,s.th,s.ex,s.c2,s.vz,s.nsm,w);}
  printf("SUMMARY nofit %d same %d badchi2 %d theta %d exhigh %d exlow %d\n",c[0],c[1],c[2],c[3],c[4],c[5]);}
 // all good-good pairs in theta 35-42 (UKF)
 std::vector<double> d; for(auto&p:m[0]){auto q=m[1].find(p.first); if(q==m[1].end()||!good(p.second)||!good(q->second)||p.second.th<35||p.second.th>42||p.second.ex<-5)continue; d.push_back(q->second.ex-p.second.ex);} std::sort(d.begin(),d.end()); if(d.size())printf("dEx(G-U) th35-42 Ex>-5: n %zu med %.2f 16/84 %.2f %.2f\n",d.size(),d[d.size()/2],d[d.size()*.16],d[d.size()*.84]);
 for(int A=0;A<2;++A){TH1D h("h","",12,-3,3); for(auto&p:m[A])if(good(p.second)&&p.second.th>35&&p.second.th<42)h.Fill(p.second.ex); printf("%s Ex -3..3 0.5 bins:",A?"GENFIT":"UKF"); for(int i=1;i<=12;++i)printf(" %g",h.GetBinContent(i)); puts("");}
}}
