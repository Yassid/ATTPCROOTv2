#include <fstream>
#include <array>
#include <memory>
#include "AtTrackFinderHDBSCAN.h"
#include "AtEvent.h"
#include "AtPatternEvent.h"
#include "AtTrack.h"
// re-run the C++ AtTrackFinderHDBSCAN on the dumped PRA-input hits with variants; write per-hit labels (same order as the dump)
void cppfinder2(const char*in,const char*out){
 std::ifstream f(in); std::vector<std::array<double,7>> H; double a[7]; while(f>>a[0]>>a[1]>>a[2]>>a[3]>>a[4]>>a[5]>>a[6]){std::array<double,7> h; for(int i=0;i<7;++i)h[i]=a[i]; H.push_back(h);}
 const char*V[]={"mover","mover_nosingle","none_nosingle","mover_eps0","mover_nosingle_eps0","none"};
 std::vector<std::unique_ptr<AtPATTERN::AtTrackFinderHDBSCAN>> F;
 for(auto v:V){auto p=std::make_unique<AtPATTERN::AtTrackFinderHDBSCAN>(); p->SetMinClusterSize(20); p->SetMinSamples(8); p->SetClusterSelectionEpsilon(10.0);
  TString s(v); p->SetJoinMethod(s.Contains("mover")?"mover":s.Contains("none")?"none":s.Data()); p->SetMinClusterSizeJoin(15); p->SetCircleOverlapRatio(0.25); p->SetMotionGapTol(40); p->SetMotionAngleTol(35);
  if(s.Contains("nolof"))p->SetOutlierScaleFactor(0); if(s.Contains("nosingle"))p->SetAllowSingleCluster(false); if(s.Contains("eps0"))p->SetClusterSelectionEpsilon(0); F.push_back(std::move(p));}
 FILE*o=fopen(out,"w"); size_t i=0;
 while(i<H.size()){ size_t j=i; while(j<H.size()&&H[j][0]==H[i][0]&&H[j][1]==H[i][1])++j;
  AtEvent ev; for(size_t k=i;k<j;++k) ev.AddHit(-1,ROOT::Math::XYZPoint(H[k][3],H[k][4],H[k][5]),H[k][6]);
  std::vector<std::vector<int>> lab(F.size(),std::vector<int>(j-i,-1));
  for(size_t v=0;v<F.size();++v){ auto pe=F[v]->FindTracks(ev); int id=0;
   for(auto&t:pe->GetTrackCand()){ for(auto&h:t.GetHitArray()){ auto q=h->GetPosition(); for(size_t k=i;k<j;++k) if(lab[v][k-i]<0&&fabs(H[k][3]-q.X())<1e-3&&fabs(H[k][4]-q.Y())<1e-3&&fabs(H[k][5]-q.Z())<1e-3){lab[v][k-i]=id;break;} } ++id;} }
  for(size_t k=i;k<j;++k){fprintf(o,"%d %d",(int)H[k][0],(int)H[k][1]); for(size_t v=0;v<F.size();++v)fprintf(o," %d",lab[v][k-i]); fprintf(o,"\n");}
  i=j;}
 fclose(o);}
