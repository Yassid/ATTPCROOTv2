#pragma once
#include <fstream>
#include <memory>
#include <set>
#include "AtTrackFinderHDBSCAN.h"
#include "AtEvent.h"
#include "AtPatternEvent.h"
#include "AtTrack.h"
#include "AtHit.h"
#include "AtSpyralPID.h"
#include "AtMCTrack.h"
#include "TFile.h"
#include "TTree.h"
#include "TCutG.h"
#include "TMath.h"
#include "TVector2.h"
#include "TRandom3.h"
#include "TList.h"
#include "TObjString.h"
#include "TClonesArray.h"
inline TCutG*Cut(const char*g){ std::ifstream in(g); std::string s((std::istreambuf_iterator<char>(in)),std::istreambuf_iterator<char>()); auto pos=s.find('[',s.find("vertices")); std::vector<double> n; const char*p=s.c_str()+pos,*end=s.c_str()+s.size(); int d=0;
 while(p<end){ if(*p=='[')d++; if(*p==']'){d--; if(d<=0)break;} char*q=nullptr; double v=strtod(p,&q); if(q!=p){n.push_back(v);p=q;} else ++p;}
 auto*c=new TCutG("tcut",n.size()/2); for(size_t i=0,k=0;i+1<n.size();i+=2,++k)c->SetPoint(k,n[i],n[i+1]); return c;}
// azimuth (deg) of the 10 innermost hits of a track
inline double Phi(std::vector<AtHit*> H){ std::sort(H.begin(),H.end(),[](AtHit*a,AtHit*b){return a->GetPosition().Rho()<b->GetPosition().Rho();}); double x=0,y=0; for(size_t i=0;i<H.size()&&i<10;++i){x+=H[i]->GetPosition().X();y+=H[i]->GetPosition().Y();} return atan2(y,x)*57.29578;}
