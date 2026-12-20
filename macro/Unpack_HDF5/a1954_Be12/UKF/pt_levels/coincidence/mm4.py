import numpy as np
A,B,br,de,ex,th=np.loadtxt('mm_out.txt').T; R=np.load('mm_R.npy'); tht,ke,vz,tv,tphi=R[:,1],R[:,2],R[:,3],R[:,5],R[:,6]; pha,phg=R[:,9],R[:,4]
dp=(pha-phg+13.7+360)%360
g=[("main a  (MM -1.5..5)",(br<1.4)&(A>-1.5)&(A<5)),("6He (Brho>1.4)",br>=1.4),("tail (Brho<1.4, MM<-4)",(br<1.4)&(A<-4))]
for n,k in g:
    print(f"\n{n}: {k.sum()}")
    for l,v in (("MM(a)-m6He",A),("MM(6He)-ma",B),("Brho",br),("sqrtdEdx*Brho",de*br),("Ex",ex),("theta_frag",th),("theta_t",tht),("KE_t",ke),("vz",vz),("dphi",dp)): print(f"   {l:14s} 16/50/84% {np.round(np.percentile(v[k],[16,50,84]),2)}")
print("\nunassigned",(~(g[0][1]|g[1][1]|g[2][1])).sum())
print("main a: MM vs vz thirds",[ (round(np.median(A[g[0][1]&(vz>=a)&(vz<b)]),2),(g[0][1]&(vz>=a)&(vz<b)).sum()) for a,b in ((0,200),(200,400),(400,1000))])
k=g[0][1]&(ke>10)&(ke<30)&(tht>10); print("main a, triton cuts, Ex:",np.sort(np.round(ex[k],1)))
k=g[1][1]; print("6He Ex:",np.sort(np.round(ex[k],1))); k=g[2][1]; print("tail Ex:",np.sort(np.round(ex[k],1)))
