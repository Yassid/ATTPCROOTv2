import numpy as np
D=np.loadtxt('mmg.txt'); C=299.792458; u=931.49401; mt,mB,mp=3.016049*u,12.026921*u,1.007825*u
de={}; 
for l in open('frag_list.txt'):
    r,i,n,q=l.split()
    for m in open(f'csv/run_{int(r):04d}.csv'):
        c=m.split(',')
        if c[0]=='X' and c[2]==i and c[3]==n: de[(int(r),int(i))]=float(c[11])
s=np.array([de[(int(a),int(b))] for a,b in D[:,:2]])
ex,tt,kt=D[:,9],D[:,10],D[:,11]; br,tf=D[:,4],D[:,5]; pt=np.sqrt(kt**2+2*kt*mt); f1=br*C*np.sin(np.radians(tf)); r=pt*np.sin(np.radians(tt))/f1
ok=(kt>10)&(kt<30)&(tt>10)&(tt<42)
print("Z needed to balance pT with the triton alone = pT(t)/(0.3 Brho sin th): 10Be -> 4")
for n,k in (("selected",ok),("KE_t>30",kt>30)):
    print(" ",n,k.sum(),"16/50/84",np.round(np.percentile(r[k],[16,50,84]),2),"hist 0..5 by .25",np.histogram(r[k],20,(0,5))[0])
# two-body 10Be(Ex) prediction from the triton: angle and Brho
P=np.sqrt(155**2+2*155*mB); px=pt*np.sin(np.radians(tt)); pz=P-pt*np.cos(np.radians(tt)); b4=np.hypot(px,pz)/4/C; a4=np.degrees(np.arctan2(px,pz))
print("10Be predicted: angle",np.round(np.percentile(a4[ok],[0,16,50,84,100]),1)," Brho",np.round(np.percentile(b4[ok],[0,16,50,84,100]),2)); print("measured      : angle",np.round(np.percentile(tf[ok],[0,16,50,84,100]),1)," Brho",np.round(np.percentile(br[ok],[0,16,50,84,100]),2))
rho=b4*np.sin(np.radians(a4))/2.85*1000; w=(1000-D[:,7])*np.tan(np.radians(a4))/rho; print("10Be max distance from axis (mm)",np.round(np.percentile((2*rho*np.abs(np.sin(np.minimum(w,np.pi)/2)))[ok],[0,16,50,84,100]),0))
h=lambda Z,m:Z*1.5*np.sqrt((br*Z*C)**2+(m*u)**2)/(br*Z*C)
for n,Z,m in (("p",1,1.007),("d",1,2.0136),("t",1,3.0155),("3He",2,3.0149),("a",2,4.0015),("6He",2,6.0178),("6Li",3,6.0135),("7Li",3,7.0144),("8Li",3,8.0208),("9Li",3,9.0252),("9Be",4,9.01),("10Be",4,10.0113)): x=s/h(Z,m); print(f"  sqrtdEdx/expected {n:4s}", np.round(np.percentile(x[ok],[16,50,84]),2), " KE_t>30", np.round(np.percentile(x[kt>30],[16,50,84]),2))
# two-body events: any with Z4 consistent
print("events within 25% of Z=4 pT balance:",(abs(r/4-1)<.25).sum(), " Z=3:",(abs(r/3-1)<.15).sum())
low=ok&(ex<7.5); print("sub-threshold events Ex,Zneeded,Brho,thf,sdE:",np.round(np.c_[ex,r,br,tf,s][low],2).tolist())
hi=kt>30; print("KE_t>30: Brho,th_f med",np.median(br[hi]),np.median(tf[hi]),"th_t",np.median(tt[hi]))
print("\n=== two-body prediction, event by event")
for n,k in (("KE_t 10-30 selected",ok),("KE_t>30",hi),("KE_t>30 & 3<Z<5",hi&(r>3)&(r<5)),("KE_t<10",kt<10)):
    if k.sum(): print(f"{n}: n {k.sum()} Brho meas/pred {np.round(np.percentile((br/b4)[k],[16,50,84]),2)} theta meas-pred {np.round(np.percentile((tf-a4)[k],[16,50,84]),1)} dphi {np.round(np.percentile(D[k,6],[16,50,84]),0)} sqrtdEdx {np.round(np.percentile(s[k],[16,50,84]),1)} Ex {np.round(np.percentile(ex[k],[16,50,84]),1)}")
np.savetxt('two.txt',np.c_[kt,tt,br,b4,tf,a4,s,r,ex,ok],fmt='%.4f')
