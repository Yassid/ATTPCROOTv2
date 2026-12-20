import numpy as np
P={(0,1):(.65,-.041),(0,0):(.37,-.02),(1,1):(.71,-.013),(1,0):(.38,-.019)}; N={(0,1):"HDB GENFIT",(0,0):"HDB UKF",(1,1):"TC GENFIT",(1,0):"TC UKF"}; u=931.49401
def Ex(T,th,k):
    mB,mp,mt,m4=12.026921*u,1.007825*u,3.016049*u,10.013534*u; E=T+mB+mp-k-mt; P_=np.sqrt(T*T+2*T*mB); p=np.sqrt(k*k+2*k*mt); return np.sqrt(E*E-(P_**2+p**2-2*P_*p*np.cos(np.radians(th))))-m4
print("SIMULATION, same cuts (th 15-42, KE 10-30, chi2<5)")
for c in ("hdb_genfit","hdb_ukf","tc_genfit","tc_ukf"):
    s=[]
    for e in (0,3368,7542,9560):
        f=f"csv/sim_{e:05d}_{c}.csv"; n=int(open(f).readline().split()[-1]); d=np.loadtxt(f,delimiter=',',skiprows=2); k=(d[:,1]>15)&(d[:,1]<42)&(d[:,2]>10)&(d[:,2]<30); x=d[k,0]-e/1000; q=np.percentile(x,[16,50,84]); s.append(f"{e/1000:.2f}: eff {k.sum()/n:.3f} bias {q[1]:+.2f} sig {(q[2]-q[0])/2:.2f} out {np.mean(abs(x-q[1])>1.5):.3f}")
    print(f"  {c:11s}"," | ".join(s))
D=np.loadtxt('tracks_all.csv',delimiter=','); D=D[np.isfinite(D).all(1)]
ex={};R={}
for key in P:
    d=D[(D[:,0]==key[0])&(D[:,4]==key[1])&(D[:,9]>0)]; a,b=P[key]; th=d[:,6]-a-b*(d[:,5]-20); x=Ex(155-9.1*(d[:,10]-500)/1000,th,d[:,5]); good=(d[:,8]<5)&(d[:,10]>0); sel=good&(th>15)&(th<42)&(d[:,5]>10)&(d[:,5]<30); R[key]=(d,th,x,good,sel)
def match(i,key,dz=80):
    d0=R[(0,1)][0][i]; d=R[key][0]
    k=np.where((d[:,1]==d0[1])&((d[:,2]==d0[2])&(d[:,3]==d0[3]) if key[0]==0 else True)&(abs((d[:,7]-d0[7]+180)%360-180)<15)&(abs(d[:,10]-d0[10])<dz)&(abs(d[:,6]-d0[6])<8))[0]
    return k[np.argmin(abs(d[k,6]-d0[6])+abs(d[k,10]-d0[10])/10)] if len(k) else None
print("\nphi units check: max",D[:,7].max(),"theta max",D[:,6].max())
for nm,lo,hi in (("g.s.",-1,1),("3.37",2.6,4.2),("7.5",7.2,8.4),("9.5",9,10.2)):
    d,th,x,g,s=R[(0,1)]; I=np.where(s&(x>=lo)&(x<hi))[0]; print(f"\n{nm}: HDB GENFIT {len(I)} events")
    for key in ((0,0),(1,1),(1,0)):
        m=[(i,match(i,key)) for i in I]; ok=[(i,j) for i,j in m if j is not None]; r=R[key]; dx=np.array([r[2][j]-x[i] for i,j in ok]); insel=np.array([r[4][j] for i,j in ok]); same=np.array([r[4][j] and lo<=r[2][j]<hi for i,j in ok])
        print(f"   {N[key]:10s} found {len(ok):3d}, pass cuts {insel.sum():3d}, same window {same.sum():3d} | dEx med {np.median(dx):+.2f} 68% half-width {(np.percentile(dx,84)-np.percentile(dx,16))/2:.2f}")
d,th,x,g,s=R[(1,1)]
for nm,lo,hi in (("valley 8.5-9",8.5,9.),("9.5",9,10.2),("valley 6.9-7.2",6.9,7.2)):
    I=np.where(s&(x>=lo)&(x<hi))[0]; h=R[(0,1)][0]; c=0
    for i in I:
        c+=((h[:,1]==d[i,1])&(abs((h[:,7]-d[i,7]+180)%360-180)<15)&(abs(h[:,10]-d[i,10])<80)&(abs(h[:,6]-d[i,6])<8)).any()
    print(f"TC GENFIT {nm}: {len(I)} events, {c} also have an HDB track")
