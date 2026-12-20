"""Missing mass of 12Be(p,t a)X from the Spyral-style a estimate + corrected GENFIT triton."""
import glob, numpy as np
exec(open('ana.py').read().split("W=[")[0]); u=931.49401; C=299.792458; mB,mp,mt,ma,m6=12.026921*u,1.007825*u,3.016049*u,4.002603*u,6.018886*u
A={}
for f in glob.glob('ang/run_*.csv'):
    for l in open(f): c=[float(v) for v in l.split(',')]; A.setdefault((int(c[0]),int(c[1])),[]).append(c[2:])
wrap=lambda d:(d+180)%360-180; T=[]; R=[]
for k,tr in A.items():
    e=ev[k]; t=e['t'][0]; isx=lambda c:any(x[0]==c[0] and abs(x[1]-c[1])<1 for x in e['x']); tt=[c for c in tr if not isx(c)]
    if len(tt)!=1: continue
    tt=tt[0]; br=np.sqrt(t[2]**2+2*t[2]*mt)/C; T.append((t[1],t[2],t[4],*tt[2:6],br))
    for x in e['x']:
        if not(x[7]==1 and x[0]>=60 and x[3]>60 and 4<x[10]<30 and .7<x[9]<1.9 and x[5]>750 and 14<x[8]<22 and -75<x[4]-t[3]<40): continue
        c=[c for c in tr if c[0]==x[0] and abs(c[1]-x[1])<1][0]; R.append((t,tt,c,k))
T=np.array(T); v=T[T[:,3]==1]; g=(v[:,1]>10)&(v[:,1]<30)&(v[:,0]>10)&(v[:,0]<42); v=v[g]
rms=lambda d:(np.median(d),1.4826*np.median(abs(d-np.median(d))))
print("tritons",len(T),"valid est",len(v)); print(" Brho est/genfit med,sig",rms(v[:,4]/v[:,7])); print(" theta est-genfit",rms(v[:,5]-v[:,0]))
for n,d in (("phi_est-phi_gf",wrap(v[:,6]-v[:,2])),("phi_est+phi_gf",wrap(v[:,6]+v[:,2]))): print(" ",n,np.histogram(d,12,(-180,180))[0])
print("alpha candidates",len(R),"triton est valid",sum(r[1][2]==1 for r in R))
np.save('mm_R.npy',np.array([[r[0][0],r[0][1],r[0][2],r[0][3],r[0][4],r[1][2],r[1][5],r[2][3],r[2][4],r[2][5]] for r in R])); np.save('mm_T.npy',v)
