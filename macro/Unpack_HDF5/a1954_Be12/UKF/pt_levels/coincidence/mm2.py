import numpy as np
u=931.49401; C=299.792458; mB,mp,mt,ma,m6=12.026921*u,1.007825*u,3.016049*u,4.002603*u,6.018886*u; rng=np.random.default_rng(3)
wrap=lambda d:(d+180)%360-180
def vec(p,th,ph): th,ph=np.radians(th),np.radians(ph); return np.array([p*np.sin(th)*np.cos(ph),p*np.sin(th)*np.sin(ph),p*np.cos(th)])
def mm(tht,ket,pht,vz,br,tha,pha,mf=ma,Z=2):
    T=155-9.1*(vz-500)/1000; P=np.sqrt(T*T+2*T*mB); pt=vec(np.sqrt(ket**2+2*ket*mt),tht,pht); pa=vec(br*Z*C,tha,pha); E=T+mB+mp-ket-mt-np.hypot(br*Z*C,mf); p=np.array([0*vz,0*vz,P])-pt-pa
    m2=E*E-(p**2).sum(0); return np.sign(m2)*np.sqrt(abs(m2))
R=np.load('mm_R.npy'); V=np.load('mm_T.npy'); ex,tht,ke,vz,phg,tv,phs,br,tha,pha=R.T
d1=wrap(V[:,6]-V[:,2]); d2=wrap(V[:,6]+V[:,2])
def peak(d): s=np.linspace(-180,180,721); n=[(abs(wrap(d-x))<15).sum() for x in s]; i=int(np.argmax(n)); return s[i],max(n)/len(d)
(o1,f1),(o2,f2)=peak(d1),peak(d2); sg,off=(1,o1) if f1>f2 else (-1,o2); d=wrap(V[:,6]-sg*V[:,2]-off); off+=np.median(d[abs(d)<30]); d=wrap(V[:,6]-sg*V[:,2]-off)
print(f"phi map: spyral = {sg:+d}*genfit + {off:.1f}; within 15 deg {f1:.2f}/{f2:.2f}; width(68%) {np.percentile(abs(d),68):.1f} deg")
pht=sg*phg+off
dphi=wrap(pha-pht); print("alpha phi - triton phi (hist -180..180 by 30):",np.histogram(dphi,12,(-180,180))[0])
hi=br>1.4
for n,s,mf in (("alpha hyp, Brho<1.4",~hi,ma),("alpha hyp, Brho>1.4",hi,ma),("6He hyp, Brho>1.4 (minus m_alpha)",hi,m6)):
    q=mm(tht,ke,pht,vz,br,tha,pha,mf)[s]-(m6 if mf==ma else ma); print(n,s.sum(),"median %.1f  68%%: %.1f..%.1f"%(np.median(q),*np.percentile(q,[16,84])),"hist -30..30 by 5:",np.histogram(q,12,(-30,30))[0])
# toy: resolution, 6He(gs)+a, with smearing per variable
N=200000
def boost(p,E,b): b2=(b**2).sum(0); g=1/np.sqrt(1-b2); bp=(b*p).sum(0); return p+((g-1)*bp/b2+g*E)*b,g*(E+bp)
def iso(q): c=2*rng.random(N)-1; f=2*np.pi*rng.random(N); s=np.sqrt(1-c*c); return np.array([q*s*np.cos(f),q*s*np.sin(f),q*c])
z=1000*rng.random(N); T=155-9.1*(z-500)/1000; E=T+mB+mp; P=np.sqrt((T+mB)**2-mB**2); s=E*E-P*P; rs=np.sqrt(s); m4=10.013534*u+10+4*rng.random(N)
q=np.sqrt((s-(mt+m4)**2)*(s-(mt-m4)**2))/2/rs; a=iso(q); bz=np.array([0*z,0*z,P/E]); t,Et=boost(a,np.hypot(q,mt),bz); H,EH=boost(-a,np.hypot(q,m4),bz); qq=np.sqrt((m4**2-(ma+m6)**2)*(m4**2-(ma-m6)**2))/2/m4; A,_=boost(iso(qq),np.hypot(qq,ma),H/EH)
an=lambda p:(np.linalg.norm(p,axis=0),np.degrees(np.arctan2(np.hypot(p[0],p[1]),p[2])),np.degrees(np.arctan2(p[1],p[0]))); pT,tT,fT=an(t); pA,tA,fA=an(A); kT=Et-mt; ok=(kT>10)&(kT<30)&(tT>10)&(tT<42)&(tA>4)&(tA<15)
g=rng.standard_normal
for n,(st,sk,sp,sb,sa,sq) in {"none":(0,)*6,"triton th .5deg, KE 2%, phi 2":(.5,.02,2,0,0,0),"a Brho 3%":(0,0,0,.03,0,0),"a Brho 1%":(0,0,0,.01,0,0),"a theta .5":(0,0,0,0,.5,0),"a phi 5":(0,0,0,0,0,5),"all (3%,.5,5)":(.5,.02,2,.03,.5,5),"GENFIT-like (1%,.3,2)":(.5,.02,2,.01,.3,2)}.items():
    x=mm(tT+st*g(N),kT*(1+sk*g(N)),fT+sp*g(N),z,pA/2/C*(1+sb*g(N)),tA+sa*g(N),fA+sq*g(N))[ok]-m6; print(f"toy {n:32s} bias {np.median(x):6.2f} sigma {(np.percentile(x,84)-np.percentile(x,16))/2:5.2f} MeV")
