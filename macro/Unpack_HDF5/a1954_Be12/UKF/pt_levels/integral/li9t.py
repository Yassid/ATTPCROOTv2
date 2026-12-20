"""12Be(p,a)9Li*, 9Li* -> 6He+t : the decay triton read as 12Be(p,t)10Be, through the simulated detector response.
Response: nearest simulated (p,t) triton in true (theta, KE, z); its accept flag and (reco-true) shifts are copied."""
import sys, numpy as np
from scipy.spatial import cKDTree
u=931.49410242; me=.51099895; N=lambda A,D,Z:A*u+D-Z*me
mb,mp,ma,mL,mt,mh,m10=N(12,25.0778,4),N(1,7.28897,1),N(4,2.42492,2),N(9,24.9549,3),N(3,14.94981,1),N(6,17.5921,2),N(10,12.6075,4)
THR=mt+mh-mL; r=np.random.default_rng(7)
q2=lambda M,a,b:np.sqrt(np.maximum((M*M-(a+b)**2)*(M*M-(a-b)**2),0))/2/M
def Ex(T,th,ke):
    E=T+mb+mp-ke-mt; P=np.sqrt(T*T+2*T*mb); p=np.sqrt(ke*ke+2*ke*mt); t=np.radians(th); return np.sqrt(E*E-(p*np.sin(t))**2-(P-p*np.cos(t))**2)-m10
def iso(n): c=2*r.random(n)-1; f=2*np.pi*r.random(n); s=np.sqrt(1-c*c); return np.c_[s*np.cos(f),s*np.sin(f),c]
def boost(p,E,b):   # boost 4-vector (p,E) by velocity vectors b
    b2=(b*b).sum(1); g=1/np.sqrt(1-b2); bp=(b*p).sum(1); k=np.where(b2>0,(g-1)/np.maximum(b2,1e-30),0)*bp+g*E; return p+k[:,None]*b,g*(E+bp)
def beam(n): z=1000*r.random(n); T=155-9.1*(z-500)/1000; E=T+mb+mp; P=np.sqrt(T*T+2*T*mb); return z,T,np.sqrt(E*E-P*P),np.c_[0*P,0*P,P/E]
def tk(p,E): return np.degrees(np.arctan2(np.hypot(p[:,0],p[:,1]),p[:,2])),E-mt
def li(ex,n=600000,ps=False):
    z,T,W,b=beam(n); w=np.ones(n)
    if ps: ex=THR+(W-ma-mL-THR)*r.random(n)
    M=mL+ex; p=q2(W,ma,M); d=iso(n); pl=p[:,None]*d; El=np.hypot(p,M); q=q2(M,mt,mh)*np.ones(n)
    if ps: w=p*q
    pt,Et=boost(q[:,None]*iso(n),np.hypot(q,mt),pl/El[:,None]); pt,Et=boost(pt,Et,b); return z,T,*tk(pt,Et),w,d[:,2]
def pt(ex,n=600000):
    z,T,W,b=beam(n); p=q2(W,mt,m10+ex); P,E=boost(p[:,None]*iso(n),np.hypot(p,mt),b); return z,T,*tk(P,E),np.ones(n),np.zeros(n)
SC=np.array([1.,1.,150.])   # deg, MeV, mm
class Resp:
    def __init__(s,f,skip=None):
        a=np.loadtxt(f); a=a[(a[:,1]>=0)&(a[:,1]<=1000)]; a=a if skip is None else a[abs(a[:,0]-skip)>.01]; s.a=a; s.t=cKDTree(a[:,[3,2,1]]/SC)
    def __call__(s,z,T,th,ke,k=8):
        d,i=s.t.query(np.c_[th,ke,z]/SC,k=k,workers=-1); j=r.integers(0,k,len(z)); d=d[np.arange(len(z)),j]; i=i[np.arange(len(z)),j]; A=s.a[i]
        return (A[:,4]>0)&(d<2.5), th+A[:,6]-A[:,3], ke+A[:,5]-A[:,2], d
LO,HI,B=0,16,32
def run(R,g,thmin,klo=10,khi=30):
    z,T,th,ke,w,c=g; ok,t,k,d=R(z,T,th,ke); tr=(th>thmin)&(th<42)&(ke>klo)&(ke<khi); s=ok&(t>thmin)&(t<42)&(k>klo)&(k<khi); x=np.full(len(z),np.nan); x[s]=Ex(T[s],t[s],k[s]); return x,s,w,t,k,c,(d[tr]<2.5).mean() if tr.any() else np.nan
def hist(x,w,s): return np.histogram(x[s],B,(LO,HI),weights=w[s])[0]
if __name__=='__main__':
    for ch in ('hdb','tc'):
        print(f"\n######## {ch}"); a=np.loadtxt(ch+'.txt')
        for e0 in (7.542,9.56):
            m=a[abs(a[:,0]-e0)<.01]; T=155-9.1*(m[:,1]-500)/1000; s=(m[:,4]>0)&(m[:,6]>15)&(m[:,6]<42)&(m[:,5]>10)&(m[:,5]<30); xd=Ex(T[s],m[s,6],m[s,5]); X,S,W,*_=run(Resp(ch+'.txt',e0),pt(e0,200000),15)
            print(f"closure {e0}: direct acc {s.mean():.3f}+-{np.sqrt(s.sum())/len(m):.3f} median {np.median(xd):.2f} 16-84 {np.percentile(xd,[16,84]).round(2)} | matched acc {S.mean():.3f} median {np.median(X[S]):.2f} 16-84 {np.percentile(X[S],[16,84]).round(2)}")
        R=Resp(ch+'.txt'); D=np.loadtxt(f'/home/yassid/a1954_Be12_globalfit/csv/data_{ch}_genfit.csv',delimiter=',',skiprows=1)
        for thm in (15,10):
            m=(D[:,1]>thm)&(D[:,1]<42)&(D[:,2]>10)&(D[:,2]<30); print(f"\n-- {ch} theta {thm}-42, KE 10-30; fake Ex(10Be), counts per 0.5 MeV from 0 to 16"); print("DATA       n=%4d       "%m.sum(),np.histogram(D[m,0],B,(LO,HI))[0])
            for nm,g in [("9Li %4.1f"%e,li(e)) for e in (8,8.5,9,10,11,12,13,14,15,16)]+[("ph.space",li(0,1500000,True))]:
                x,s,w,t,k,c,cov=run(R,g,thm); h=hist(x,w,s); n=h.sum(); q=np.nanpercentile(x[s],[16,50,84]) if s.sum()>50 else [np.nan]*3
                print(f"{nm:9s} acc {w[s].sum()/w.sum():.4f} cov {cov:.2f} med {q[1]:5.1f} [{q[0]:.1f},{q[2]:.1f}]",(1000*h/max(n,1e-9)).round().astype(int))
                np.savetxt(f"h_{ch}_{thm}_{nm.replace(' ','').replace('.','p')}.txt",np.c_[np.linspace(LO,HI,B+1)[:-1]+.25,h/w.sum()])
                if ch=='hdb' and thm==10 and nm in("9Li 10.0","9Li 12.0","9Li 14.0","ph.space"):
                    print("      by 9Li cm angle (cos -1..1 in 4):",[(1000*hist(x,w,s&(c>=l)&(c<l+.5))/max(hist(x,w,s&(c>=l)&(c<l+.5)).sum(),1e-9)).round().astype(int)[12:28].tolist() for l in(-1,-.5,0,.5)],"(bins 6-14 MeV)")
