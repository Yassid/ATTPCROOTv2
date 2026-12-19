"""Kinematic visibility of the alpha (radius>60 mm, theta 4-30) from 10Be*->6He(gs)+a vs Ex, isotropic; helix, no dE. Expected tags if EVERY triton in the bin decayed this way."""
import numpy as np
r=np.random.default_rng(2); u=931.49401; N=300000; mB,mp,mt,m6,ma=12.026921*u,1.007825*u,3.016049*u,6.018886*u,4.002603*u
def boost(p,E,b):
    b2=(b**2).sum(0); g=1/np.sqrt(1-b2); bp=(b*p).sum(0); return p+((g-1)*bp/b2+g*E)*b, g*(E+bp)
def iso(q): c=2*r.random(N)-1; f=2*np.pi*r.random(N); s=np.sqrt(1-c*c); return np.array([q*s*np.cos(f),q*s*np.sin(f),q*c])
allc={7:157,8:108,9:121,10:111,11:113,12:97,13:89,14:61}; tag={7:2,8:6,9:1,10:6,11:12,12:13,13:12,14:4}
print("Ex bin  visible  tritons  expected if 100% a+6He(gs)  tagged  ratio")
for lo in range(7,15):
    Ex=np.maximum(lo+r.random(N),7.42); m4=10.013534*u+Ex; z=1000*r.random(N); T=155-9.1*(z-500)/1000; E=T+mB+mp; P=np.sqrt((T+mB)**2-mB**2); s=E*E-P*P; rs=np.sqrt(s)
    q=np.sqrt((s-(mt+m4)**2)*(s-(mt-m4)**2))/2/rs; a=iso(q); bz=np.array([0*z,0*z,P/E]); t,Et=boost(a,np.hypot(q,mt),bz); R,ER=boost(-a,np.hypot(q,m4),bz)
    k=Et-mt; th=np.degrees(np.arctan2(np.hypot(t[0],t[1]),t[2])); sel=(k>10)&(k<30)&(th>10)&(th<42)
    qq=np.sqrt((m4**2-(ma+m6)**2)*(m4**2-(ma-m6)**2))/2/m4; p,_=boost(iso(qq),np.hypot(qq,ma),R/ER); pt=np.hypot(p[0],p[1]); rho=pt/(2*299.792458*2.85)*1000; w=(1000-z)/p[2]*pt/rho
    d=np.where(w<np.pi,2*rho*np.abs(np.sin(w/2)),2*rho); ta=np.degrees(np.arctan2(pt,p[2])); v=((d>60)&(ta>4)&(ta<30))[sel].mean()
    print(f"{lo:2d}-{lo+1:2d}    {100*v:4.0f}%   {allc[lo]:5d}   {v*allc[lo]:8.0f} {tag[lo]:22d}   {tag[lo]/(v*allc[lo]):5.2f} +- {np.sqrt(max(tag[lo],1))/(v*allc[lo]):.2f}")
