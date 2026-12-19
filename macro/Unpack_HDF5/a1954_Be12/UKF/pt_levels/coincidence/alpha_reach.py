"""Do 6He and alpha from 10Be*(9.56) leave the beam hole? Helix in 2.85 T, no energy loss, isotropic cm; tritons with theta 10-42, KE 10-30."""
import numpy as np
r=np.random.default_rng(1); u=931.49401; N=400000; mB,mp,mt=12.026921*u,1.007825*u,3.016049*u
def boost(p,E,bx,by,bz):
    b2=bx*bx+by*by+bz*bz; g=1/np.sqrt(1-b2); bp=bx*p[0]+by*p[1]+bz*p[2]; k=(g-1)*bp/b2+g*E; return np.array([p[0]+k*bx,p[1]+k*by,p[2]+k*bz]), g*(E+bp)
def iso(q): c=2*r.random(N)-1; f=2*np.pi*r.random(N); s=np.sqrt(1-c*c); return np.array([q*s*np.cos(f),q*s*np.sin(f),q*c])
for Ex in (7.542,9.56):
    m4=10.013534*u+Ex; z=1000*r.random(N); T=155-9.1*(z-500)/1000; E=T+mB+mp; P=np.sqrt((T+mB)**2-mB**2); s=E*E-P*P; rs=np.sqrt(s)
    q=np.sqrt((s-(mt+m4)**2)*(s-(mt-m4)**2))/2/rs; a=iso(q); o=np.zeros(N); t,Et=boost(a,np.sqrt(q*q+mt*mt),o,o,P/E); R,ER=boost(-a,np.sqrt(q*q+m4*m4),o,o,P/E)
    k=Et-mt; th=np.degrees(np.arctan2(np.hypot(t[0],t[1]),t[2])); sel=(k>10)&(k<30)&(th>10)&(th<42)
    for name,ma,mb in (("6He(gs)+a",6.018886*u,4.002603*u),("6He(2+)+a",6.018886*u+1.797,4.002603*u)):
        if ma+mb>m4: continue
        qq=np.sqrt((m4**2-(ma+mb)**2)*(m4**2-(ma-mb)**2))/2/m4; d=iso(qq); reach=[]; ang=[]
        for sg,m in ((1,ma),(-1,mb)):
            p,_=boost(sg*d,np.sqrt(qq*qq+m*m),*(R/ER)); pt=np.hypot(p[0],p[1]); rho=pt/(2*299.792458*2.85)*1000; L=1000-z; w=L/p[2]*pt/rho; reach.append(np.where(w<np.pi,2*rho*np.abs(np.sin(w/2)),2*rho)); ang.append(np.degrees(np.arctan2(pt,p[2])))
        h,al=reach[0][sel],reach[1][sel]
        print(f"Ex {Ex} {name}: lab angle median 6He {np.median(ang[0][sel]):.1f} a {np.median(ang[1][sel]):.1f} deg | max distance from axis median 6He {np.median(h):.0f} a {np.median(al):.0f} mm")
        for H in (25,30,40): print(f"   beyond {H+20} mm (hole {H} + 20 mm of track): alpha {np.mean(al>H+20)*100:.0f}%  6He {np.mean(h>H+20)*100:.0f}%  both {np.mean((al>H+20)&(h>H+20))*100:.0f}%  either {np.mean((al>H+20)|(h>H+20))*100:.0f}%")
    m9=9.012183*u; mn=1.008665*u; qq=np.sqrt((m4**2-(m9+mn)**2)*(m4**2-(m9-mn)**2))/2/m4; p,_=boost(iso(qq),np.sqrt(qq*qq+m9*m9),*(R/ER)); pt=np.hypot(p[0],p[1]); rho=pt/(4*299.792458*2.85)*1000; w=(1000-z)/p[2]*pt/rho; x=np.where(w<np.pi,2*rho*np.abs(np.sin(w/2)),2*rho)[sel]
    print(f"Ex {Ex} 9Be+n (9Be): max distance median {np.median(x):.0f} mm; beyond 45 mm {np.mean(x>45)*100:.0f}%")
