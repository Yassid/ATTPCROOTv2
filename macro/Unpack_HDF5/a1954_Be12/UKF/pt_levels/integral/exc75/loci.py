"""where would other 12Be + p channels appear if their ejectile is taken as a triton of the same rigidity? pseudo Ex and pseudo theta_cm along each two-body locus, vertex energies 146-160 MeV"""
import numpy as np; src=open('diag.py').read(); import sys; sys.path[:0]=['/home/yassid/a1954_Be12_reco_s1/ana']; from mkcsv import Ex
U=931.494; exec('def tc'+src.split('def tc')[1].split('\nC=tc')[0]); mb=12.026921*U; mp=1.007825*U; mt=3.0155*U
CH=[('p,p 12Be gs',1.007276,12.026921,1,0),('p,p 2.11',1.007276,12.026921,1,2.11),('p,d 11Be gs',2.013553,11.021661,1,0),('p,d 0.32',2.013553,11.021661,1,.32),('p,d 1.78',2.013553,11.021661,1,1.78),('p,d 2.65',2.013553,11.021661,1,2.65),('p,d 3.9',2.013553,11.021661,1,3.9),('p,3He 10Li',3.014932,10.035483,2,.2),('p,a 9Li gs',4.001506,9.026790,2,0),('p,a 2.69',4.001506,9.026790,2,2.69),('p,a 4.3',4.001506,9.026790,2,4.3),('p,a 5.4',4.001506,9.026790,2,5.4)]
print('pseudo triton with theta lab 10-42, KE 10-30: (pseudo cm, pseudo Ex) along the locus')
for n,m3,m4,Z,ex in CH:
    m3*=U; m4=m4*U+ex; E1=155+mb; P1=np.sqrt(E1**2-mb**2); W=np.sqrt((E1+mp)**2-P1**2)
    if W<m3+m4: print(n,'closed'); continue
    q=np.sqrt((W**2-(m3+m4)**2)*(W**2-(m3-m4)**2))/2/W; a=np.radians(np.arange(0,180.1,1)); bt=P1/(E1+mp); g=1/np.sqrt(1-bt*bt); e=np.sqrt(q*q+m3**2); pz=g*(q*np.cos(a)+bt*e); pt=q*np.sin(a); th=np.degrees(np.arctan2(pt,pz)); p=np.hypot(pz,pt)/Z; ke=np.sqrt(p*p+mt*mt)-mt
    k=(th>10)&(th<42)&(ke>10)&(ke<30); x=Ex(155,th[k],ke[k]); c=tc(th[k],ke[k]); o=np.argsort(c); s=[f'({c[i]:.0f},{x[i]:.1f})' for i in o[::max(len(o)//9,1)]]; h=(c>53)&(c<75)&(x>7)&(x<8.4); print(f'{n:12s} n {k.sum():3d} crosses 7-8.4 at cm 53-75: {"YES "+str(h.sum())+" deg" if h.any() else "no"}',' '.join(s))
