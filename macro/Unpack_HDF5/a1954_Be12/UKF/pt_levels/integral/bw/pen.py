"""Penetrabilities P_l = rho/(F^2+G^2) for 9Be+n and 6He+alpha. H+ = G+iF is integrated inwards from a WKB start (stable direction)."""
import numpy as np
from scipy.integrate import solve_ivp
U=931.49401; HC=197.32698
CH=dict(n=(6.812,8.31029*0+9.012183*1.008665/(9.012183+1.008665),0,1.4*(9**(1/3)+1)), a=(7.409,6.018886*4.002603/(6.018886+4.002603),4,1.4*(6**(1/3)+4**(1/3))))   # threshold, reduced mass (u), Z1Z2, radius (fm)
def P1(E,mu,zz,R,l):
    if E<=0: return 0.
    k=np.sqrt(2*mu*U*E)/HC; eta=zz*1.43996*mu*U/HC**2/k; r0=k*R; r1=max(60.,30*eta+10*l+60)
    q=lambda r:1-2*eta/r-l*(l+1)/r**2; dq=lambda r:2*eta/r**2+2*l*(l+1)/r**3
    H0=q(r1)**-.25; f=lambda r,v:[v[1],-q(r)*v[0]]
    s=solve_ivp(f,(r1,r0),np.array([H0,(1j*np.sqrt(q(r1))-dq(r1)/4/q(r1))*H0],complex),rtol=1e-9,atol=1e-11,method='DOP853'); return r0/abs(s.y[0,-1])**2
_T={}
def table(ch,l):
    if (ch,l) not in _T: thr,mu,zz,R=CH[ch]; e=np.r_[0,.02,.04,.07,np.arange(.1,1,.05),np.arange(1,8.01,.2)]; _T[ch,l]=(e,np.array([P1(x,mu,zz,R,l) for x in e]))
    return _T[ch,l]
def P(ch,l,Ex): e,p=table(ch,l); x=np.clip(np.asarray(Ex,float)-CH[ch][0],0,8); return np.where(x>0,np.exp(np.interp(np.log(np.maximum(x,1e-3)),np.log(e[1:]),np.log(p[1:]+1e-300))),0.)
if __name__=='__main__':
    thr,mu,zz,R=CH['n']
    for E in (.1,.6,2.7):
        r=np.sqrt(2*mu*U*E)/HC*R; an=[r,r**3/(1+r*r),r**5/(9+3*r*r+r**4)]; print(f'n+9Be E {E} rho {r:.2f} numeric',*['%.5f'%P1(E,mu,0,R,l) for l in range(3)],'analytic',*['%.5f'%x for x in an])
    thr,mu,zz,R=CH['a']; print('a+6He E, eta, P0, P2:',[(E,round(4*1.43996*mu*U/HC**2/(np.sqrt(2*mu*U*E)/HC),2),float('%.3g'%P1(E,mu,4,R,0)),float('%.3g'%P1(E,mu,4,R,2))) for E in (.13,.5,2.15,4)])
    from scipy.special import iv   # independent check of the Coulomb start: change the matching radius
    k=np.sqrt(2*mu*U*2.15)/HC; print('R',CH['n'][3],CH['a'][3])
    for l in (0,2):   # Wronskian Im(H* H') must be 1 at the channel radius
        eta=4*1.43996*mu*U/HC**2/k; q=lambda r:1-2*eta/r-l*(l+1)/r**2; dq=lambda r:2*eta/r**2+2*l*(l+1)/r**3
        for r1 in (60.,120.,300.):
            H0=q(r1)**-.25; s=solve_ivp(lambda r,v:[v[1],-q(r)*v[0]],(r1,k*R),np.array([H0,(1j*np.sqrt(q(r1))-dq(r1)/4/q(r1))*H0],complex),rtol=1e-9,atol=1e-11,method='DOP853'); h,d=s.y[:,-1]; print(f'  l {l} start {r1:.0f}: P {k*R/abs(h)**2:.5f} Wronskian {(np.conj(h)*d).imag:.6f}')
