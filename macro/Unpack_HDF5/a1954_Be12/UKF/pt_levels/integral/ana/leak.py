"""How much 4He is inside the triton gate: per Brho slice, fit ln(sqrt(dE/dx)/triton line) with d, t, 4He gaussians + flat (12Be IC, lab 10-42 deg)."""
import numpy as np, json
from scipy.optimize import minimize
from scipy.stats import norm
C,U,me=299.792458,931.494,.510999
def y(Z,m,b): p=Z*b*C; be=p/np.hypot(p,m*U); G=1/np.sqrt(1-be**2); return np.sqrt(Z*Z/be**2*np.maximum(np.log(2*me*1e6*be**2*G**2/19.2)-be**2,.3))
T=lambda b:y(1,3.0155007,b)
def edges(v,b):      # x where the polygon crosses rigidity b
    v=np.array(v); o=[]
    for p,q in zip(v,np.roll(v,-1,0)):
        if (p[1]>b)!=(q[1]>b): o.append(p[0]+(b-p[1])/(q[1]-p[1])*(q[0]-p[0]))
    return min(o),max(o)
g={k:json.load(open(f'../triton_12Be_{f}.json'))['vertices'] for k,f in (('t','int'),('he','int_wide'))}
D=np.loadtxt('../all_int_mult.csv',delimiter=',',skiprows=1); th=180-D[:,3]; D=D[(D[:,6]>=500)&(D[:,6]<=800)&(th>10)&(th<42)&(D[:,0]>0)]; LO,HI=-.9,.85
for a,b in ((.65,.8),(.8,.95),(.95,1.1),(1.1,1.25),(1.25,1.42)):
    d=D[(D[:,1]>=a)&(D[:,1]<b)]; v=np.log(d[:,0]/T(d[:,1])); v=v[(v>LO)&(v<HI)]; m=(a+b)/2; ld=np.log(y(1,2.013553,m)/T(m)); la=np.log(y(2,4.001506,m)/T(m))
    def comp(q): k,sd,st,sa,da=q[:5]; return [norm(k+ld,sd),norm(k,st),norm(k+la+da,sa)]
    def pdf(q,x): n=np.exp(q[5:8]); n=n/(1+n.sum()); return n,sum(w*c.pdf(x)/(c.cdf(HI)-c.cdf(LO)) for w,c in zip(n,comp(q)))+(1-n.sum())/(HI-LO)
    B=[(-.35,-.0),(.07,.25),(.07,.2),(.07,.2),(-.1,.1)]+[(-6,6)]*3
    r=min((minimize(lambda q:-np.log(pdf(q,v)[1]+1e-12).sum(),[k0,.14,.12,.12,0,0,0,0],bounds=B,method='L-BFGS-B') for k0 in(-.25,-.15,-.05)),key=lambda r:r.fun); q=r.x; n,_=pdf(q,v); N=n*len(v); c=comp(q)
    e=[np.log(np.array(edges(g[k],m))/T(m)) for k in('t','he')]; F=lambda c,e:(c.cdf(min(e[1],HI))-c.cdf(max(e[0],LO)))/(c.cdf(HI)-c.cdf(LO))
    tt,at,dt=N[1]*F(c[1],e[0]),N[2]*F(c[2],e[0]),N[0]*F(c[0],e[0]); th_,ah=N[1]*F(c[1],e[1]),N[2]*F(c[2],e[1])
    print(f"Brho {a:.2f}-{b:.2f} n {len(v)} scale {np.exp(q[0]):.2f} sig t {q[2]:.2f} He {q[3]:.2f} | yields d {N[0]:.0f} t {N[1]:.0f} He {N[2]:.0f} flat {len(v)-N.sum():.0f} | T GATE: t kept {F(c[1],e[0]):.2f}, t {tt:.0f} He {at:.0f} d {dt:.0f} -> He/(t+He) {at/(tt+at):.2f} | HE GATE: He {ah:.0f} t {th_:.0f}, He kept {F(c[2],e[1]):.2f}")
