"""theta' = theta - a - b(KE-20) - c(vz-400)/100 [deg], anchored on g.s., 3.368 and the ~6 group only. Unbinned: 3 gaussians (common sigma) + flat, Ex in -1.5..6.6."""
src=open('stray.py').read().split('def load')[0]; exec(src)
from scipy.optimize import minimize
I={}; 
import sys
arm=sys.argv[1] if len(sys.argv)>1 else 'hdb_ctrl'
for l in open(f'stray/in/{arm}.idx'): q=l.split(','); I[(int(q[0]),int(q[3]))]=int(q[1])
V=[]
for l in open(f'stray/{arm}.csv'):
    q=l.split(','); k=(int(q[0]),int(q[1])); v=list(map(float,q[2:7]))
    if k in I and np.isfinite(v).all() and v[4]<5 and v[3]>0: V.append([I[k],*v])
V=np.array(V); run,ke,th,phi,vz,c2=V.T; runs=sorted(set(run)); half=np.array([runs.index(r)%2 for r in run])
def exc(p,k,eb=9.1,dphi=True):
    a,b,c=p[:3]; s=p[3]*np.cos(np.radians(phi[k]))+p[4]*np.sin(np.radians(phi[k])); return Ex(155-eb*(vz[k]-500)/1000,th[k]-a-b*(ke[k]-20)-c*(vz[k]-400)/100-s,ke[k])
base=(ke>10)&(ke<30)&(th>14)&(th<44)
from math import erf
P0=np.array([.65,-.041,0,0,0]) if arm.startswith('hdb') else np.array([.71,-.013,0,0,0])
x0=exc(P0,base); ANCH=np.zeros(len(ke),bool); ANCH[np.where(base)[0]]=(x0>-1.5)&(x0<6.6)   # event list FIXED by the production calibration
BD=[(-1,2.5),(-.15,.1),(-.6,.6),(-1,1),(-1,1),(.15,.8),(0,1),(0,1),(0,1),(5.95,6.35)]
def nll(q,k,mode):
    if any(not lo<=v<=hi for v,(lo,hi) in zip(q,BD)): return 1e9
    p=np.zeros(5); p[:2]=q[:2]
    if mode>=1: p[2]=q[2]
    if mode>=2: p[3:5]=q[3:5]
    s=q[5]; f=q[6:9]; m6=q[9]
    if sum(f)>=1: return 1e9
    x=exc(p,k&ANCH); g=lambda m:np.exp(-.5*((x-m)/s)**2)/s/2.5066
    # flat over a range wider than the list, so an event moved away from a peak always costs likelihood
    d=f[0]*g(0)+f[1]*g(3.368)+f[2]*g(m6)+(1-sum(f))/14.*((x>-4)&(x<10))+1e-9
    return -np.log(d).sum()
def fit(k,mode):
    best=None
    for s0 in (.35,.5):
        for c0 in (0,.1):
            q0=np.array([P0[0],P0[1],c0,0,0,s0,.17,.15,.5,6.15]); r=minimize(nll,q0,args=(k,mode),method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,initial_simplex=q0+np.vstack([np.zeros(10),np.diag([.2,.02,.1,.2,.2,.08,.05,.05,.1,.08])])))
            if best is None or r.fun<best.fun: best=r
    return best.x
def shape(x):   # robust widths of the anchor peaks, counts at 7.5 / 9.5
    w=lambda a,b:((x>=a)&(x<b)).sum(); r=lambda m,h:(np.median(x[abs(x-m)<h]),1.4826*np.median(abs(x[abs(x-m)<h]-np.median(x[abs(x-m)<h]))))
    return "gs %.2f/%.2f 3.37 %.2f/%.2f 6 %.2f/%.2f | v7 %d p7.5 %d v8.75 %d p9.5 %d a %d |"%(*r(0,1.2),*r(3.37,1.),*r(6.2,.8),w(6.9,7.2),w(7.4,8.1),w(8.5,9),w(9.25,10),w(10,10.75))+str(np.histogram(x,32,(5,13))[0])
final=lambda p,k:(ke>10)&(ke<30)&((th-p[0]-p[1]*(ke-20)-p[2]*(vz-400)/100)>15)&((th-p[0]-p[1]*(ke-20)-p[2]*(vz-400)/100)<42)&k
names=["a,b (as now)","+ vz slope","+ vz slope + phi (beam tilt)"]
k=final(P0,base); print("production",k.sum(),shape(exc(P0,k)))
for mode in (0,1,2):
    q=fit(base,mode); p=np.r_[q[:2],q[2] if mode else 0,q[3:5] if mode==2 else [0,0]]; k=final(p,base); print(f"\n{names[mode]}: a {q[0]:.2f} b {q[1]:.3f} c {p[2]:+.3f}/100mm tilt {p[3]:+.2f},{p[4]:+.2f} sigma {q[5]:.3f} m6 {q[9]:.2f} nll {nll(q,base,mode):.1f} anchors {ANCH.sum()} at bound {[i for i,(v,(lo,hi)) in enumerate(zip(q,BD)) if min(v-lo,hi-v)<1e-3*(hi-lo) and not (i==2 and mode<1) and not (i in(3,4) and mode<2)]}\n  all  {k.sum()} {shape(exc(p,k))}")
    X=[]; HO=[]
    for h in (0,1):
        qh=fit(base&(half==h),mode); ph=np.r_[qh[:2],qh[2] if mode else 0,qh[3:5] if mode==2 else [0,0]]; t=final(ph,base&(half!=h)); X.append(exc(ph,t)); HO.append(nll(qh,base&(half!=h),mode)); print(f"    trained half {h}: a {ph[0]:.2f} b {ph[1]:.3f} c {ph[2]:+.3f} tilt {ph[3]:+.2f},{ph[4]:+.2f} sigma(train) {qh[5]:.3f}")
    print('  held-out nll %.1f'%sum(HO)); X=np.concatenate(X); print("  cross-validated",len(X),shape(X))
    open(f'../a1954_Be12_globalfit/csv/data_{arm}_cal{mode}.csv','w').write("ex,th,ke\n"+"".join(f"{x:.4f},30,20\n" for x in X))
