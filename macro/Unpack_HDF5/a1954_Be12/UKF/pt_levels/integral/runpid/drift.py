"""scale k of sqrt(dE/dx) per run by maximum likelihood against the all-run template p(ln ratio | Brho slice); plus IC spectrum per run"""
import numpy as np,glob,re; from scipy.ndimage import gaussian_filter1d
exec(open('runpid.py').read().split("rng=")[0]); R={}
for f in sorted(glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv')): R[int(re.search(r'run_(\d+)',f)[1])]=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2)
B=np.arange(.4,1.51,.1); E=np.arange(-1.2,1.5001,.01); nb=len(B)-1
def sel(d): m=(d[:,1]>B[0])&(d[:,1]<B[-1])&(d[:,0]>0); d=d[m]; return np.digitize(d[:,1],B)-1,np.log(d[:,0]/y(d[:,1],1.00728))
S={r:sel(d) for r,d in R.items()}
def tmpl(sh,skip=None):
    H=np.zeros((nb,len(E)-1))
    for r,(i,u) in S.items():
        if r!=skip: H+=np.histogram2d(i,u-sh.get(r,0),[np.arange(nb+1)-.5,E])[0]
    H=gaussian_filter1d(H,2,axis=1)+.3; return np.log(H/H.sum(1,keepdims=True))
g=np.arange(-.2,.2001,.005)
def fit(i,u,T):
    L=np.array([T[i,np.clip(((u-s-E[0])/.01).astype(int),0,T.shape[1]-1)].sum() for s in g]); j=int(np.clip(L.argmax(),3,len(g)-4)); c=np.polyfit(g[j-3:j+4],L[j-3:j+4],2); return -c[1]/2/c[0],1/np.sqrt(max(-2*c[0],1e-9))
sh={}
for it in range(3): T=tmpl(sh); sh={r:fit(*S[r],T)[0] for r in S}
rng=np.random.default_rng(2); out=[]; ib=np.arange(0,2001,100)
print(' run   scale(err)   tracks | IC median(300-1500)  frac 500-800 | IC hist 0-2000 step 100')
for r in S:
    T=tmpl(sh,r); k,e=fit(*S[r],T); i,u=S[r]; bs=np.std([fit(i[q],u[q],T)[0] for q in (rng.integers(0,len(u),len(u)) for _ in range(12))]); ic=R[r][:,6]; w=ic[(ic>300)&(ic<1500)]
    out.append([r,np.exp(k),max(bs,e),len(u),np.median(w) if len(w) else np.nan,((ic>500)&(ic<800)).mean()]); print(f'{r:4d}  {np.exp(k):.3f}({max(bs,e):.3f}) {len(u):6d} | {out[-1][4]:6.0f}  {out[-1][5]:.3f} |',*np.histogram(ic,ib)[0])
o=np.array(out); np.savetxt('drift.txt',np.nan_to_num(o,nan=-1),fmt='%.4f'); v,e=o[:,1],o[:,2]; w=1/e**2; mu=(v*w).sum()/w.sum()
print(f'scale rms {v.std():.4f} median err {np.median(e):.4f} min {v.min():.3f} max {v.max():.3f} chi2/dof {(((v-mu)/e)**2).sum():.0f}/{len(v)-1}')
for n,a,b in (('142-159',142,159),('162-169',162,169),('170-176',170,176),('195-210',195,210),('211-224',211,224)): m=(o[:,0]>=a)&(o[:,0]<=b); print(n,'median scale %.3f rms %.3f'%(np.median(v[m]),v[m].std()))
