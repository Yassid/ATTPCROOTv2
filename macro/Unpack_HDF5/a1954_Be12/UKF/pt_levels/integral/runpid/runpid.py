"""band position per run: sqrt(dE/dx)/expected line (1 = nominal), protons and deuterons (all beams / 12Be IC), and the v2-gated tritons"""
import numpy as np,glob,re,json; from matplotlib.path import Path
U=931.494
def y(b,m,C=299.792458,me=.510999): p=b*C; be=p/np.hypot(p,m*U); G=1/np.sqrt(1-be**2); return np.sqrt(1/be**2*np.maximum(np.log(2*me*1e6*be**2*G**2/19.2)-be**2,.3))*.8923
rng=np.random.default_rng(1)
def peak(r,c0,w=.18):   # iterated median in a window that follows the peak
    c=c0
    for _ in range(15): s=r[abs(r-c)<w]; c=np.median(s) if len(s) else np.nan
    return c,len(s)
def pk(r,c0,w=.18):
    c,n=peak(r,c0,w); e=np.std([peak(rng.choice(r,len(r)),c0,w)[0] for _ in range(30)]) if n>20 else np.nan; return c,e,n
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); O=[]; A=[]
for f in sorted(glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv')):
    d=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2); run=int(re.search(r'run_(\d+)',f)[1]); d=d[(d[:,1]>.4)&(d[:,1]<2)]; b,x=d[:,1],d[:,0]; ic=(d[:,6]>500)&(d[:,6]<800); A.append(np.c_[np.full(len(d),run),x,b,ic])
    p=(b>.5)&(b<.9); D=(b>.9)&(b<1.4); t=ic&G.contains_points(d[:,:2])&(b>.8)&(b<1.5)
    P=pk(x[p]/y(b[p],1.00728),1.); Q=pk(x[D]/y(b[D],2.01355),1.); PI=pk(x[p&ic]/y(b[p&ic],1.00728),1.) if (p&ic).sum()>30 else (np.nan,)*3
    tr=x[t]/y(b[t],3.0155); O.append([run,*P,*Q,*PI,np.median(tr) if len(tr)>5 else np.nan,1.25*tr.std()/np.sqrt(max(len(tr),1)) if len(tr)>5 else np.nan,len(tr)])
O=np.array(O); np.savetxt('runpid.txt',np.nan_to_num(O,nan=-1),fmt='%.4f'); A=np.concatenate(A)
for m,lo,hi in ((1.00728,.5,.9),(2.01355,.9,1.4)):
    k=(A[:,2]>lo)&(A[:,2]<hi); print('mass',m,'ratio hist .5-1.6 step .05',np.histogram(A[k,1]/y(A[k,2],m),np.arange(.5,1.61,.05))[0])
print(' run   proton          n | deuteron        n | proton 12Be IC   n | tritons v2      n')
for o in O: print(f'{o[0]:4.0f}  {o[1]:.3f}({o[2]:.3f}) {o[3]:5.0f} | {o[4]:.3f}({o[5]:.3f}) {o[6]:5.0f} | {o[7]:.3f}({o[8]:.3f}) {o[9]:4.0f} | {o[10]:.3f}({o[11]:.3f}) {o[12]:3.0f}')
for n,i in (('proton',1),('deuteron',4),('proton IC',7),('triton',10)):
    v,e=O[:,i],O[:,i+1]; k=np.isfinite(v)&np.isfinite(e)&(e>0); v,e=v[k],e[k]; w=1/e**2; mu=(v*w).sum()/w.sum(); c=((v-mu)**2*w).sum(); print(f'{n:10s} runs {k.sum()} median {np.median(v):.3f} rms {v.std():.3f} min {v.min():.3f} max {v.max():.3f} chi2/dof {c:.0f}/{k.sum()-1} intrinsic {np.sqrt(max(v.var()-np.median(e)**2,0)):.3f}')
