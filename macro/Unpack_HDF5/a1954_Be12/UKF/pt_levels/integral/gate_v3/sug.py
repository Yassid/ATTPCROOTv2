import numpy as np,glob,json,uproot; from matplotlib.path import Path
from scipy.optimize import curve_fit
U=931.494; MT=3.0155007*U
def y(b): C,me=299.792458,.510999; p=b*C; be=p/np.hypot(p,MT); G=1/np.sqrt(1-be**2); return np.sqrt(1/be**2*np.maximum(np.log(2*me*1e6*be**2*G**2/19.2)-be**2,.3))
D=np.concatenate([np.loadtxt(f,delimiter=',',skiprows=1) for f in glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv')])
th=180-D[:,3]; D=D[(D[:,6]>500)&(D[:,6]<800)&(th>10)&(th<42)&(D[:,1]>.4)&(D[:,1]<2)]; r=D[:,0]/y(D[:,1])/.8923; b=D[:,1]
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); S=[]
for e in ('emb','fb'):
  s=[]
  for f in glob.glob(f'/home/yassid/a1954_Be12_sim_{e}/gated/*_gate.root'):
    t=uproot.open(f)['trk'].arrays(library='np'); p=180-t['polar']; m=(t['valid']>0)&(t['ftriton']>.6)&(p>10)&(p<42); s.append(np.c_[t['brho'][m],.9883*t['sqrtdedx'][m]/y(t['brho'][m])/.8923])
  S.append(np.concatenate(s))
print('tracks',len(b)); B=np.arange(.3,1.9001,.08); print('ratio bins from .30 step .08')
for lo,hi in ((.6,.7),(.7,.8),(.8,.9),(.9,1.),(1.,1.1),(1.1,1.2),(1.2,1.3),(1.3,1.4),(1.4,1.55),(1.55,1.75)):
    m=(b>lo)&(b<hi); c=(lo+hi)/2; xs=[x for x in np.arange(3,70,.05) if G.contains_point((x,c))]
    print(f'{lo:.2f}-{hi:.2f} v2 {min(xs)/y(c)/.8923:.2f}-{max(xs)/y(c)/.8923:.2f} data',np.histogram(r[m],B)[0]); 
    for n,s in zip(('emb','plain'),S):
        q=s[(s[:,0]>lo)&(s[:,0]<hi),1]
        if len(q)>30: print(f'      sim {n:5s} n {len(q)} pct 2.5,5,16,50,84,95,97.5',np.percentile(q,[2.5,5,16,50,84,95,97.5]).round(2))
