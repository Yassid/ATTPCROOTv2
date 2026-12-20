"""Simulated triton sqrt(dE/dx) (trace integral) vs the data triton band: scale that puts the simulation in data units."""
import glob, numpy as np, uproot
C,U,me=299.792458,931.494,.510999
def y(b): p=b*C; be=p/np.hypot(p,3.0155007*U); G=1/np.sqrt(1-be**2); return np.sqrt(1/be**2*np.maximum(np.log(2*me*1e6*be**2*G**2/19.2)-be**2,.3))
s=[]
for f in glob.glob('/home/yassid/a1954_Be12_sim_int/calib/*_gate.root'):
    t=uproot.open(f)['trk'].arrays(['sqrtdedx','brho','valid','ftriton','nlab'],library='np'); m=(t['valid']>0)&(t['ftriton']>=.6)&(t['nlab']>=4)&(t['brho']>1.4)&(t['brho']<2.2); s.append(t['sqrtdedx'][m]/y(t['brho'][m]))
s=np.concatenate(s)
D=np.loadtxt('/home/yassid/a1954_Be12_reco_int/ana/../all_int_mult.csv',delimiter=',',skiprows=1)
import json
from matplotlib.path import Path
g=Path(json.load(open('/home/yassid/a1954_Be12_reco_int/triton_12Be_int.json'))['vertices']); th=180-D[:,3]
m=(D[:,6]>=500)&(D[:,6]<=800)&(th>10)&(th<42)&(D[:,1]>1.4)&(D[:,1]<2.2)&g.contains_points(D[:,:2]); d=D[m,0]/y(D[m,1])
ks,kd=np.median(s),np.median(d); print(f"sim truth tritons Brho 1.4-2.2: n {len(s)} median {ks:.4f} (16-84 {np.percentile(s,16):.3f}-{np.percentile(s,84):.3f})")
print(f"data in-gate tracks Brho 1.4-2.2: n {len(d)} median {kd:.4f} (16-84 {np.percentile(d,16):.3f}-{np.percentile(d,84):.3f})"); print(f"xScale = {kd/ks:.4f}")
open('/home/yassid/a1954_Be12_sim_int/xscale.txt','w').write(f"{kd/ks:.4f}\n")
