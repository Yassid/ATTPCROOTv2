"""Spyral-tagged (p,t) events (independent finder): cuts KE 8-32, theta 8-45, vz>=90, IC 500-800 single, no railed vertex. Dumps triton cluster points."""
import sys,glob,h5py,numpy as np,polars as pl
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); from mkcsv import Ex
from matplotlib.path import Path; import json
W='/home/yassid/spyral_be12/workspace/'; R=set(range(142,160))|set(range(162,177))|set(range(195,225)); n=0; hit={}
for f in sorted(glob.glob(W+'InterpSolver/run_*_3H.parquet')):
    s=pl.read_parquet(f)
    if s.width==0: continue
    r=f.split('run_')[1][:4]; e=pl.read_parquet(f'{W}Estimation/run_{r}.parquet').select('event','cluster_index','ic_amplitude','ic_multiplicity')
    s=s.join(e,on=['event','cluster_index'],how='left').filter(pl.col('orig_run').is_in(list(R)))
    if not len(s): continue
    H=h5py.File(f'{W}Cluster/run_{r}.h5')['cluster']
    for q in s.iter_rows(named=True):
        ke,th,vz=q['ke'],q['polar']*57.29578,q['vertex_z']*1000+173.9
        if q['vertex_z']==0 or not(8<ke<32 and 8<th<45 and vz>=90): continue
        if not(500<=(q['ic_amplitude'] or 0)<=800 and q['ic_multiplicity']==1): continue
        x=Ex(155-9.1*(vz-616.1)/1000,th,ke); c=H[f"event_{q['event']}"][f"cluster_{q['cluster_index']}"]['cloud'][:]; run=q['orig_run']
        hit.setdefault(run,[]).append(f"{q['event']} {x:.3f} {ke:.2f} {th:.2f} {vz-116.1:.1f} {len(c)}\n"+''.join(f"{p[0]:.2f} {p[1]:.2f} {1000-p[2]:.2f}\n" for p in c)); n+=1
for r,l in hit.items(): open(f'hostsB/sel_{r}.txt','w').write(''.join(l))
print('Spyral hosts',n)
