"""forward tag and probe: Spyral tritons (KE 4-30, lab 4-42, one IC peak 500-800, z not railed, >= 40 cluster points) with theta_cm < 26, found by ATTPCROOT+GENFIT?  Sim: same with truth as tag."""
import sys,glob,os,numpy as np,polars as pl,h5py,uproot; sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); from mkcsv import Ex
exec('U=931.494\ndef tc'+open('../exc75/diag.py').read().split('def tc')[1].split('\nC=tc')[0])
W='/home/yassid/spyral_be12/workspace/'; R=set(range(142,160))|set(range(162,177))|set(range(195,225)); D={}
for f in glob.glob('/home/yassid/spyral_be12/fallback/maps/s1_*.csv'):
    if os.path.getsize(f):
        for r,e,ke,th,vz in np.loadtxt(f,delimiter=',',ndmin=2).reshape(-1,5): D.setdefault((int(r),int(e)),[]).append((ke,th))
T=[]; rail=0
for f in sorted(glob.glob(W+'InterpSolver/run_*_3H.parquet')):
    s=pl.read_parquet(f)
    if s.width==0: continue
    r=f.split('run_')[1][:4]; e=pl.read_parquet(f'{W}Estimation/run_{r}.parquet').select('event','cluster_index','ic_amplitude','ic_multiplicity'); s=s.join(e,on=['event','cluster_index'],how='left').filter(pl.col('orig_run').is_in(list(R)))
    if not len(s): continue
    H=None
    for q in s.iter_rows(named=True):
        ke,th=q['ke'],q['polar']*57.29578
        if not(4<ke<30 and 4<th<42) or not(500<=(q['ic_amplitude'] or 0)<=800 and q['ic_multiplicity']==1): continue
        c=tc(th,ke)
        if c>26: continue
        if q['vertex_z']==0: rail+=1; continue
        H=H or h5py.File(f'{W}Cluster/run_{r}.h5')['cluster']; n=len(H[f"event_{q['event']}"][f"cluster_{q['cluster_index']}"]['cloud'])
        if n<40: continue
        T.append((c,Ex(155-9.1*(q['vertex_z']*1000+173.9-616.1)/1000,th,ke),ke,th,any(abs(k/ke-1)<.2 and abs(h-th)<4 for k,h in D.get((q['orig_run'],q['event']),[])),(q['orig_run'],q['event']) in D))
T=np.array(T,float); print('tags',len(T),'railed (not used)',rail); np.savetxt('tagfwd.txt',T,fmt='%.3f')
def sim(e,u,v,k):
    a=uproot.open(f'/home/yassid/a1954_Be12_sim_fwd/ana/{e}_genfit.root')['ev'].arrays(library='np'); s=(a['thcmT']>=u)&(a['thcmT']<v)&(a['keT']>k)&(a['thT']>4)&(a['thT']<42); g=(a['fit']>=1)&(a['c2']<=5)&(abs(a['ke']/a['keT']-1)<.2)&(abs(a['th']-a['thT'])<4); return s.sum(),(s&g).sum()/max(s.sum(),1)
for k in (4,6):
    for l,a,b,ns in (('Ex<1.5',-2,1.5,['EX00000']),('3.37',2,4.7,['EX03368']),('5-6.9',5,6.9,['EX06000']),('7-8.3',7,8.3,['EX07371','EX07542']),('8.5-12',8.5,12,['EX09560','EX11000'])):
        for u,v in ((5,10),(10,15),(15,20),(20,26)):
            m=(T[:,1]>a)&(T[:,1]<b)&(T[:,0]>=u)&(T[:,0]<v)&(T[:,2]>k); n=m.sum()
            try: q=np.mean([sim(e,u,v,k)[1] for e in ns])
            except Exception: q=np.nan
            print(f'KE>{k} Ex {l:7s} cm {u:2d}-{v}: tags {n:3d} found {T[m,4].mean() if n else np.nan:.2f} | sim (all truth tritons) {q:.2f}')
