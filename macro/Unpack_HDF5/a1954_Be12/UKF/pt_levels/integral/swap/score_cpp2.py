import numpy as np, pickle, collections, h5py, polars as pl, glob
from scipy.spatial import cKDTree
H=np.loadtxt('hits_attpc.txt'); Lb=np.loadtxt('labels_cpp2.txt',dtype=int)
assert (H[:,0]==Lb[:,0]).all() and (H[:,1]==Lb[:,1]).all()
V=["C++ mover (production)","C++ mover, single cluster OFF","C++ none, single cluster OFF","C++ mover, eps 0","C++ mover, single OFF, eps 0","C++ none"]
W='/home/yassid/spyral_be12/workspace/'
Rn=set(range(142,160))|set(range(162,177))|set(range(195,225))
S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob(W+"InterpSolver/run_*_3H.parquet"))) if d.width>0]).filter(pl.col("orig_run").is_in(list(Rn)))
idx=collections.defaultdict(list)
for k,(r,e) in enumerate(H[:,:2].astype(int)): idx[(r,e)].append(k)
def score(lab,tri):
    if tri.sum()==0: return (np.nan,np.nan)
    L=lab[tri]; L=L[L>=0]
    if len(L)==0: return (0.,0.)
    k,n=collections.Counter(L).most_common(1)[0]; return (n/tri.sum(), n/(lab==k).sum())
res=collections.defaultdict(lambda: collections.defaultdict(list)); same=[]
for l in open('events.txt'):
    f=l.split(); r,e,cat=int(f[0]),int(f[1]),f[2]; ke,th=float(f[3]),float(f[4])
    if cat not in ('lost_finder','control') or (r,e) not in idx: continue
    s=S.filter((pl.col('orig_run')==r)&(pl.col('event')==e))
    if len(s)==0: continue
    ci=int(s['cluster_index'][int(np.argmin(abs(s['ke'].to_numpy()-ke)+abs(s['polar'].to_numpy()*57.29578-th)))])
    try: tc=h5py.File(f'{W}Cluster/run_{r:04d}.h5')['cluster'][f'event_{e}'][f'cluster_{ci}']['cloud'][:]
    except KeyError: continue
    ii=idx[(r,e)]; h=H[ii]; A=np.c_[h[:,3],h[:,4],1000-h[:,5]]
    d,i=cKDTree(tc[:,:2]).query(A[:,:2],k=4,distance_upper_bound=1.5)
    tri=np.array([any(dd<1.5 and abs(tc[jj,2]-A[j,2])<8 for dd,jj in zip(d[j],i[j]) if np.isfinite(dd)) for j in range(len(A))])
    res[cat]['A production labels'].append(score(h[:,2].astype(int),tri))
    for v in range(len(V)): res[cat][V[v]].append(score(Lb[ii,2+v],tri))
    same.append(np.array_equal(np.unique(h[:,2]).size, np.unique(Lb[ii,2]).size))
print("sanity: C++ mover gives same number of clusters as production in",np.mean(same)*100,"% of events")
for cat in ('lost_finder','control'):
    print(f"\n== {cat}: {len(res[cat]['A production labels'])} events")
    for k,v in res[cat].items():
        v=np.array(v,float); ok=np.isfinite(v[:,0]); print(f"{k:34s} recovered {((v[ok,0]>=.6)&(v[ok,1]>=.6)).mean()*100:4.0f}%  compl {np.median(v[ok,0]):.2f}  purity {np.median(v[ok,1]):.2f}")
