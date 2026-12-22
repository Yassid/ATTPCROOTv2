"""2x2 swap: point cloud (ATTPCROOT hits / Spyral cloud) x clustering, scored on the Spyral triton cluster.
Frames: x,y identical; z_attpc = 1000 - z_spyral."""
import h5py, numpy as np, polars as pl, glob, sys, collections, multiprocessing as mp
from scipy.spatial import cKDTree
import sklearn.cluster as skc
sys.path.insert(0,'/home/yassid/Spyral'); 
from spyral.core.point_cloud import PointCloud
from spyral.core.clusterize import form_clusters, clean_clusters, join_clusters, cleanup_clusters
from spyral import ClusterParameters, HdbscanParameters, OverlapJoinParameters
CP=ClusterParameters(min_cloud_size=50, hdbscan_parameters=HdbscanParameters(min_points=3, min_size_scale_factor=0.05, min_size_lower_cutoff=10, cluster_selection_epsilon=10.0),
    tripclust_parameters=None, overlap_join=OverlapJoinParameters(circle_overlap_ratio=0.25, min_cluster_size_join=15), continuity_join=None, direction_threshold=0.5, outlier_scale_factor=0.05)
W='/home/yassid/spyral_be12/workspace/'
def spyral_full(data8, ev):
    pc=PointCloud(ev, data8); 
    cl,lab=form_clusters(pc,CP); cl,lab=clean_clusters(cl,CP,lab); cl,lab=join_clusters(cl,CP,lab); cl,_=cleanup_clusters(cl,CP,lab)
    out=np.full(len(data8),-1)
    t=cKDTree(data8[:,:3])
    for k,c in enumerate(cl):
        cc=getattr(c,"data",None); cc=c.point_cloud.data if cc is None else cc; d,i=t.query(cc[:,:3]); out[i[d<1e-3]]=k
    return out
def spyE(p,e):
    try: return spyral_full(p.copy(),e)
    except ValueError: return np.full(len(p),-1)
def sk(xyz, mcs, ms, eps, zs):
    if len(xyz)<max(mcs,2): return np.full(len(xyz),-1)
    d=xyz.copy(); d[:,2]*=zs
    return skc.HDBSCAN(min_cluster_size=mcs,min_samples=ms,cluster_selection_epsilon=eps).fit(d).labels_
def score(lab, tri):
    """completeness = largest share of triton points in one cluster; purity = triton share of that cluster"""
    if tri.sum()==0: return (np.nan,np.nan)
    L=lab[tri]; L=L[L>=0]
    if len(L)==0: return (0.,0.)
    k,n=collections.Counter(L).most_common(1)[0]
    return (n/tri.sum(), n/(lab==k).sum())
def one(job):
    r,e,cat,ke,th,ci,att=job
    try:
        p=h5py.File(f'{W}Pointcloud/run_{r:04d}.h5')['cloud'][f'cloud_{e}'][:]
        tc=h5py.File(f'{W}Cluster/run_{r:04d}.h5')['cluster'][f'event_{e}'][f'cluster_{ci}']['cloud'][:]
    except KeyError: return None
    p=p[np.argsort(p[:,2])]
    triS=cKDTree(tc[:,:3]).query(p[:,:3])[0]<0.5                       # triton points in the Spyral cloud
    a=att.copy(); zs=1000-a[:,2]                                         # ATTPCROOT hits in the Spyral frame
    A=np.c_[a[:,0],a[:,1],zs]
    tS=cKDTree(tc[:,:2]); d,i=tS.query(A[:,:2],k=4,distance_upper_bound=1.5)
    triA=np.array([any(dd<1.5 and abs(tc[ii,2]-A[j,2])<8 for dd,ii in zip(d[j],i[j]) if np.isfinite(dd)) for j in range(len(A))])
    o=np.argsort(A[:,2]); A8=np.zeros((len(A),8)); A8[:,:3]=A; A8[:,3]=a[:,4]; A8[:,4]=a[:,4]; A8[:,7]=0.5; A8[:,6]=0
    A8s=A8[o].copy(); A8s[:,2]+=1e-4*np.arange(len(A8s))
    labA=np.full(len(A),-1)
    try: labA[o]=spyral_full(A8s,e)
    except ValueError: pass
    res={'n_att':len(A),'n_spy':len(p),'tri_att':int(triA.sum()),'tri_spy':int(triS.sum()),
     'A prod (ATTPCROOT finder, ATTPCROOT hits)':score(a[:,3].astype(int),triA),
     'B sklearn ATTPCROOT params, ATTPCROOT hits':score(sk(A,20,8,10,1.0),triA),
     'C as B with z x0.584':score(sk(A,20,8,10,0.584),triA),
     'G Spyral HDBSCAN params no z-scale, ATTPCROOT hits':score(sk(A,max(10,int(.05*len(A))),3,10,1.0),triA),
     'H Spyral HDBSCAN params + z-scale, ATTPCROOT hits':score(sk(A,max(10,int(.05*len(A))),3,10,0.584),triA),
     'D Spyral full chain, ATTPCROOT hits':score(labA,triA),
     'E Spyral full chain, Spyral cloud':score(spyE(p,e),triS),
     'F sklearn ATTPCROOT params, Spyral cloud':score(sk(p[:,:3],20,8,10,1.0),triS),
     'I as F with z x0.584':score(sk(p[:,:3],20,8,10,0.584),triS)}
    return (r,e,cat,ke,th,res)
if __name__=='__main__':
    Rn=set(range(142,160))|set(range(162,177))|set(range(195,225))
    S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob(W+"InterpSolver/run_*_3H.parquet"))) if d.width>0]).filter(pl.col("orig_run").is_in(list(Rn)))
    H=np.loadtxt('hits_attpc.txt'); hh=collections.defaultdict(list)
    for row in H: hh[(int(row[0]),int(row[1]))].append(row[2:])
    jobs=[]
    for l in open('events.txt'):
        f=l.split(); r,e=int(f[0]),int(f[1]); ke,th=float(f[3]),float(f[4])
        s=S.filter((pl.col('orig_run')==r)&(pl.col('event')==e))
        if len(s)==0: continue
        j=np.argmin(abs(s['ke'].to_numpy()-ke)+abs(s['polar'].to_numpy()*57.29578-th)); ci=int(s['cluster_index'][int(j)])
        if (r,e) not in hh: continue
        h=np.array(hh[(r,e)]); jobs.append((r,e,f[2],ke,th,ci,np.c_[h[:,1],h[:,2],h[:,3],h[:,0],h[:,4]]))
    with mp.get_context('fork').Pool(8) as P: out=[x for x in P.map(one,jobs) if x]
    import pickle; pickle.dump(out,open('swap.pkl','wb'))
    keys=[k for k in out[0][5] if k[0].isupper() and k[1]==' ']
    for cat in ('lost_finder','control'):
        o=[x for x in out if x[2]==cat]
        print(f"\n== {cat}: {len(o)} events. median hits ATTPCROOT {np.median([x[5]['n_att'] for x in o]):.0f}, Spyral {np.median([x[5]['n_spy'] for x in o]):.0f}; triton points ATTPCROOT {np.median([x[5]['tri_att'] for x in o]):.0f}, Spyral {np.median([x[5]['tri_spy'] for x in o]):.0f}")
        print(f"{'clustering':55s} {'recovered':>9s} {'compl.':>7s} {'purity':>7s}")
        for k in keys:
            v=np.array([x[5][k] for x in o],float); ok=np.isfinite(v[:,0])
            rec=((v[ok,0]>=.6)&(v[ok,1]>=.6)).mean()
            print(f"{k:55s} {rec*100:8.0f}% {np.median(v[ok,0]):7.2f} {np.median(v[ok,1]):7.2f}")
