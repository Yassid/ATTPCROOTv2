"""events for disp3.C: rows = fig col method(0 prev,1 new,2 Spyral) x y z colour(-1 unclustered, 0 = cluster holding the triton, 1.. others). Events drawn at random (seed 3): 3 lost+recovered, 1 lost+not recovered."""
import numpy as np, collections, glob, h5py, polars as pl, random
from scipy.spatial import cKDTree
W='/home/yassid/spyral_be12/workspace/'
H=np.loadtxt('../swap/hits_attpc.txt'); idx=collections.defaultdict(list)
for k,(r,e) in enumerate(H[:,:2].astype(int)): idx[(r,e)].append(k)
lab=collections.defaultdict(list)
for f in glob.glob('out/data_*.lab'):
    for l in open(f): a=list(map(int,l.split())); lab[(a[0],a[1])].append(a[2:])
S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob(W+"InterpSolver/run_*_3H.parquet"))) if d.width>0])
def get(k,ke,th):
    s=S.filter((pl.col('orig_run')==k[0])&(pl.col('event')==k[1]))
    if not len(s) or k not in idx: return None
    ci=int(s['cluster_index'][int(np.argmin(abs(s['ke'].to_numpy()-ke)+abs(s['polar'].to_numpy()*57.29578-th)))])
    g=h5py.File(f'{W}Cluster/run_{k[0]:04d}.h5')['cluster'][f'event_{k[1]}']; C={int(n.split('_')[1]):g[n]['cloud'][:] for n in g if n.startswith('cluster_')}
    if ci not in C: return None
    h=H[idx[k]]; A=np.c_[h[:,3],h[:,4],1000-h[:,5]]; tc=C[ci]; d,i=cKDTree(tc[:,:2]).query(A[:,:2],k=4,distance_upper_bound=1.5)
    tri=np.array([any(a<1.5 and abs(tc[j,2]-A[q,2])<8 for a,j in zip(d[q],i[q]) if np.isfinite(a)) for q in range(len(A))]); return h,tri,C,ci
def main(L,tri):
    x=L[tri]; x=x[x>=0]
    if not len(x): return None,False
    k,n=collections.Counter(x).most_common(1)[0]; return k,n/tri.sum()>=.6 and n/(L==k).sum()>=.6
ev=[l.split() for l in open('../swap/events.txt') if 'lost_finder' in l]; random.Random(3).shuffle(ev); want=[True,True,True,False]; o=open('disp3.txt','w'); n=0
for f in ev:
    if not want: break
    k=(int(f[0]),int(f[1])); q=get(k,float(f[3]),float(f[4]))
    if q is None: continue
    h,tri,C,ci=q
    if tri.sum()<20: continue
    L=np.array(lab[k]); a,oka=main(L[:,0],tri); b,okb=main(L[:,1],tri)
    if oka or okb!=want[0]: continue
    want.pop(0); print(k,'KE',f[3],'theta',f[4],'recovered',okb,'clusters prev/new/Spyral',len(set(L[:,0])-{-1}),len(set(L[:,1])-{-1}),len(C))
    for m,(x,key) in enumerate(((L[:,0],a),(L[:,1],b))):
        oth={v:i+1 for i,v in enumerate(sorted(set(x)-{-1,key}))}
        for p,v in zip(h,x): o.write(f"{n} {k[0]} {k[1]} {m} {p[3]} {p[4]} {p[5]} {-1 if v<0 else 0 if v==key else oth[v]}\n")
    for p in h: o.write(f"{n} {k[0]} {k[1]} 2 {p[3]} {p[4]} {p[5]} -1\n")
    oth={v:i+1 for i,v in enumerate(sorted(set(C)-{ci}))}
    for v,c in C.items():
        for p in c: o.write(f"{n} {k[0]} {k[1]} 2 {p[0]} {p[1]} {1000-p[2]} {0 if v==ci else oth[v]}\n")
    n+=1
