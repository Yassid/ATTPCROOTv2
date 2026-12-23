import numpy as np, glob, collections, pickle, h5py, polars as pl
from scipy.spatial import cKDTree
def load(fs):
    E={}
    for f in fs:
        for l in open(f):
            a=l.split(); k=(int(a[0]),int(a[1])); d=E.setdefault(k,{0:[],1:[],2:[],'N':int(a[-2]),'T':int(a[-1])}); v=int(a[2])
            if int(a[3])>=0: d[v].append(dict(id=int(a[3]),n=int(a[4]),val=int(a[5]),pol=float(a[8]),g=int(a[9]),nt=int(a[10]),nl=int(a[11])))
    return E
def cov(d,v): return sum(t['n'] for t in d[v])/max(d['N'],1)
nval=lambda d,v: sum(t['val'] for t in d[v])
ng=lambda d,v: sum(t['g'] for t in d[v])
R={ # rule -> use ON?
 'production file':None,'ON':lambda d:True,'OFF':lambda d:False,
 'FB no cluster':lambda d:len(d[1])==0,
 'FB no cluster >=30 hits':lambda d:max([t['n'] for t in d[1]] or [0])<30,
 'FB no valid PID':lambda d:nval(d,1)==0,
 'FB clustered <50% hits':lambda d:cov(d,1)<.5,
 'FB clustered <70% hits':lambda d:cov(d,1)<.7,
 'FB clustered <80% hits':lambda d:cov(d,1)<.8,
 'FB no valid or <50%':lambda d:nval(d,1)==0 or cov(d,1)<.5,
 'FB ON has one cluster & OFF<70%':lambda d:len(d[0])==1 and cov(d,1)<.7,
 'FB none in triton gate':lambda d:ng(d,1)==0,
}
pick=lambda d,r: 2 if R[r] is None else (0 if R[r](d) else 1)
isT=lambda t: t['nl']>=4 and t['nt']>=.6*t['nl']
if __name__=='__main__':
    print('SIM: truth triton tracks found | in gate | events with a gated triton | non-triton gated | fallback used %')
    for s in ['pt_gs_c0','pt_ex3368_c0','EX06000','EX07542','EX09560']:
        E=load([f'out/sim_{s}.trk']); print('==',s,len(E),'events')
        for r in R:
            c=[d[pick(d,r)] for d in E.values()]
            print(f"  {r:34s} {sum(isT(t) for x in c for t in x):5d} {sum(isT(t) and t['g'] for x in c for t in x):5d} {sum(any(isT(t) and t['g'] for t in x) for x in c):5d} {sum(t['g'] and not isT(t) for x in c for t in x):4d}  {100*np.mean([pick(d,r)==0 for d in E.values()]):.0f}")
    # data
    D=load(sorted(glob.glob('out/data_*.trk'))); lab=collections.defaultdict(list)
    for f in sorted(glob.glob('out/data_*.lab')):
        for l in open(f): a=list(map(int,l.split())); lab[(a[0],a[1])].append(a[2:])
    H=np.loadtxt('../swap/hits_attpc.txt'); idx=collections.defaultdict(list)
    for k,(r,e) in enumerate(H[:,:2].astype(int)): idx[(r,e)].append(k)
    W='/home/yassid/spyral_be12/workspace/'; Rn=[k for k in range(142,225)]
    S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob(W+"InterpSolver/run_*_3H.parquet"))) if d.width>0]).filter(pl.col("orig_run").is_in(Rn))
    def sc(L,tri):
        if tri.sum()==0: return None
        x=L[tri]; x=x[x>=0]
        if len(x)==0: return False
        k,n=collections.Counter(x).most_common(1)[0]; return n/tri.sum()>=.6 and n/(L==k).sum()>=.6
    out=collections.defaultdict(list)
    for l in open('../swap/events.txt'):
        f=l.split(); k=(int(f[0]),int(f[1]))
        if k not in idx or k not in D: continue
        s=S.filter((pl.col('orig_run')==k[0])&(pl.col('event')==k[1])); rec=None
        if len(s) and f[2] in('lost_finder','control'):
            ci=int(s['cluster_index'][int(np.argmin(abs(s['ke'].to_numpy()-float(f[3]))+abs(s['polar'].to_numpy()*57.29578-float(f[4]))))])
            try:
                tc=h5py.File(f'{W}Cluster/run_{k[0]:04d}.h5')['cluster'][f'event_{k[1]}'][f'cluster_{ci}']['cloud'][:]
                h=H[idx[k]]; A=np.c_[h[:,3],h[:,4],1000-h[:,5]]; dd,ii=cKDTree(tc[:,:2]).query(A[:,:2],k=4,distance_upper_bound=1.5)
                tri=np.array([any(a<1.5 and abs(tc[j,2]-A[q,2])<8 for a,j in zip(dd[q],ii[q]) if np.isfinite(a)) for q in range(len(A))])
                L=np.array(lab[k]); assert len(L)==len(h); rec={2:sc(h[:,2].astype(int),tri),0:sc(L[:,0],tri),1:sc(L[:,1],tri)}
            except KeyError: pass
        out[f[2]].append((k,D[k],rec,float(f[4])))
    pickle.dump(dict(out),open('data.pkl','wb'))
    print('\nDATA: % Spyral triton recovered (>=60% compl & purity) | events with a gated track | same, polar within 5 deg of Spyral | fallback used %')
    for c,x in out.items():
        print('==',c,len(x))
        for r in R:
            q=[z[2][pick(z[1],r)] for z in x if z[2] and z[2][0] is not None]
            print(f"  {r:34s} {100*np.mean(q) if q else float('nan'):5.1f} {sum(any(t['g'] for t in z[1][pick(z[1],r)]) for z in x):4d} {sum(any(t['g'] and abs(t['pol']-z[3])<5 for t in z[1][pick(z[1],r)]) for z in x):4d}  {100*np.mean([pick(z[1],r)==0 for z in x]):.0f}")
