"""new baseline (reco_s1) and old (reco_int) in-cut tritons vs Spyral, by RAW event. Spyral: any triton-gated solved track in the event (KE>5), railed ones flagged."""
import sys,os,glob,numpy as np,polars as pl
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); from mkcsv import Ex
W='/home/yassid/spyral_be12/workspace/'
S={}
for f in sorted(glob.glob(W+'InterpSolver/run_*_3H.parquet')):
    s=pl.read_parquet(f)
    if s.width==0: continue
    for q in s.iter_rows(named=True): S.setdefault((q['orig_run'],q['event']),[]).append((q['ke'],q['polar']*57.29578,q['vertex_z']))
runsS={k[0] for k in S}
def get(m):
    d=np.concatenate([np.loadtxt(f,delimiter=',',ndmin=2).reshape(-1,5) for f in sorted(glob.glob(f'/home/yassid/spyral_be12/fallback/maps/{m}_*.csv')) if os.path.getsize(f)]); d=d[(d[:,4]>=116.1)&(d[:,2]>0)]
    th=d[:,3]-.65+.041*(d[:,2]-20); x=np.c_[Ex(155-9.1*(d[:,4]-616.1)/1000,th,d[:,2]),th,d[:,2]]; c=(x[:,1]>10)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30); return x[c],[(int(a),int(b)) for a,b in d[c,:2]],d[c]
xo,ko,_=get('int'); xn,kn,dn=get('s1'); old=set(ko)
W2=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12),("all",-2,14)]
def st(k,x):
    if k[0] not in runsS: return 'norun'
    if k not in S: return 'noevent'
    b=min(S[k],key=lambda s:abs(s[0]/x[2]-1)+abs(s[1]-x[1])/10); ok=abs(b[0]/x[2]-1)<.15 and abs(b[1]-x[1])<3
    return 'agree' if ok and b[2]!=0 else 'agree(railed)' if ok else 'differs'
R=[st(k,x) for k,x in zip(kn,xn)]; isn=np.array([k not in old for k in kn])
for lab,m in (('common with old',~isn),('NEW tritons',isn)):
    print('==',lab,m.sum())
    for n,l,h in W2:
        s=m&(xn[:,0]>l)&(xn[:,0]<h); r=[R[i] for i in np.where(s)[0]]; T=max(len(r),1); print(f"  {n:8s} {s.sum():4d} | "+' '.join(f"{a} {r.count(a)} ({100*r.count(a)//T}%)" for a in ('agree','agree(railed)','differs','noevent','norun')))
np.savetxt('match.txt',np.c_[[k[0] for k in kn],[k[1] for k in kn],xn,dn[:,4],isn,[('agree','agree(railed)','differs','noevent','norun').index(r) for r in R]],fmt='%.3f')
