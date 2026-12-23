"""in-cut tritons without a Spyral triton-gated solution: what does Spyral's Estimation say in that event? (any track with |polar|<4 deg and brho within 12 %)"""
import glob,numpy as np,polars as pl,re,os
W='/home/yassid/spyral_be12/workspace/'; m=np.loadtxt('match.txt'); e0=pl.read_parquet(sorted(glob.glob(W+'Estimation/*.parquet'))[0]); print(e0.columns)
MT=3.0155007*931.494; C=299.792458; Rs={}
s0=[pl.read_parquet(f) for f in glob.glob(W+'InterpSolver/run_*_3H.parquet')]
for isn in (0,1):
    r={'no Spyral track at all':0,'no matching track':0,'matching track, not solved as triton (gate)':0}; n=0
    for q in m[(m[:,6-0]==isn)&(m[:,7]==3)] if m.shape[1]==8 else m[(m[:,-2]==isn)&(m[:,-1]==3)]:
        run,ev,x,th,ke=int(q[0]),int(q[1]),q[2],q[3],q[4]; n+=1
        if run not in Rs:
            f=f'{W}Estimation/run_{run:04d}.parquet'; Rs[run]=pl.read_parquet(f) if os.path.exists(f) else None
        E=Rs[run]
        if E is None or E.width==0: r['no Spyral track at all']+=1; continue
        c='orig_event' if 'orig_event' in E.columns else 'event'; t=E.filter(pl.col(c)==ev)
        if len(t)==0: r['no Spyral track at all']+=1; continue
        b=np.sqrt(ke*ke+2*ke*MT)/C; ok=(abs(t['polar'].to_numpy()*57.29578-th)<5)&(abs(t['brho'].to_numpy()/b-1)<.15)|(abs(180-t['polar'].to_numpy()*57.29578-th)<5)&(abs(t['brho'].to_numpy()/b-1)<.15)
        r['matching track, not solved as triton (gate)' if ok.any() else 'no matching track']+=1
    print('NEW' if isn else 'common',n,r)
