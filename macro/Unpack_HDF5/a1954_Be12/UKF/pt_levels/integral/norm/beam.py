"""12Be beam count per run from the downscaled IC triggers (coincidence bit 2, or 3 = both). IC condition of gate_events_Be12.C: max of TB 1050-1250 in 500-800, one pulse above 200 in TB 800-1500 (baseline-subtracted)."""
import h5py,sys,numpy as np
def pulses(a,thr=200,lo=800,hi=1500):
    n=0;b=lo
    while b<hi:
        if a[b]>thr:
            n+=1
            while b<hi and a[b]>thr*.5: b+=1
        else: b+=1
    return n
def run(r):
    h=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib']; e=h['evt']; N=sum(1 for k in e.keys() if k.endswith('_977')); trg=np.zeros(4,int); A=[]
    ids=[int(k[3:-4]) for k in e.keys() if k.endswith('_977')]
    for i in ids:
        t=int(np.ravel(e[f'evt{i}_977'][:])[0]); trg[t if t<4 else 0]+=1
        if t in (2,3):
            a=e[f'evt{i}_1903'][:,0].astype(float); a-=np.median(a); A.append((r,t,a[1050:1250].max(),pulses(a),i))
    s=h['scaler']; S=np.zeros(11); bad=0
    for k in s.keys():
        if k.endswith('_data'):
            v=np.ravel(s[k][()])
            if len(v)>=11: S+=v[:11]
            else: bad+=1
    A=np.array(A); np.save(f'ds_{r}.npy',A); g=(A[:,2]>=500)&(A[:,2]<=800); one=A[:,3]==1
    return f"{r} {N} {trg[1]} {trg[2]} {trg[3]} {trg[0]} {len(A)} {g.sum()} {(g&one).sum()} {one.sum()} {int(S[4])} {int(S[9])} {int(S[2])} {int(S[3])} {int(S[0])} {int(S[1])} {int(S[5])} {bad}"
for r in map(int,sys.argv[1:]): open(f'run_{r}.txt','w').write(run(r)+'\n')
