"""recorded mesh trace (FRIBDAQ column 1): amplitude and time of the max for beam-only triggers with a track, both-triggers, mesh triggers and beam-only without track"""
import numpy as np,h5py,sys; from multiprocessing import Pool; src=open('trig3.py').read(); src=src[:src.index("print('runs'")]
def job(r):
    a=np.loadtxt(f'trg/{r}.txt'); off={142:10,212:6}.get(r,0); n=a[a[:,1]<0]; N=dict(zip(n[:,0].astype(int),n[:,2])); val=set(a[a[:,1]>=0][:,0].astype(int)); s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); ds={int(q[4]):int(q[1]) for q in s}; e=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; O=[]; rng=np.random.default_rng(r)
    want=[(i,t+10*((i+off) in val)) for i,t in ds.items() if t==3 or (i+off) in val]; want+=[(i,2) for i in rng.choice([i for i,t in ds.items() if t==2 and N.get(i+off,1)==0],25,replace=False)]; m1=[i for i in N if i-off not in ds and i-off>0 and i in val]; want+=[(int(i-off),11) for i in rng.choice(m1,min(40,len(m1)),replace=False)]
    for i,t in want:
        if f'evt{i}_1903' not in e: continue
        x=e[f'evt{i}_1903'][:].astype(float); m=x[:,1]-np.median(x[:50,1]); ic=x[:,0]-np.median(x[:,0]); 
        if abs(m.min())>m.max(): m=-m
        o=np.argmax(m); O.append((r,i,t,m.max(),o,ic[1050:1250].max(),1050+ic[1050:1250].argmax(),m[:1000].max(),m[1000:].max(),np.argmax(m>.5*m.max())))
    return O
if __name__=='__main__':
    R=[143,150,156,158,163,167,196,198,200,202,204,207,209,213,216,217,218,220,222,223]
    with Pool(3) as p: A=np.array(sum(p.map(job,R),[])); 
    np.save('mesh.npy',A); print('type: 2 beam only no track, 12 beam only WITH track, 3 both no track, 13 both with track, 11 mesh with track')
    for t in (2,12,3,13,11):
        k=A[:,2]==t; print(t,k.sum(),'amp pct 2/10/50/90',np.percentile(A[k,3],[2,10,50,90]).round(),'t(max)',np.percentile(A[k,4],[5,25,50,75,95]).round(),'t(half rise)',np.percentile(A[k,9],[5,25,50,75,95]).round(),'IC time',np.percentile(A[k,6],[5,50,95])); print('   amp hist 100s',np.histogram(A[k,3],np.arange(0,2001,100))[0])
