"""recorded elastic-like protons with a 12Be IC pulse, up to 14 per run (mesh-triggered) + their mesh traces"""
import numpy as np,h5py,glob,os; from multiprocessing import Pool; exec(open('/home/yassid/spyral_be12/runpid/runpid.py').read().split("rng=")[0]); mp=938.27
def job(r):
    a=np.loadtxt(f'../trg/{r}.txt'); a=a[a[:,1]>=0]; o={142:10,212:6}.get(r,0); b,th=a[:,2],180-a[:,3]; q=a[:,1]/y(b,1.00728); ke=np.sqrt((b*299.79)**2+mp*mp)-mp; kel=44*np.cos(np.radians(th))**2; k=(q>.5)&(q<1.55)&(b>.1)&(b<1.1)&(abs(ke-kel)<.2*kel+.6)&(th>40)&(th<87); s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); ds={int(x[4])+o for x in s}; I=np.random.default_rng(r).permutation(np.unique(a[k,0].astype(int))); f=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; O=[]
    for i in I[:120]:
        if i in ds or f'evt{i-o}_1903' not in f: continue
        x=f[f'evt{i-o}_1903'][:,:2].astype(float); ic=x[:,0]-np.median(x[:,0]); c=ic[1050:1250].max()
        if 500<c<800 and (np.diff((ic[800:1500]>200).astype(int))==1).sum()==1: O.append(np.r_[r,i-o,21,c,1,x[:,1]-np.median(x[:50,1])])
        if len(O)==14: break
    return O
with Pool(4) as p: A=np.array(sum(p.map(job,[int(os.path.basename(f)[:-3]) for f in glob.glob('../trg/*.ok')],chunksize=1),[]),np.float32); np.save('mtr_p.npy',A); print('recorded protons',len(A)); os.makedirs('lstp',exist_ok=True)
for r in np.unique(A[:,0]).astype(int): o={142:10,212:6}.get(r,0); np.savetxt(f'lstp/{r}.txt',sorted((int(i)+o,21) for i in A[A[:,0]==r,1]),fmt='%d')
