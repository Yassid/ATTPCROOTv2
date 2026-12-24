"""mesh pulse maximum for up to 450 mesh-triggered events per run (flag 1), spread over the run"""
import numpy as np,h5py,glob,os; from multiprocessing import Pool
def job(r):
    f=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); ds=set(s[:,4].astype(int)); n=int(open(f'/home/yassid/a1954_Be12_reco_fb/norm/run_{r}.txt').read().split()[1]); c=[i for i in range(1,n) if i not in ds]; c=np.array(c)[np.unique(np.linspace(0,len(c)-1,1200).astype(int))]; O=[]
    for i in c:
        if f'evt{i}_1903' not in f: continue
        x=f[f'evt{i}_1903'][:,:2].astype(float); m=x[:,1]-np.median(x[:50,1]); ic=x[:,0]-np.median(x[:,0]); O.append((r,i,int(np.ravel(f[f'evt{i}_977'][:])[0]),m[1150:].max(),m[1150:].argmax()+1150,np.median(x[:50,1]),ic[1050:1250].max(),m[:1000].std()))
    return O
if __name__=='__main__':
    R=[*range(142,160),*range(162,177),*range(195,225)]
    with Pool(6) as p: A=np.array(sum(p.map(job,R,chunksize=1),[])); np.save('thrrun.npy',A); print('events',len(A),'flags',np.unique(A[:,2],return_counts=True))
