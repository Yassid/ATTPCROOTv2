import numpy as np,h5py; from multiprocessing import Pool
H=np.load('../turnon.npz')['H']
def job(r):
    f=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; O=[]
    for h in H[H[:,0]==r]: x=f[f'evt{int(h[1])}_1903'][:,1].astype(float); O.append(np.r_[h,x-np.median(x[:50])])
    return O
if __name__=='__main__':
    with Pool(4) as p: A=np.array(sum(p.map(job,sorted(set(H[:,0].astype(int))),chunksize=1),[]),np.float32)
    np.save('mtr.npy',A); print('traces',A.shape)
