import numpy as np; src=open('thrfit.py').read().split("t,s,b,n=fit")[0]; exec(src); import h5py
from multiprocessing import Pool
def one(a):
    r,I=a; f=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; o=[]
    for i in I: x=f[f'evt{i}_1903'][:,1].astype(float); o.append((r,(x-np.median(x[:50]))[1150:].max()))
    return o
old={r:set(A[A[:,0]==r,1].astype(int)) for r in (169,170,171)}; J=[]
for r in old:
    s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); ds=set(s[:,4].astype(int)); n=int(open(f'/home/yassid/a1954_Be12_reco_fb/norm/run_{r}.txt').read().split()[1]); c=[i for i in range(1,n) if i not in ds and i not in old[r]]; c=rng.choice(c,min(3000,len(c)),replace=False); J+=[(r,q) for q in np.array_split(c,3)]
with Pool(4) as p: V=np.array(sum(p.map(one,J,chunksize=1),[]))
for r in old: w=V[V[:,0]==r,1]; w=w[(w>380)&(w<640)]; t=fit(w,30.6)[0]; print('independent events run',r,'edge %.0f +- %.0f'%(t,np.std([fit(rng.choice(w,len(w)),30.6)[0] for _ in range(20)])),'n',len(w))
