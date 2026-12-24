"""predict the mesh pulse from the pad charge (GET sum per TB, exponential response), calibrate on recorded pulses, then turn-on = type3/(type2+type3) in downscaled beam triggers vs predicted and vs measured pulse"""
import numpy as np,h5py; from multiprocessing import Pool; from scipy.signal import lfilter
from scipy.stats import spearmanr
off={142:10,212:6}; A=np.load('meshtri.npy')
def job(r):
    a=np.loadtxt(f'trg/{r}.txt'); a=a[a[:,1]>=0]; val=set(a[:,0].astype(int)); o=off.get(r,0); s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); h=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5'); e=h['frib/evt']; g=h['get']; W=[(int(q[4]),int(q[1]),q[2]) for q in s if int(q[4])+o in val]
    # recorded 12Be tritons, for calibration: read the event ids again from the mesh trigger list
    G=job.G; th=180-a[:,3]; k=G.contains_points(a[:,1:3])&(th>10)&(th<42)&(a[:,2]>.8)&(a[:,2]<1.45); ds={int(q[4]) for q in s}
    c=[int(i)-o for i in a[k,0] if int(i)-o not in ds]; W+=[(i,11,-1) for i in c[:: max(1,len(c)//14)][:14]]; O=[]
    for i,t,_ in W:
        if f'evt{i}_1903' not in e or f'evt{i}_data' not in g: continue
        x=e[f'evt{i}_1903'][:,:2].astype(float); m=x[:,1]-np.median(x[:50,1]); ic=x[:,0]-np.median(x[:,0]); d=g[f'evt{i}_data'][:,5:].astype(np.float32); d=d-np.median(d,axis=1)[:,None]; d[:,:5]=0; d[:,-5:]=0; d[d<40]=0
        O.append((np.array([r,i,t,ic[1050:1250].max(),m[1150:].max()]),d.sum(0)))
    return O
import json; from matplotlib.path import Path; job.G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices'])
if __name__=='__main__':
    import glob,os
    with Pool(6) as p: R=sum(p.map(job,[int(os.path.basename(f)[:-3]) for f in sorted(glob.glob('trg/*.ok'))],chunksize=1),[])
    H=np.array([q[0] for q in R]); P=np.array([q[1] for q in R]); np.savez('turnon.npz',H=H,P=P); t=H[:,2]; m=H[:,4]; ds=t<10; print('events: beam-only',(t==2).sum(),'both',(t==3).sum(),'recorded tritons',(t==11).sum())
    best=None
    for tau in (1,3,6,10,20,40,80):
        q=lfilter([1],[1,-np.exp(-1/tau)],P,axis=1); q=q[:,:230].max(1); k=(m>150)&(m<1600)&ds; rho=spearmanr(q[k],m[k])[0]; w=np.median(m[k]/q[k]); sc=np.percentile(np.log(m[k]/(w*q[k])),[16,84]); print(f'tau {tau} TB: rho {rho:.2f}, log spread {(sc[1]-sc[0])/2:.2f}, recorded tritons rho {spearmanr(q[t==11],m[t==11])[0]:.2f}')
        if best is None or (sc[1]-sc[0])<best[0]: best=(sc[1]-sc[0],tau,q*w)
    q=best[2]; print('used tau',best[1])
    for l,v in (('MEASURED',m),('PREDICTED',q)):
        for b,B in (('all beams',ds),('12Be IC',ds&(H[:,3]>500)&(H[:,3]<800))):
            print(l,b); 
            for u,w in zip((0,100,200,300,400,450,500,550,600,700,900,1300),(100,200,300,400,450,500,550,600,700,900,1300,9e9)):
                k=B&(v>=u)&(v<w); n=k.sum(); 
                if n: print(f'   {u:5.0f}-{w:5.0f}: fired {(t[k]==3).sum():3d} / {n:3d} = {(t[k]==3).mean():.2f}')
