import numpy as np,glob,os
from collections import Counter
for f in sorted(glob.glob('trg/*.ok')):
    r=int(os.path.basename(f)[:-3]); a=np.loadtxt(f'trg/{r}.txt'); n=a[a[:,1]<0]; N=np.zeros(int(n[:,0].max())+1); N[n[:,0].astype(int)]=n[:,2]; s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); t=s[s[:,1]==2][:,4].astype(int); raw=open(f'/home/yassid/a1954_Be12_reco_fb/norm/run_{r}.txt').read().split()[1]
    m=[]
    for o in range(-12,13): i=t+o; i=i[(i>=0)&(i<len(N))]; m.append(N[i].mean())
    b=int(np.argmin(m))-12
    # drift inside the run: fraction of beam-only triggers with tracks at the best offset, in 5 parts
    i=t+b; i=i[(i>=0)&(i<len(N))]; p=[(N[q]>0).mean() for q in np.array_split(np.sort(i),5)]; print(r,'reco',len(N),'raw',raw,'best offset',b,'mean tracks %.3f, at 0: %.3f'%(min(m),m[12]),'parts',np.round(p,3))
