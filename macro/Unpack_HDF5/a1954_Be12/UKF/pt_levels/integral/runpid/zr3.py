import warnings; warnings.filterwarnings('ignore')
import numpy as np
src=open('r162b.py').read(); exec(src.split("print('--- plane level")[0]); s2=src.split("print('--- Spyral tritons")[1]; exec("print('--- Spyral tritons"+s2.split("S=np.concatenate(S)")[0]); S=np.concatenate(S); st=np.where(S[:,1]>90,180-S[:,1],S[:,1]); q=S[:,0]; m=(st>10)&(st<42)&(S[:,2]>.8)&(S[:,2]<1.5); z=1000*S[:,3] if abs(S[:,3]).max()<5 else S[:,3]
for l,k in (('stuck at z = 0',z==0),('0-300 mm',(z>0)&(z<300)),('300-600 mm',(z>=300)&(z<600)),('> 600 mm',z>=600),('all with z > 0',z>0),('everything',z>-1)): cmp('Spyral '+l,(m&k&sel(q)).sum(),(m&k&no(q)).sum())
