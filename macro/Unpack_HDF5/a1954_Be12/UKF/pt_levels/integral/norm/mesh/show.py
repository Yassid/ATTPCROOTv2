import numpy as np,h5py
off={142:10,212:6}; H=np.load('../turnon.npz')['H']; Q=np.load('../turnon.npz')['P'].sum(1)/1e6
E=[(156,1389,2),(156,8173,2),(200,2417,2),(218,29048,2)]
k=np.where((H[:,2]==3)&(H[:,3]>500)&(H[:,3]<800)&(H[:,4]>520)&(Q>1.2)&(Q<2.2)&~np.isin(H[:,0],[142,212]))[0]; print('coincidence candidates',len(k),[(int(H[j,0]),int(H[j,1]),int(H[j,4]),round(Q[j],2)) for j in k][:12])
for j in k[[0,len(k)//2]]: E.append((int(H[j,0]),int(H[j,1]),3))
o=open('show/list.txt','w')
for n,(r,i,t) in enumerate(E):
    f=h5py.File(f'/mnt/h/a1954_remerged/run_{r:04d}.h5')['frib/evt']; flag=int(np.ravel(f[f'evt{i}_977'][:])[0]); x=f[f'evt{i}_1903'][:,:2].astype(float); m=x[:,1]-np.median(x[:50,1]); c=x[:,0]-np.median(x[:,0]); assert flag==t,(r,i,flag)
    q=Q[(H[:,0]==r)&(H[:,1]==i)][0]; o.write(f'{r} {i} {t} {m[1150:].max():.0f} {q:.2f}\n'); np.savetxt(f'show/t{n}.txt',np.c_[np.arange(len(m)),m,c],fmt='%.0f'); open(f'show/l{n}.txt','w').write(f'{i} 11\n'); print(n,r,i,'flag',flag,'mesh %.0f'%m[1150:].max(),'IC %.0f'%c[1050:1250].max(),'charge %.2f'%q)
