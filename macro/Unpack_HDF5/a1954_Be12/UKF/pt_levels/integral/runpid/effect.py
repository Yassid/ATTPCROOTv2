import numpy as np,glob,re
exec(open('runpid.py').read().split("rng=")[0]); G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); o=np.loadtxt('drift.txt'); K={int(q[0]):q[1] for q in o}; k0=np.average(o[:,1],weights=o[:,3]); print('mean scale %.4f'%k0)
D=[]
for f in glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv'):
    r=int(re.search(r'run_(\d+)',f)[1]); d=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2); th=180-d[:,3]; m=(d[:,6]>500)&(d[:,6]<800)&(th>10)&(th<42)&(d[:,1]>.8)&(d[:,1]<1.5); d=d[m]; D.append(np.c_[np.full(len(d),r),d[:,0],d[:,1]])
D=np.concatenate(D); s=np.array([k0/K[int(r)] for r in D[:,0]]); a=G.contains_points(D[:,1:3]); c=G.contains_points(np.c_[D[:,1]*s,D[:,2]]); print('KE region Brho .8-1.5: in v2',a.sum(),'after drift correction',c.sum(),'gained',(c&~a).sum(),'lost',(a&~c).sum())
P=[(142,159),(162,169),(195,210),(211,224)]
for x,y_ in P: m=(D[:,0]>=x)&(D[:,0]<=y_); R=D[m,1]/y(D[m,2],3.0155); q=(R>.95)&(R<1.2); print(x,y_,'12Be tracks',m.sum(),'in v2 %d -> %d'%(a[m].sum(),c[m].sum()),'fraction %.3f(%.3f) -> %.3f'%(a[m].mean(),np.sqrt(a[m].mean()*(1-a[m].mean())/m.sum()),c[m].mean()),'left strip .82-.90: %d'%((R>.82)&(R<.9)).sum())
i=np.arange(len(o)); w=1/o[:,2]**2; p,cv=np.polyfit(i,o[:,1],1,w=1/o[:,2],cov='unscaled'); print('linear drift over all runs %.2f %%'%(100*p[0]*(len(o)-1)),'chi2 around line %.0f/%d'%((((o[:,1]-np.polyval(p,i))/o[:,2])**2).sum(),len(o)-2))
np.savetxt('plot.txt',np.c_[o[:,0],o[:,1]/k0,o[:,2]/k0,o[:,4],o[:,5]*100],fmt='%.4f')
