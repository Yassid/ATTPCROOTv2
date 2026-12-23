import numpy as np,glob,re
exec(open('runpid.py').read().split("rng=")[0]); G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices'])
P=[('142-156',142,156),('157-159',157,159),('162-165',162,165),('166-169',166,169),('195-210',195,210),('211-224',211,224)]; D={}
for f in glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv'):
    d=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2); D[int(re.search(r'run_(\d+)',f)[1])]=d
nb=np.arange(0,1.01,.1)
print('12Be IC tracks only. columns: all | theta 10-42 & Brho .8-1.5 | in v2 there | frac | ratio-to-triton-line hist .4-1.8 step .1 (per cent of the 2nd column)')
for n,a,b in P:
    d=np.concatenate([v for r,v in D.items() if a<=r<=b]); d=d[(d[:,6]>500)&(d[:,6]<800)]; th=180-d[:,3]; m=(th>10)&(th<42)&(d[:,1]>.8)&(d[:,1]<1.5); q=d[m]; t=G.contains_points(q[:,:2]); R=q[:,0]/y(q[:,1],3.0155); h=np.histogram(R,np.arange(.4,1.81,.1))[0]
    print(f'{n} {len(d):5d} {m.sum():5d} {t.sum():4d} {t.mean():.3f}({np.sqrt(t.mean()*(1-t.mean())/m.sum()):.3f}) |',(100*h/m.sum()).round(1),'| in v2 / all 12Be tracks %.4f(%.4f)'%(t.sum()/len(d),np.sqrt(t.sum())/len(d)))
    print('      theta 10-42 share %.3f'%((th>10)&(th<42)).mean(),'forward <10 %.3f'%(th<10).mean(),'>42 %.3f'%(th>42).mean(),'| Brho deciles',np.percentile(d[:,1],[25,50,75]).round(2),'npts med %.0f'%np.median(d[:,5]),'ntrk med/mean %.0f %.2f'%(np.median(d[:,7]),d[:,7].mean()),'npid mean %.2f'%d[:,8].mean(),'IC pct 16 50 84',np.percentile(d[:,6],[16,50,84]).round(0))
