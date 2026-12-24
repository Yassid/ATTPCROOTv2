import numpy as np; src=open('thrfit.py').read().split("t,s,b,n=fit")[0]; exec(src)
from scipy.stats import chi2
def ef(v,n=25):
    w=v[(v>380)&(v<640)]; t=fit(w,30.6)[0]; return t,np.std([fit(rng.choice(w,len(w)),30.6)[0] for _ in range(n)]),len(w)
O=[]
for r in np.unique(A[:,0]): O.append((r,*ef(A[A[:,0]==r,3])))
O=np.array(O); w=1/O[:,2]**2; M=(O[:,1]*w).sum()/w.sum(); c=((O[:,1]-M)**2*w).sum(); print('fixed width: mean %.1f +- %.1f, median run error %.1f, rms %.1f, chi2 %.1f/%d p %.2f'%(M,w.sum()**-.5,np.median(O[:,2]),O[:,1].std(),c,len(O)-1,chi2.sf(c,len(O)-1))); print('largest deviations',[(int(o[0]),round(o[1]),round((o[1]-M)/o[2],1)) for o in O[np.argsort(-abs(O[:,1]-M)/O[:,2])][:5]]); p,cv=np.polyfit(O[:,0],O[:,1],1,w=1/O[:,2],cov='unscaled'); print('slope vs run %.3f +- %.3f ADC/run'%(p[0],cv[0,0]**.5)); np.savetxt('thrfix.txt',O,fmt='%.2f')
print('blocks: edge | mesh median 12Be IC, fraction 12Be >1000 | median heavy beam (IC>1700)')
B=((142,148),(149,155),(156,163),(164,169),(170,176),(195,201),(202,208),(209,216),(217,224))
o=open('thrblk.txt','w')
for u,v in B:
    k=(A[:,0]>=u)&(A[:,0]<=v); e=ef(A[k,3]); b=k&(A[:,6]>500)&(A[:,6]<800); h=k&(A[:,6]>1700); bs=np.std([np.median(rng.choice(A[b,3],b.sum())) for _ in range(200)]); print(f'{u}-{v}: {e[0]:.0f}+-{e[1]:.0f} | {np.median(A[b,3]):.0f}+-{bs:.0f} (n {b.sum()}), {(A[b,3]>1000).mean():.2f} | {np.median(A[h,3]):.0f} (n {h.sum()}), share of heavy {h.sum()/k.sum():.2f}'); o.write(f'{u} {v} {e[0]:.2f} {e[1]:.2f}\n')
