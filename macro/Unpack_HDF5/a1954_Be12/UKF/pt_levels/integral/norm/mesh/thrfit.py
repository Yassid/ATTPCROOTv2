"""per run: edge (50 %) and width of the mesh threshold: density ~ exp(a+b x) x erf turn-on in 380-640 ADC; bootstrap error; also baseline, noise and gain proxies"""
import numpy as np; from scipy.optimize import minimize; from scipy.special import erf
A=np.load('thrrun.npy'); x=np.linspace(380,640,131); rng=np.random.default_rng(2)
def fit(v,sg=None):
    v=v[(v>380)&(v<640)]
    def nll(p):
        t,s,b=p; s=abs(s)+3 if sg is None else sg; e=lambda y:.5*(1+erf((y-t)/(1.414*s)))+1e-6; g=lambda y:np.exp(-b*(y-500)/100)*e(y); return -np.log(g(v)).sum()+len(v)*np.log(g(x).mean())
    r=min((minimize(nll,[t,20,.5],method='Nelder-Mead',options=dict(maxiter=600)) for t in (470,500)),key=lambda r:r.fun); return r.x[0],abs(r.x[1])+3,r.x[2],len(v)
t,s,b,n=fit(A[:,3]); print('ALL runs edge %.1f width %.1f slope %.2f n %d'%(t,s,b,n)); O=[]
for r in np.unique(A[:,0]):
    k=A[:,0]==r; v=A[k,3]; f=fit(v); w=v[(v>380)&(v<640)]; er=np.std([fit(rng.choice(w,len(w)))[0] for _ in range(12)]); ic=A[k,6]; O.append((r,f[0],er,f[1],f[3],k.sum(),np.median(A[k,5]),np.median(A[k,7]),np.percentile(v,1),np.median(v),(v<400).mean(),np.percentile(v[(ic>500)&(ic<800)],50) if ((ic>500)&(ic<800)).sum()>8 else 0))
O=np.array(O); np.savetxt('thrfit.txt',O,fmt='%.3f',header='run edge err width n_edge n baseline noise p1 median frac<400 median12Be'); print('run edge err width n | baseline noise | median all beams | frac<400')
for o in O: print('%d %.0f +-%.0f w%.0f n%d | %.0f %.0f | %.0f | %.3f'%(o[0],o[1],o[2],o[3],o[4],o[6],o[7],o[9],o[10]))
g=O[:,2]>0; w=1/(O[g,2]**2+4); M=(O[g,1]*w).sum()/w.sum(); print('weighted mean %.1f, scatter (1.48 MAD) %.1f, range %.0f-%.0f, chi2/ndf %.1f'%(M,1.48*np.median(abs(O[g,1]-np.median(O[g,1]))),O[g,1].min(),O[g,1].max(),((O[g,1]-M)**2/O[g,2]**2).sum()/(g.sum()-1)))
