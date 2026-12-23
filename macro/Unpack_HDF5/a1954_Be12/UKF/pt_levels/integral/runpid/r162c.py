import warnings; warnings.filterwarnings('ignore')
exec(open('fate.py').read().split("for l,a,b in")[0]); from scipy.stats import fisher_exact
K=np.array(K); r=F[:,0]; s=(r>=162)&(r<=169); n=~s&~((r>=170)&(r<=176)); print('Spyral tags (>=60 points): 162-169',s.sum(),' others',n.sum())
for o in O: a,b=(K[s]==o).sum(),(K[n]==o).sum(); print(f'{o:26s} {a:3d} ({a/s.sum():.2f})  others {b:3d} ({b/n.sum():.2f})  p {fisher_exact([[a,s.sum()-a],[b,n.sum()-b]])[1]:.2f}')
for nm,M in (('new tracking',N),('old tracking',maps('int'))):
    N=M; h=np.array([hit(t) for t in F]); a,b=h[s].sum(),h[n].sum(); print(nm,'found: 162-169 %.2f(%.2f) others %.2f(%.2f)'%(a/s.sum(),np.sqrt(a*(s.sum()-a)/s.sum()**3),b/n.sum(),np.sqrt(b*(n.sum()-b)/n.sum()**3)),'p %.2f'%fisher_exact([[a,s.sum()-a],[b,n.sum()-b]])[1])
i=lambda t:any(abs(h-t[4])<3 for k,h in [(0,0)]) 
