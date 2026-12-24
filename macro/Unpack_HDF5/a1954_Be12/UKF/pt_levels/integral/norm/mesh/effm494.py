import numpy as np,glob,os,json,uproot; from scipy.optimize import minimize; from scipy.special import erf; from matplotlib.path import Path
exec(open('resp.py').read().split("if __name__")[0]); Z=np.load('resp.npz'); rt,t0=Z['rt'],Z['t0']; rng=np.random.default_rng(5); XS2=.9883**2; Y=mesh(rt,t0); nb=Y.shape[1]; X=design(q,nb)
eps=lambda x:np.clip(.5*(1+erf((x-494)/(1.414*32))),1e-9,1)*.985
be=(H[:,3]>500)&(H[:,3]<800); rec=(H[:,2]==11)&be&(m<1100); mis=np.zeros(len(H),bool)
for r,i in ((156,1389),(156,8173),(200,2417),(218,29048),(219,9949)): mis|=(H[:,0]==r)&(H[:,1]==i)
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); mt=3.0155*931.494; ln=np.linspace(np.log(20),np.log(3000),500); d=ln[1]-ln[0]; el=eps(np.exp(ln))
S=[]
for f in sorted(glob.glob('sat/ps[Ep][Xt]*.txt')):
    n=os.path.basename(f)[2:-4]; a=np.loadtxt(f); w=np.loadtxt(f'sat/ws{n}.txt'); e=uproot.open(f'/home/yassid/a1954_Be12_sim_s1/ana/{n}_genfit.root')['ev'].arrays(['z','thcmT'],library='np'); th=180-w[:,7]; kt=np.sqrt((w[:,6]*299.79)**2+mt*mt)-mt; g=G.contains_points(np.c_[w[:,5]*.9883,w[:,6]])&(th>10)&(th<42)&(kt>10)&(kt<30); i=np.unique(w[g,0].astype(int)); i=i[e['z'][i]>=116.1]; ix={int(x):j for j,x in enumerate(a[:,0])}; j=[ix[x] for x in i]; ex=0 if 'gs' in n else 3.4 if 'ex' in n else float(n[2:])/1000; S.append((ex,e['thcmT'][i],design(a[j,3:]/1e6/XS2,nb)))
cm=np.concatenate([s[1] for s in S]); ex=np.concatenate([np.full(len(s[1]),s[0]) for s in S]); XS=np.concatenate([s[2] for s in S]); print('simulated tritons',len(cm))
def run(train,boot=False):
    I=np.where(train)[0]; I=rng.choice(I,len(I)) if boot else I; h=fitk(X[I],Y[I]); p=(X@h).max(1).clip(20); ps=(XS@h).max(1).clip(20); R,M=np.where(rec)[0],np.where(mis)[0]
    if boot: R,M=rng.choice(R,len(R)),rng.choice(M,len(M))
    def nll(v):
        s,g=v[0],abs(v[1])+.03; a=lambda i:-.5*((np.log(m[i])-np.log(p[i])-s)/g)**2-np.log(g); norm=(np.exp(-.5*((ln[None]-np.log(p[R])[:,None]-s)/g)**2)/g*el).sum(1)*d; return -(a(R)+np.log(eps(m[R]))-np.log(norm+1e-300)).sum()-a(M).sum()
    v=minimize(nll,[0,.3],method='Nelder-Mead').x; g=abs(v[1])+.03; W=np.exp(-.5*((ln[None]-np.log(ps)[:,None]-v[0])/g)**2)/g/2.5066*d; return W@el,W,np.exp(v[0]),g
bins=((12,20),(20,26),(26,32),(32,39),(39,46),(46,53),(53,61),(61,75)); ok=m<1650
for l,T_,fn in (('response from all tracks',ok,'all'),('response from 12Be-beam tracks',ok&be,'be')):
    E,W,s,g=run(T_); B=[]
    for _ in range(80): b=run(T_,True)[0]; B.append([b[z].mean() if (z:=rng.permutation(np.where((cm>=u)&(cm<v))[0])).size else np.nan for u,v in bins]+[b.mean()])
    c=np.percentile(B,[16,84],axis=0); print(l,'scale %.2f spread %.2f | overall eff %.2f (%.2f-%.2f)'%(s,g,E.mean(),*c[:,-1]))
    with open(f'effm494_{fn}.txt','w') as o:
        for k,(u,v) in enumerate(bins): z=(cm>=u)&(cm<v); o.write(f'{u} {v} {E[z].mean():.4f} {c[0,k]:.4f} {c[1,k]:.4f}\n'); print(f'  {u}-{v} n {z.sum()}: {E[z].mean():.2f} ({c[0,k]:.2f}-{c[1,k]:.2f})')
    print('  by state',{float(x):round(float(E[ex==x].mean()),2) for x in np.unique(ex)})
    w=(W*el).sum(0); w/=w.sum(); cs=np.cumsum(w); print('  CLOSURE recorded mesh pulse 10/50/90: sim',[round(float(np.exp(ln[np.searchsorted(cs,x)]))) for x in (.1,.5,.9)],'data',np.percentile(m[(H[:,2]==11)&be],[10,50,90]).round().tolist())
