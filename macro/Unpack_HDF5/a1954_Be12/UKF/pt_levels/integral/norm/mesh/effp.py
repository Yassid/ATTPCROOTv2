import numpy as np,glob,os,uproot; from scipy.optimize import minimize; from scipy.special import erf
exec(open('resp.py').read().split("if __name__")[0]); Z=np.load('resp.npz'); rt,t0=Z['rt'],Z['t0']; rng=np.random.default_rng(7); XS2=.9883**2; off={142:10,212:6}
exec(open('/home/yassid/spyral_be12/runpid/runpid.py').read().split("rng=")[0]); mp=938.27; xq=q
Hd,Td,qd=H,T,xq; B=np.load('mtr_p.npy'); pv={}
for f in glob.glob('out/v*.txt'):
    r=int(os.path.basename(f)[1:-4]); 
    for a in np.loadtxt(f,ndmin=2): pv[(r,int(a[0]))]=a[3:]/1e6
# unbiased elastic-like protons in the downscaled sample
def kin(r,i):
    a=TR.setdefault(r,np.loadtxt(f'../trg/{r}.txt')); a=a[(a[:,1]>=0)&(a[:,0]==i+off.get(r,0))]; b,th=a[:,2],180-a[:,3]; z=a[:,1]/y(b,1.00728); ke=np.sqrt((b*299.79)**2+mp*mp)-mp; kel=44*np.cos(np.radians(th))**2; k=(z>.5)&(z<1.55)&(b>.1)&(b<1.1)&(abs(ke-kel)<.2*kel+.6)&(th>40)&(th<87); return (180-2*th[k][0]) if k.any() else np.nan
TR={}; be=(Hd[:,3]>500)&(Hd[:,3]<800); c=np.array([kin(int(h[0]),int(h[1])) if (h[2]<10) else np.nan for h in Hd]); D1=np.isfinite(c); D=D1&be
Hp=np.r_[B[:,:5],Hd[D1]]; Tp=np.r_[B[:,5:],Td[D1]]; qp=np.r_[np.array([pv[(int(h[0]),int(h[1])+off.get(int(h[0]),0))] for h in B]),qd[D1]]; cp=np.r_[[kin(int(h[0]),int(h[1])) for h in B],c[D1]]; m=Tp[:,1150:].max(1); T=Tp; Y=mesh(rt,t0); nb=Y.shape[1]; X=design(qp,nb); bp=(Hp[:,3]>500)&(Hp[:,3]<800); rec=(Hp[:,2]==21)&(m<1200); u=(Hp[:,2]<10)&bp; print('protons recorded',rec.sum(),'unbiased 12Be',u.sum(),'fired',(Hp[u,2]==3).sum())
S=[]
for n in range(1,10):
    a=np.loadtxt(f'sat/pspp{n}.txt'); e=uproot.open(f'../sim/ana/pp{n}_m1.root')['ev'].arrays(library='np'); i=a[:,0].astype(int); k=(e['z'][i]>=116.1)&(e['fit'][i]>=1)&(e['c2'][i]<=100)&(a[:,3:].sum(1)>0); S.append((180-2*e['thT'][i][k],design(a[k,3:]/1e6/XS2,nb)))
cs=np.concatenate([s[0] for s in S]); XS=np.concatenate([s[1] for s in S]); k=(cs>18)&(cs<58); cs,XS=cs[k],XS[k]
ln=np.linspace(np.log(20),np.log(3000),400); d=ln[1]-ln[0]; TH=float(os.environ.get('TH',494)); eps=lambda x:np.clip(.5*(1+erf((x-TH)/(1.414*31))),1e-9,1)*.985; el=eps(np.exp(ln))
def run(boot=False):
    I=np.where(m<1650)[0]; I=rng.choice(I,len(I)) if boot else I; h=fitk(X[I],Y[I]); p=np.log((X@h).max(1).clip(20)); ps=np.log((XS@h).max(1).clip(20)); R,M=np.where(rec)[0],np.where(u&(m<1200))[0]; 
    if boot: R,M=rng.choice(R,len(R)),rng.choice(M,len(M))
    # ln m = a + b ln p + c (cm-35)/10, spread g; recorded truncated by the threshold, downscaled not
    mu=lambda v,p,c: v[0]+v[1]*(p-6.4)+v[2]*(np.clip(c,18,58)-35)/10
    def nll(v):
        g=abs(v[3])+.03; L=lambda i:-.5*((np.log(m[i].clip(20))-mu(v,p[i],cp[i]))/g)**2-np.log(g); no=(np.exp(-.5*((ln[None]-mu(v,p[R],cp[R])[:,None])/g)**2)/g*el).sum(1)*d; return -(L(R)-np.log(no+1e-300)).sum()-L(M).sum()
    v=minimize(nll,[6.2,.7,0,.3],method='Nelder-Mead',options=dict(maxiter=900)).x; g=abs(v[3])+.03; f=lambda p,c:(np.exp(-.5*((ln[None]-mu(v,p,c)[:,None])/g)**2)/g/2.5066*d)@el; return f(ps,cs),v,f(p[u],cp[u])
E,v,eu=run(); print('fit offset, slope, angle, spread',v.round(2)); fu=Hp[u,2]==3; cu=cp[u]
for a,b in ((0,28),(28,40),(40,90)): z=(cu>=a)&(cu<b); print(f'  unbiased check cm {a}-{b}: fired {fu[z].sum()}/{z.sum()}, model expects {eu[z].sum():.1f}')
bn=[(a,a+4) for a in range(20,56,4)]; Q=[]
for _ in range(25): b=run(True)[0]; Q.append([b[(cs>=x)&(cs<z)].mean() for x,z in bn])
lo,hi=np.percentile(Q,[16,84],axis=0); W={20:379.67,24:267.6,28:241.06,32:161.36,36:71.03,40:59.01,44:28.52,48:12.74,52:2.76}; MD=[np.loadtxt(f'../omp/{n}.txt') for n in ('KD03','CH89','BecGre','Perey','Menet')]; o=open('elastic_corr.txt','w')
print('cm: eff | raw, corrected mb/sr | models range, median | ratio')
for j,(a,b) in enumerate(bn): z=(cs>=a)&(cs<b); e=E[z].mean(); t=[np.interp(np.linspace(a,b,9),q_[:,0],q_[:,1]).mean() for q_ in MD]; print(f'{a}-{b} n {z.sum()}: {e:.2f} ({lo[j]:.2f}-{hi[j]:.2f}) | {W[a]:.0f} -> {W[a]/e:.0f} ({W[a]/hi[j]:.0f}-{W[a]/lo[j]:.0f}) | {min(t):.0f}-{max(t):.0f}, {np.median(t):.0f} | {W[a]/e/np.median(t):.2f}'); o.write(f'{a} {b} {W[a]} {W[a]/e:.2f} {W[a]/hi[j]:.2f} {W[a]/lo[j]:.2f}\n')
