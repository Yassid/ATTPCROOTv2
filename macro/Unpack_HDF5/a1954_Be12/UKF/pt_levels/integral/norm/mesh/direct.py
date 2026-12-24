"""mesh-independent cross section: 12Be beam particles AND elastic protons counted in the same IC-triggered (downscaled) events; downscale and mesh efficiency cancel"""
import numpy as np; src=open('elastic100.py').read().split("ED=np.arange")[0]; exec(src); from scipy.stats import chi2
gate=lambda a:(a[:,2]>500)&(a[:,2]<800)&(a[:,3]==1); beam=0; F={}
runs=[r for r in runs if os.path.exists(f'trg/{r}.ok')]
for r in runs:
    a=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); beam+=gate(a).sum()
    for x in a: F[(r,int(x[4]))]=(int(x[1]),bool(gate(x[None])[0]))
nt=3.955e21*.8839; Ld=beam*nt/1e27; print('runs',len(runs),'12Be in IC triggers',beam,'L %.4f /mb'%Ld)
import glob as gl,os
TR=[int(os.path.basename(f)[:-3]) for f in gl.glob('trg/*.ok')]; good=np.isin(d['run'],TR); J=np.zeros(len(d['run']),bool); HT=np.zeros(len(J)); nm=0; nev=0
for f in gl.glob('meshsim/fp/h*.txt'):
    r=int(os.path.basename(f)[1:-4]); 
    if r not in runs or os.path.getsize(f)==0: continue
    h=np.loadtxt(f,ndmin=2); g=np.loadtxt(f'meshsim/fp/g{r}.txt',ndmin=2); key={}
    for x in h: key[(x[2],x[3],x[4],x[6])]=int(x[0])
    c={}
    for x in g:
        e=key.get(tuple(x[2:6])); 
        if e is not None: c.setdefault((int(x[0]),e),0); c[(int(x[0]),e)]+=1
    nev+=len(set(h[:,0]))
    for (ge,e),n in c.items():
        if n<2: continue
        t=F.get((r,e)); nm+=1; q=(d['run']==r)&(d['entry']==ge)
        if t is None: print('no flag',r,e); continue
        J|=q; HT[q]=t[0]
print('IC-triggered 12Be events with a track',nev,'found in the gated proton files',nm,'fitted tracks',J.sum()); 
M=[np.loadtxt(f'omp/{n}.txt') for n in ('KD03','CH89','BecGre','Perey','Menet')]; kd=lambda t:np.interp(t,M[0][:,0],M[0][:,1]); w=kd(Tc); med=[np.median(X[k&(abs(X)<1)]),np.median(Xs[s&(abs(Xs)<1)])]
for a,b in ((20,24),(24,28),(28,32),(32,36),(36,40),(40,52),(24,40),(20,40)):
    i=k&good&(C>=a)&(C<b)&(abs(X-med[0])<1); n=(i&J).sum(); f=(i&J&(HT==3)).sum(); g=zc&(Tc>=a)&(Tc<b); r=s&(Cs>=a)&(Cs<b)&(abs(Xs-med[1])<1); eff=w[r].sum()/w[g].sum(); om=2*np.pi*(np.cos(np.radians(a))-np.cos(np.radians(b))); q=1/(eff*Ld*om); lo=chi2.ppf(.16,2*n)/2 if n else 0; hi=chi2.ppf(.84,2*n+2)/2; md=[]; t=np.linspace(a,b,41); si=np.sin(np.radians(t))
    for m in M: md.append((np.interp(t,m[:,0],m[:,1])*si).sum()/si.sum())
    print(f'{a}-{b}: elastic {n} (mesh fired {f}; mesh sample {i.sum()}/1081={i.sum()/1081:.1f}) acc {eff:.2f} -> {n*q:.0f} ({lo*q:.0f}-{hi*q:.0f}) mb/sr | models {min(md):.0f}-{max(md):.0f}, median {np.median(md):.0f} | ratio {n*q/np.median(md):.2f} ({lo*q/np.median(md):.2f}-{hi*q/np.median(md):.2f})')
