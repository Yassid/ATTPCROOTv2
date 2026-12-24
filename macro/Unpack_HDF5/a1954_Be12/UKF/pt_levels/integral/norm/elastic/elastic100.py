"""12Be(p,p) elastic: dsigma/dOmega from the finished runs with the scaler luminosity of the same runs, against five optical potentials.  python elastic.py [mode 1|0]"""
import numpy as np,uproot,glob,sys,os
from scipy.optimize import minimize
mode=sys.argv[1] if len(sys.argv)>1 else '1'; u=931.494; mb=12.026921*u; mp=1.007825*u
def exc(E,th,ke):
    E1=E+mb; p1=np.sqrt(E1**2-mb**2); E3=ke+mp; p=np.sqrt(E3**2-mp**2); return np.sqrt(np.maximum((E1+mp-E3)**2-(p1*p1+p*p-2*p1*p*np.cos(np.radians(th))),0))-mb
def cm(th,ke,E=155.):
    pb=np.sqrt(E*E+2*E*mb); bt=pb/(E+mb+mp); g=1/np.sqrt(1-bt*bt); p=np.sqrt(ke**2+2*ke*mp); c=np.cos(np.radians(th)); return 180-np.degrees(np.arctan2(p*np.sin(np.radians(th)),g*(p*c-bt*(ke+mp))))
d=uproot.open('data.root')['t'].arrays(library='np'); k=~np.isin(d['run'],(142,212))&(d['ndf']>0)&(d['c2n']<=100)&(d['vz']>=116.1)&(d['ke']>0); X=exc(155-9.1*(d['vz']-616.1)/1000,d['theta'],d['ke']); C=cm(d['theta'],d['ke'])
runs=[int(os.path.basename(f)[4:8]) for f in glob.glob('data/run_*.ok')]; runs=[r for r in runs if r not in (142,212) and r in set(d['run'].astype(int))]; Lr={int(a[0]):a[3] for a in np.loadtxt('/home/yassid/a1954_Be12_reco_fb/norm/lumi_per_run.txt')}; L=sum(Lr[r] for r in runs)*.8839
S={q:[] for q in ('z','keT','thT','fit','ke','th','c2')}
for f in glob.glob(f'sim/ana/pp*_m{mode}.root'):
    a=uproot.open(f)['ev'].arrays(library='np'); [S[q].append(a[q]) for q in S]
S={q:np.concatenate(v) for q,v in S.items()}; zc=S['z']>=116.1; Tc=cm(S['thT'],S['keT'],159.5-9.1*S['z']/1000); s=zc&(S['fit']>=1)&(S['c2']<=100); Xs=exc(155-9.1*(S['z']-500)/1000,S['th'],S['ke']); Cs=cm(S['th'],S['ke'])
ED=np.arange(20,71,4.); W=1.0; M={n:np.loadtxt(f'omp/{n}.txt') for n in ('KD03','CH89','BecGre','Perey','Menet')}; kd=lambda t:np.interp(t,M['KD03'][:,0],M['KD03'][:,1]); w=kd(Tc)
print(f'runs {len(runs)}, L(116-1000 mm) {L:.1f} /mb, data tracks {k.sum()}, sim protons {zc.sum()} mode {mode}'); med=[np.median(X[k&(abs(X)<1)]),np.median(Xs[s&(abs(Xs)<1)])]; print('median Ex data, sim',np.round(med,2))
out=[]; print(' cm     data  side  eff   dsig(mb/sr) stat | '+' '.join(M))
for a,b in zip(ED[:-1],ED[1:]):
    i=k&(C>=a)&(C<b); n=(i&(abs(X-med[0])<W)).sum(); sd=(i&(X-med[0]>-3*W)&(X-med[0]<-W)).sum()/2; g=zc&(Tc>=a)&(Tc<b); r=s&(Cs>=a)&(Cs<b)&(abs(Xs-med[1])<W); nr=r.sum()
    if nr<10 or n<10: continue
    eff=w[r].sum()/w[g].sum(); om=2*np.pi*(np.cos(np.radians(a))-np.cos(np.radians(b))); x=(n-sd)/(eff*L*om); e=x*np.sqrt((n+sd)/(n-sd)**2+1/nr); md=[]
    for m in M.values(): t=np.linspace(a,b,21); q=np.sin(np.radians(t)); md.append((np.interp(t,m[:,0],m[:,1])*q).sum()/q.sum())
    out.append([a,b,x,e,eff,n,sd,nr,*md]); print(f'{a:.0f}-{b:.0f} {n:6d} {sd:5.0f} {eff:.3f} {x:8.2f} {e:6.2f} | '+' '.join(f'{v:6.2f}' for v in md))
np.savetxt(f'elastic_c100_m{mode}.txt',out,fmt='%.4f',header=f'cm_lo cm_hi mb/sr err eff n side nsim {" ".join(M)} ; L {L:.2f} runs {len(runs)}')
