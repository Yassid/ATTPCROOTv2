import numpy as np,glob,re,polars as pl; from scipy.stats import poisson,ks_2samp
exec(open('r162.py').read().split("nb=np")[0]); lo,hi=162,169; sel=lambda r:(r>=lo)&(r<=hi)
N={r:((v[:,6]>500)&(v[:,6]<800)).sum() for r,v in D.items()}; no=lambda r:(r>=142)&~sel(r)&~((r>=170)&(r<=176))
ref=sum(v for r,v in N.items() if no(r)); f=sum(v for r,v in N.items() if sel(r))/ref; print('12Be tracks 162-169',sum(v for r,v in N.items() if sel(r)),'others',ref,'ratio %.4f'%f)
def cmp(l,a,b): e=b*f; print(f'{l:34s} seen {a:5d} expected {e:7.1f} ratio {a/max(e,.1):.2f}({np.sqrt(max(a,1))/max(e,.1):.2f})  P(<=seen) {poisson.cdf(a,e):.2g}')
print('--- plane level, 12Be IC, regions relative to the lines')
A=np.concatenate([np.c_[np.full(len(v),r),v] for r,v in D.items()]); A=A[(A[:,7]>500)&(A[:,7]<800)]; r,x,b,th=A[:,0],A[:,1],A[:,2],180-A[:,4]; t=G.contains_points(A[:,1:3]); R=x/y(b,3.0155)
def reg(l,m): cmp(l,(m&sel(r)).sum(),(m&no(r)).sum())
F=(th>10)&(th<42)&(b>.8)&(b<1.5)
reg('v2, theta 10-42, Brho .8-1.5',t&F); reg('  Brho .8-1.0',t&F&(b<1)); reg('  Brho 1.0-1.25',t&F&(b>=1)&(b<1.25)); reg('  Brho 1.25-1.5',t&F&(b>=1.25)); reg('v2, Brho>1.5',t&(b>1.5)&(th<60)); reg('v2, Brho<.8',t&(b<.8))
reg('left of v2 ratio .6-.9',F&~t&(R>.6)&(R<.9)); reg('right of v2 ratio 1.2-1.8',F&~t&(R>1.2)&(R<1.8)); reg('protons theta>42',(th>42)&(b<.8))
print('--- fitted tritons (v2, baseline)'); d=np.loadtxt('/home/yassid/a1954_Be12_reco_s1/ana/v2chk.txt'); d=d[(d[:,3]==1)&(d[:,7]>0)&(d[:,6]<=5)&(d[:,8]>=116.1)&(d[:,4]>10)&(d[:,4]<30)]; import sys; sys.path.insert(0,'/home/yassid/a1954_Be12_reco_s1/ana'); from mkcsv import Ex
tt=d[:,5]-.65+.041*(d[:,4]-20); k=(tt>10)&(tt<42); d,tt=d[k],tt[k]; X=Ex(155-9.1*(d[:,8]-616.1)/1000,tt,d[:,4]); q=d[:,0]
def rf(l,m): cmp(l,(m&sel(q)).sum(),(m&no(q)).sum())
rf('all in cuts',X>-99); [rf(f'  Ex {u}-{v}',(X>u)&(X<v)) for u,v in ((-2,5),(5,7),(7,8.3),(8.3,12),(12,30))]; [rf(f'  vz {u}-{v}',(d[:,8]>u)&(d[:,8]<v)) for u,v in ((116,400),(400,700),(700,1200))]; [rf(f'  KE {u}-{v}',(d[:,4]>u)&(d[:,4]<v)) for u,v in ((10,16),(16,23),(23,30))]
s,o_=sel(q),no(q); print('KS p: vz %.2f KE %.2f theta %.2f Ex %.2f'%tuple(ks_2samp(z[s],z[o_]).pvalue for z in (d[:,8],d[:,4],tt,X))); m6=(X>5.5)&(X<6.9); print('~6 peak median: 162-169 %.2f (%d)  others %.2f'%(np.median(X[m6&s]),(m6&s).sum(),np.median(X[m6&o_])))
print('--- Spyral tritons (its own gate, same cuts, not railed)'); W='/home/yassid/spyral_be12/workspace/InterpSolver/'; f0=sorted(glob.glob(W+'run_*_3H.parquet')); S=[]
for g in f0:
    p=pl.read_parquet(g)
    if p.width and len(p): S.append(np.c_[np.full(len(p),int(re.search(r'run_(\d+)',g)[1])),p['polar'].to_numpy()*57.29578,p['brho'].to_numpy() if 'brho' in p.columns else np.sqrt(0*p['polar'].to_numpy()),p['vertex_z'].to_numpy()])
S=np.concatenate(S); st=S[:,1]; st=np.where(st>90,180-st,st); m=(st>10)&(st<42)&(S[:,2]>.8)&(S[:,2]<1.5)&(S[:,3]!=0); q=S[:,0]; cmp('Spyral, theta 10-42, Brho .8-1.5',(m&sel(q)).sum(),(m&no(q)).sum())
print('--- per run v2/12Be tracks x100:',' '.join(f'{int(z)}:{100*(t&F&(r==z)).sum()/N[z]:.1f}' for z in sorted(N) if 155<=z<=169 or 195<=z<=199))
# look-elsewhere: how often does any block of 8 consecutive good runs fall this low by chance
g=[z for z in sorted(N) if no(z) or sel(z)]; n=np.array([N[z] for z in g]); v=np.array([(t&F&(r==z)).sum() for z in g]); rate=v.sum()/n.sum(); rng=np.random.default_rng(3); z=lambda v:min(poisson.logcdf(v[i:i+L].sum(),rate*n[i:i+L].sum()) for L in (4,6,8,12) for i in range(len(g)-L+1)); T=np.array([z(rng.poisson(rate*n)) for _ in range(3000)]); print('global p of the lowest block of 4-12 runs %.4f'%((T<=z(v)).mean()),'run-to-run chi2 %.0f/%d'%(((v-rate*n)**2/(rate*n)).sum(),len(g)-1))
