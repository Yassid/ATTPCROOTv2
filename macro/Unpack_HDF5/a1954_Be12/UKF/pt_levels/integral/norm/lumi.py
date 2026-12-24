import numpy as np,glob,uproot
T=np.array(sorted([list(map(int,open(f).read().split())) for f in glob.glob('run_*.txt')])); print('runs',len(T)); c=dict(run=0,N=1,mesh=2,ds=3,both=4,nds=6,gate=7,g1=8,one=9,sca=10,icds=11,tf=12,tl=13)
g=lambda k:T[:,c[k]]; ok=g('icds')>0; bl=(g('run')>=170)&(g('run')<=176)
D=g('sca')[ok].sum()/g('icds')[ok].sum(); r=g('sca')[ok]/g('icds')[ok]; print(f'downscale: summed {D:.1f}, per run {r.min():.0f}-{r.max():.0f}, median {np.median(r):.0f}; recorded beam triggers / ic_ds x live {(g("nds")[ok]).sum()/(g("icds")[ok]*g("tl")[ok]/g("tf")[ok]).sum():.4f}; events = trigger_live: {(g("N")[ok]-g("tl")[ok]).tolist().count(0)} of {ok.sum()}')
B=np.concatenate([np.load(f'ds_{x}.npy') for x in g('run') if not 170<=x<=176]); Z=np.concatenate([np.load(f'ds_{x}.npy') for x in range(170,177)]); h=np.arange(0,2301,100)
one=lambda A:A[A[:,3]==1]
print('IC amplitude, single pulse, 100 ADC bins from 0'); print(' 56 runs  ',np.histogram(one(B)[:,2],h)[0]); print(' 170-176  ',np.histogram(one(Z)[:,2],h)[0]); print(' 56 runs 400-900 by 25',np.histogram(one(B)[:,2],np.arange(400,901,25))[0])
n=g('g1').sum(); perrun=np.where(ok,g('sca')/np.maximum(g('icds'),1),D); N12=(g('g1')*perrun).sum(); print(f'12Be in downscaled triggers {n}; live, gated 12Be {N12:.3e} +- {100/np.sqrt(n):.1f} % (hardware factor 1000 exactly: {n*1000:.3e})')
nt=2*600*133.322/(1.380649e-23*293)/1e6*100; L=N12*nt/1e27; print(f'target {nt:.4e} /cm2; density check {6.616e-5/1.00794*6.02214e23*100:.4e}; L {L:.1f} /mb  (142+143: {(g("g1")[:2]*D).sum()*nt/1e27:.1f}, 170-176: {(g("g1")*perrun)[bl].sum()*nt/1e27:.1f})')
gm=(g('g1')*perrun); bad=0
for x in (142,150,200,218):
    try: e=uproot.open(f'/home/yassid/a1954_Be12_reco_s1/run_{x:04d}_reco.root')['cbmsim'].num_entries; print('reco entries',x,e,'raw',T[g('run')==x][0,1])
    except Exception as q: print(x,q)
np.savetxt('lumi_per_run.txt',np.c_[g('run'),g('g1'),perrun,gm*nt/1e27],fmt='%d %d %.1f %.3f')
