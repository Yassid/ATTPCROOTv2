"""low dE/dx tail (ratio<0.8) of simulated tritons: where? plain sim (int, fb) and embedded"""
exec(open('pidfate.py').read().split("G=Path(")[0]); import uproot
def get(d,names,xs=.9883,gd='gated'):
    o=[]
    for n in names:
        t=uproot.open(f'/home/yassid/a1954_Be12_sim_{d}/{gd}/{n}_gate.root')['trk'].arrays(library='np'); z=uproot.open(f'/home/yassid/a1954_Be12_sim_fb/ana/{n}_genfit.root')['ev'].arrays(library='np')
        L=np.loadtxt(f'/home/yassid/a1954_Be12_sim_emb0/reco/{n}_reco.root.txt'); zz={int(a[0]):(a[1],a[2]) for a in L}; k={round(float(q),1):(a,b) for q,a,b in zip(z['z'],z['keT'],z['thT'])}
        p=180-t['polar']; m=(t['valid']>0)&(t['ftriton']>.6)&(t['nlab']>=60)&(p>10)&(p<42)&(t['brho']>.8)&(t['brho']<1.45)
        for i in np.where(m)[0]:
            q=zz.get(int(t['entry'][i])); 
            if q is None: continue
            w=k.get(round(q[0],1),(np.nan,np.nan)); o.append((xs*t['sqrtdedx'][i]/y(t['brho'][i])/.8923,q[0],w[1],w[0],t['npts'][i]/q[1],t['brho'][i]/(np.sqrt(w[0]**2+2*w[0]*MT)/299.792458),p[i]))
    return np.array(o)
N=['EX06000','EX07000','EX07542','pt_gs_c0','pt_ex3368_c0']
for d,l in (('int','plain, old finder'),('fb','plain, baseline'),('emb','our hosts'),('embB','Spyral hosts')):
    a=get(d,N,gd='gated_v2' if d=='int' else 'gated'); print(f'{l:18s} n {len(a)} ratio<.8: {(a[:,0]<.8).mean():.3f}   .8-.9: {((a[:,0]>.8)&(a[:,0]<.9)).mean():.3f}')
T=a[:,0]<.8
def prof(l,c,b): print(f'{l:22s}',' '.join(f'{lo:g}-{hi:g}: {T[(a[:,c]>=lo)&(a[:,c]<hi)].mean():.2f} ({((a[:,c]>=lo)&(a[:,c]<hi)).sum()})' for lo,hi in zip(b[:-1],b[1:]) if ((a[:,c]>=lo)&(a[:,c]<hi)).sum()>10))
print('tail fraction (Spyral hosts) versus'); prof('z true',1,[0,100,200,300,400,500,600,700,800,900]); prof('theta true',2,[10,15,20,25,30,35,42]); prof('KE true',3,[8,12,16,20,24,28,34]); prof('track hits / triton hits',4,[0,.3,.5,.7,.8,.9,1.,1.2,2]); prof('brho reco/true',5,[0,.7,.85,.95,1.05,1.15,1.5,5])
