exec(open('pidfate.py').read().split("G=Path(")[0]); import uproot
o=K=='outside gate'; L,H_=o&(R<1),o&(R>=1); fo=K=='found'
b=np.arange(-1,12.6,.5); print('Ex 0.5 MeV bins from -1'); 
for n,m in (('found',fo),('left of gate',L),('right of gate',H_)): print(f'{n:14s} {m.sum():4d}',np.histogram(F[m,2],b)[0])
pk=lambda m:(((F[m,2]>5.5)&(F[m,2]<6.9)).sum(),((F[m,2]>7.2)&(F[m,2]<8.1)).sum(),((F[m,2]>8.1)&(F[m,2]<12.5)).sum())
for n,m in (('found',fo),('left',L),('right',H_)): a=pk(m); print(f'{n:6s} ~6 / 7.5 / 8.1-12.5: {a}  ratio 6 to high {a[0]/max(a[2],1):.2f}')
print('simulation, embedded in Spyral hosts, truth tritons with brho .8-1.45 and theta 10-42: left / in / right of the gate')
xs=float(open('/home/yassid/a1954_Be12_sim_embB/xscale.txt').read())
for n in ('EX06000','EX07542','EX09560','EX11500'):
    t=uproot.open(f'/home/yassid/a1954_Be12_sim_embB/gated/{n}_gate.root')['trk'].arrays(library='np'); p=180-t['polar']; m=(t['valid']>0)&(t['ftriton']>.6)&(t['brho']>.8)&(t['brho']<1.45)&(p>10)&(p<42); r=xs*t['sqrtdedx'][m]/y(t['brho'][m])/.8923; g=t['ingate'][m]>0; print(n,m.sum(),'%.3f %.3f %.3f'%((~g&(r<1)).mean(),g.mean(),(~g&(r>=1)).mean()))
for l,a,c in (("Ex<4.3",-1,4.3),("~6",5.4,6.9),("7-12.5",7,12.5)):
    m=(F[:,2]>a)&(F[:,2]<c)&np.isin(K,['found','outside gate','in gate, no good fit','fitted, other KE/theta']); print('data',l,m.sum(),'left %.3f right %.3f'%((L&m).sum()/m.sum(),(H_&m).sum()/m.sum()))
