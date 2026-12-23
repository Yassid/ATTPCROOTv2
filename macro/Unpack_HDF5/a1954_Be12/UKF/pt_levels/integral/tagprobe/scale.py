exec(open('pidfate.py').read().split("G=Path(")[0]); import uproot,h5py,polars as pl
V=json.load(open('/home/yassid/a1954_Be12_reco_int/triton_12Be_int_v2.json'))['vertices']; G=Path(V)
xs=.9883; S=[]
for f in glob.glob('/home/yassid/a1954_Be12_sim_embB/gated/EX0[67]*_gate.root')+glob.glob('/home/yassid/a1954_Be12_sim_embB/gated/pt_*_gate.root'):
    t=uproot.open(f)['trk'].arrays(library='np'); p=180-t['polar']; m=(t['valid']>0)&(t['ftriton']>.6)&(t['nlab']>=60)&(p>10)&(p<42); S.append(np.c_[t['brho'][m],xs*t['sqrtdedx'][m]/y(t['brho'][m])/.8923])
S=np.concatenate(S); cl=(F[:,2]<6.9)&(F[:,2]>-1)&(F[:,8]/np.maximum(F[:,9],1)>.6)&(F[:,10]>0)
print('ratio to the triton line (percentiles 5 16 50 84 95). data = Spyral tritons with Ex<6.9, no GENFIT gate')
for a,b in ((.8,.9),(.9,1.),(1.,1.1),(1.1,1.2),(1.2,1.3),(1.3,1.45)):
    d=R[cl&(F[:,13]>a)&(F[:,13]<b)]; s=S[(S[:,0]>a)&(S[:,0]<b),1]; xx=[x for x in np.arange(5,60,.05) if G.contains_point((x,(a+b)/2))]; e=min(xx)/y((a+b)/2)/.8923
    print(f'brho {a:.2f}-{b:.2f} gate left edge {e:.2f} | data n {len(d):3d}',np.percentile(d,[5,16,50,84,95]).round(2),f'| sim n {len(s):4d}',np.percentile(s,[5,16,50,84,95]).round(2),'| sim below edge %.2f'%(s<e).mean(),'| data/sim median %.3f +- %.3f'%(np.median(d)/np.median(s),1.25*np.std(d)/np.sqrt(len(d))))
