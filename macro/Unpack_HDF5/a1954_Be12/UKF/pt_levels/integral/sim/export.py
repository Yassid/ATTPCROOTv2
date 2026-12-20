"""ana/*_genfit.root (one row per generated reaction) -> ana dir csv/sim_<keV>_intsim.csv, same recipe as export_sim.C:
fit converged, chi2/ndf <= 5, Ex with Ebeam(z_true) = 155 - 9.1 (z - 500)/1000, no theta correction."""
import glob, re, numpy as np, uproot, os
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))))-M4
O='/home/yassid/a1954_Be12_reco_int/ana/csv/'
for f in sorted(glob.glob('/home/yassid/a1954_Be12_sim_int/ana/*_genfit.root')):
    b=os.path.basename(f)
    if re.search(r'_c\d_genfit',b): continue
    e=int(b[2:7]) if b.startswith('EX') else (0 if 'gs' in b else 3368)
    t=uproot.open(f)['ev'].arrays(['z','fit','ke','th','c2'],library='np'); m=(t['fit']>=1)&(t['c2']<=5)
    with np.errstate(invalid='ignore'): x=Ex(155-9.1*(t['z'][m]-500)/1000,t['th'][m],t['ke'][m])
    k=np.isfinite(x); out=f'{O}sim_{e:05d}_intsim.csv'
    with open(out,'w') as o:
        o.write(f"# nreac {len(t['z'])}\nex,th,ke\n"); np.savetxt(o,np.c_[x[k],t['th'][m][k],t['ke'][m][k]],delimiter=',',fmt='%.4f')
    print(f"{e/1000:6.3f} reac {len(t['z'])} kept {k.sum()} ({100*k.sum()/len(t['z']):.1f} %)")
