"""templates and acceptance lists with the data's vertex cut (true z >= 116.1 mm from the window). nreac stays the number over the full 100 cm, so the luminosity stays the 100 cm one"""
import uproot,numpy as np,glob,os,re,sys
src=open('/home/yassid/a1954_Be12_sim_emb/export.py').read(); exec(src[src.index('u=931'):src.index("O='")]); Z=116.1
for tag,dr in (('embz','emb'),('embBz','embB')):
    D=f'/home/yassid/a1954_Be12_sim_{dr}/ana/'
    for f in sorted(glob.glob(D+'*_genfit.root')):
        b=os.path.basename(f)
        if re.search(r'_c\d_genfit',b): continue
        e=int(b[2:7]) if b.startswith('EX') else (0 if 'gs' in b else 3368); t=uproot.open(f)['ev'].arrays(['z','fit','ke','th','c2','thcmT'],library='np'); m=(t['fit']>=1)&(t['c2']<=5)&(t['z']>=Z)
        with np.errstate(invalid='ignore'): x=Ex(155-9.1*(t['z'][m]-500)/1000,t['th'][m],t['ke'][m])
        k=np.isfinite(x)
        with open(f'csv/sim_{e:05d}_{tag}.csv','w') as o: o.write(f"# nreac {len(t['z'])}\nex,th,ke\n"); np.savetxt(o,np.c_[x[k],t['th'][m][k],t['ke'][m][k]],delimiter=',',fmt='%.4f')
        n={'pt_gs':'gs','pt_ex3368':'ex3368'}.get(b[:-12],b[:-12]); k=m&(t['ke']>10)&(t['ke']<30)&(t['th']>10)&(t['th']<42)
        if tag=='embz': np.savetxt(f'acc/acc_{n}_hdb.txt',np.c_[t['thcmT'][k],t['th'][k],t['ke'][k]],fmt='%.3f')
