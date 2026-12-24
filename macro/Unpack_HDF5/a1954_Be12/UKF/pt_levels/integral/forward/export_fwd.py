"""forward simulation -> csv/sim_*_fwd.csv (nreac scaled to the 2-178 deg range of the baseline templates) and acc/ lists for both simulations, no KE/angle cut"""
import uproot,numpy as np,glob,os,sys; src=open('/home/yassid/a1954_Be12_sim_emb/export.py').read(); exec(src[src.index('u=931'):src.index("O='")])
c=lambda a:np.cos(np.radians(a)); f=(c(2)-c(26))/(c(2)-c(178)); F='/home/yassid/a1954_Be12_sim_fwd/ana/'; B='/home/yassid/a1954_Be12_sim_emb/ana/'
for p in sorted(glob.glob(F+'EX*_genfit.root')):
    e=int(os.path.basename(p)[2:7]); t=uproot.open(p)['ev'].arrays(library='np'); m=(t['fit']>=1)&(t['c2']<=5)
    with np.errstate(invalid='ignore'): x=Ex(155-9.1*(t['z'][m]-500)/1000,t['th'][m],t['ke'][m])
    k=np.isfinite(x)
    with open(f'csv/sim_{e:05d}_fwd.csv','w') as o: o.write(f"# nreac {len(t['z'])/f:.1f}\nex,th,ke\n"); np.savetxt(o,np.c_[x[k],t['th'][m][k],t['ke'][m][k]],delimiter=',',fmt='%.4f')
    q=np.histogram(t['thcmT'],[2,5,10,15,20,26])[0]; g=np.histogram(t['thcmT'][m],[2,5,10,15,20,26])[0]; h=m&(t['ke']>6)&(t['ke']<30)&(t['th']>6)&(t['th']<42); print(f"{e/1000:6.3f} reac {len(t['z'])} | true cm 2-5-10-15-20-26: fitted {np.round(g/q,2)}, KE>6 th>6 {np.round(np.histogram(t['thcmT'][h],[2,5,10,15,20,26])[0]/q,2)} | median Ex {np.median(x[k]):.2f}")
for tag,b,w in (('gs','pt_gs','EX00000'),('ex3368','pt_ex3368','EX03368'),*[(z,z,z) for z in ('EX07371','EX07542','EX09560')]):
    for d,n,o in ((B,b,'acc'),(F,w,'fwd')):
        t=uproot.open(d+n+'_genfit.root')['ev'].arrays(['thcmT','fit','c2','ke','th'],library='np'); m=(t['fit']>=1)&(t['c2']<=5); np.savetxt(f'acc/{o}_{tag}_hdb.txt',np.c_[t['thcmT'][m],t['th'][m],t['ke'][m]],fmt='%.3f')
