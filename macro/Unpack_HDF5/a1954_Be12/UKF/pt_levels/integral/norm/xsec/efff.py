"""trigger efficiency below 26 deg from the forward simulation, same pulse model as effm.py; also vertex factor of the KE > 6 extra points"""
import os,sys; src=open('effm.py').read(); src=src.replace("glob.glob('sat/ps[Ep][Xt]*.txt')","[]").replace("cm=np.concatenate","0 and np.concatenate") if 0 else src
src=src.replace("(x-483)","(x-TH)").split("S=[]\n")[0]; TH=483.; exec(src)
U=[]
for n in ('EX03368','EX06000','EX07371','EX07542','EX09560','EX08000'):
    if not os.path.exists(f'sat/reco/f{n}.ok'): print('not ready',n); continue
    a=np.loadtxt(f'sat/pf{n}.txt'); w=np.loadtxt(f'sat/wf{n}.txt'); e=uproot.open(f'/home/yassid/a1954_Be12_sim_fwd/ana/{n}_genfit.root')['ev'].arrays(library='np'); th=180-w[:,7]; kt=np.sqrt((w[:,6]*299.79)**2+mt*mt)-mt; ing=G.contains_points(np.c_[w[:,5]*.9883,w[:,6]]); ix={int(x):j for j,x in enumerate(a[:,0])}
    for cut,tl,kl in ((0,10,10),(1,6,6)):
        g=ing&(th>tl)&(th<42)&(kt>kl)&(kt<30); i=np.unique(w[g,0].astype(int)); i=i[e['z'][i]>=116.1]; U.append((float(n[2:])/1000,cut,e['thcmT'][i],design(a[[ix[x] for x in i],3:]/1e6/XS2,nb)))
    ok=(e['fit']>=1)&(e['c2']<=5)&(e['th']>6)&(e['th']<42)&(e['ke']>6)&(e['ke']<30)&(e['thcmT']>=10)&(e['thcmT']<15); print(n,'extra point 10-15: accepted',ok.sum(),'vertex factor all/with cut %.3f'%(ok.sum()/(ok&(e['z']>=116.1)).sum()))
CM=np.concatenate([u[2] for u in U]); EX=np.concatenate([np.full(len(u[2]),u[0]) for u in U]); CT=np.concatenate([np.full(len(u[2]),u[1]) for u in U]); XS=np.concatenate([u[3] for u in U])
body=open('effm.py').read().split("def run(")[1].split("bins=")[0]; exec('def run('+body); ok=m<1650; R={}
for TH in (483.,494.):
    el=eps(np.exp(ln))
    for tr,l in ((ok,'all'),(ok&be,'be')):
        E=run(tr)[0]; B=[run(tr,True)[0] for _ in range(12)]; R[(TH,l)]=(E,B)
def out(nm,z): 
    v=[R[k][0][z].mean() for k in R]; s=[np.std([b[z].mean() for b in R[k][1]]) for k in R]; print(f'{nm}: n {z.sum()} eff {np.mean(v):.3f} (models {min(v):.3f}-{max(v):.3f}, stat {np.mean(s):.3f}, sim {R[(483.,"all")][0][z].std()/max(z.sum(),1)**.5:.3f})')
for x in np.unique(EX):
    for (u,v) in ((12,20),(20,26)): out(f'Ex {x:.2f} adopted cuts {u}-{v}',(EX==x)&(CT==0)&(CM>=u)&(CM<v))
    out(f'Ex {x:.2f} KE>6 lab>6 10-15',(EX==x)&(CT==1)&(CM>=10)&(CM<15))
