"""tag and probe versus theta_cm: P(Spyral triton is fitted) in data and in the embedding (Spyral hosts), all Ex and two Ex groups"""
import numpy as np,os
exec(open('tagprobe.py').read().split('def sim(')[0]); exec('def tc'+open('/home/yassid/a1954_Be12_reco_fb/exc75/diag.py').read().split('def tc')[1].split('\nC=tc')[0])
c=tc(T[:,4],T[:,3]); ED=[26,39,53,61,75]
def sim(names):
    o=[]
    for q in names:
        for v in ([q] if q.startswith('EX') else [q+f'_c{i}' for i in range(4)]):
            a=uproot.open(f'/home/yassid/a1954_Be12_sim_embB/ana/{v}_genfit.root')['ev'].arrays(library='np'); L=np.loadtxt(f'/home/yassid/a1954_Be12_sim_emb0/reco/{v}_reco.root.txt'); nh={round(z,1):m for z,m in zip(L[:,1],L[:,2])}
            H=np.array([nh.get(round(float(z),1),0) for z in a['z']]); s=(a['keT']>10)&(a['keT']<30)&(a['thT']>10)&(a['thT']<42)&(H>=60); g=(a['fit']>=1)&(a['c2']<=5)&(abs(a['ke']/a['keT']-1)<.15)&(abs(a['th']-a['thT'])<3); o.append(np.c_[tc(a['thT'][s],a['keT'][s]),g[s]])
    return np.concatenate(o)
for l,a,b,ns in (('Ex<6.9',-1,6.9,['pt_gs','pt_ex3368','EX06000']),('Ex 7-8.3',7,8.3,['EX07371','EX07542']),('Ex 8.5-12.5',8.5,12.5,['EX09560','EX11000'])):
    S=sim(ns)
    for u,v in zip(ED[:-1],ED[1:]):
        m=(T[:,2]>a)&(T[:,2]<b)&(c>=u)&(c<v); q=(S[:,0]>=u)&(S[:,0]<v); p=n[m].mean() if m.sum() else np.nan; print(f'{l:12s} cm {u}-{v}: tags {m.sum():3d} found {p:.2f}({np.sqrt(p*(1-p)/max(m.sum(),1)):.2f})  embedded {S[q,1].mean():.2f}  data/sim {p/S[q,1].mean():.2f}')
