"""tag and probe: of the Spyral tritons (IC gate, no railed vertex, in cuts) how many does GENFIT (new, old finder) fit with chi2<5 in the same event, close in KE (15 %) and theta (3 deg)?
Simulation analogue: tritons embedded in Spyral hosts with truth in the same cuts and >= 60 hits; probe = fitted, chi2<5, same closeness to the truth."""
import numpy as np,glob,os,uproot
U=931.494
def maps(m):
    D={}
    for f in glob.glob(f'/home/yassid/spyral_be12/fallback/maps/{m}_*.csv'):
        if os.path.getsize(f):
            for r,e,ke,th,vz in np.loadtxt(f,delimiter=',',ndmin=2).reshape(-1,5): D.setdefault((int(r),int(e)),[]).append((ke,th-.65+.041*(ke-20)))
    return D
N,O=maps('s1'),maps('int'); T=[]
for f in glob.glob('hostsB/sel_*.txt'):
    r=int(f.split('_')[-1][:-4]); L=open(f).read().split('\n'); i=0
    while i<len(L) and L[i]:
        e,x,ke,th,z,n=L[i].split(); i+=1+int(n)
        ke,th,x,z=float(ke),float(th),float(x),float(z)
        if 10<ke<30 and 10<th<42 and z>0 and int(n)>=60: T.append((r,int(e),x,ke,th,z))
hit=lambda D,t:any(abs(k/t[3]-1)<.15 and abs(h-t[4])<3 for k,h in D.get((t[0],t[1]),[]))
T=np.array(T); n=np.array([hit(N,t) for t in T]); o=np.array([hit(O,t) for t in T])
def sim(d,names):
    k=t=0
    for q in names:
        f=f'/home/yassid/a1954_Be12_sim_{d}/ana/{q}_genfit.root'; a=uproot.open(f)['ev'].arrays(library='np'); h={}
        for c in ([q] if q.startswith('EX') else [q+f'_c{i}' for i in range(4)]): h[c]=c
        # per-chunk files keep the sim entry order: join the number of triton hits by z
        for c in h:
            a=uproot.open(f'/home/yassid/a1954_Be12_sim_{d}/ana/{c}_genfit.root')['ev'].arrays(library='np'); L=np.loadtxt(f'/home/yassid/a1954_Be12_sim_{d}/reco/{c}_reco.root.txt'); nh={round(z,1):m for z,m in zip(L[:,1],L[:,2])}
            H=np.array([nh.get(round(float(z),1),0) for z in a['z']]); s=(a['keT']>10)&(a['keT']<30)&(a['thT']>10)&(a['thT']<42)&(H>=60); g=(a['fit']>=1)&(a['c2']<=5)&(abs(a['ke']/a['keT']-1)<.15)&(abs(a['th']-a['thT'])<3); t+=s.sum(); k+=(s&g).sum()
    return k/t
W=[("g.s.",-1,1,['pt_gs']),("3.37",2.4,4.3,['pt_ex3368']),("~6",5.4,6.9,['EX06000']),("7.5",7.0,8.3,['EX07371','EX07542']),("8.5-10.5",8.5,10.5,['EX09000','EX09560','EX10000']),("10.5-12.5",10.5,12.5,['EX11000','EX11500','EX12000'])]
print(f"{'Ex':10s} {'tags':>5s} | new: data  embedded(Spyral hosts) | old: data  embedded")
for l,a,b,ns in W:
    s=(T[:,2]>a)&(T[:,2]<b); k=s.sum(); p,q=n[s].mean(),o[s].mean(); er=lambda p:np.sqrt(p*(1-p)/k)
    print(f"{l:10s} {k:5d} | {p:.2f}({er(p):.2f})  {sim('embB',ns):.2f} | {q:.2f}({er(q):.2f})  {sim('embBold',ns):.2f}")
