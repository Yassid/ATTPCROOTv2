"""~6 MeV group: DWBA for 5.958 2+, 5.960 1-, 6.179 0+ (deck of grid.py). the 2- (6.263) is not reachable with an S=0 pair in one step"""
import sys; from dwba import *; from concurrent.futures import ThreadPoolExecutor as T
from scipy.optimize import nnls
J=[("g_5.96_2+_p",5.958,2,1,2,1),("g_5.96_2+_sd",5.958,2,1,2,2),("g_5.96_1-_p",5.960,1,-1,1,2),("g_6.18_0+_p",6.179,0,1,0,2),("g_6.18_0+_sd",6.179,0,1,0,3)]
def go(j):
    t,x,Jj,par,L,nn=j; t+="_nominal"; d=deck(ex=x,J=Jj,par=par,L=L,nn=nn).replace("ip1=0 ip2=0 ip3=0","ip1=1 ip2=-1 ip3=5").replace("centre=0.0","centre=0.0 cutl=3")
    d=d.replace(" &pot /"," &pot kp=5 type=0 p(1:3)=10.0 0.0 1.25 /\n &pot kp=5 type=1 p(1:3)=53.0 1.25 0.65 /\n &pot kp=5 type=2 p(1:6)=0 0 0 13.5 1.25 0.47 /\n &pot /",1)
    os.makedirs("runs/"+t,exist_ok=True); open(f"runs/{t}/in","w").write(d); subprocess.run("fresco<in>out 2>&1",shell=True,cwd="runs/"+t); a=np.array([list(map(float,l.split()[:2])) for l in open(f"runs/{t}/fort.202") if re.match(r"\s*[\d.]",l)]); return t,a
C=dict(T(5).map(go,J)); O=os.path.expanduser('~/a1954_Be12_reco_fb/ang_mb/'); p=np.loadtxt(O+'mbt_6.0.txt'); p=p[p[:,6]==0]; y=p[:,2]; lo,hi=y-p[:,3],p[:,4]-y; print('points',len(p))
def bn(a): 
    o=[]
    for u,v in p[:,:2]: t=np.linspace(u,v,25); s=np.sin(np.radians(t)); o.append((np.interp(t,a[:,0],a[:,1])*s).sum()/s.sum())
    return np.array(o)
W={t:bn(a) for t,a in C.items()}
def fit(ts):
    e=(lo+hi)/2
    for _ in range(30):
        c,_r=nnls(np.array([W[t] for t in ts]).T/e[:,None],y/e); m=sum(k*W[t] for k,t in zip(c,ts)); e=np.where(m>y,hi,lo)
    return c,(((y-m)/e)**2).sum(),m
def wr(nm,ts,c,q,dof):
    x=C[ts[0]][:,0]; z=sum(k*C[t][:,1] for k,t in zip(c,ts)); open(O+f'mb_cv_6.0_{nm}.txt','w').write(f'{q:.1f} {dof}\n'+''.join(f'{a:.2f} {b:.6f}\n' for a,b in zip(x,z)))
for t in C: c,q,m=fit([t]); wr(t.split('_')[2-0] if 0 else t[2:-8],[t],c,q,len(p)-1); print(t,'peak theory mb/sr %.3f'%C[t][:,1].max(),'scale %.2f chi2 %.1f/%d'%(c[0],q,len(p)-1),m.round(2))
for tag in ('p','sd'):
    ts=[f'g_5.96_2+_{tag}_nominal','g_5.96_1-_p_nominal',f'g_6.18_0+_{tag}_nominal']; c,q,m=fit(ts); wr('sum_'+tag,ts,c,q,len(p)-3); 
    fr=[k*W[t] for k,t in zip(c,ts)]; print('SUM',tag,'scales 2+,1-,0+',c.round(2),'chi2 %.1f/%d'%(q,len(p)-3)); print('   data',y.round(2)); [print('   ',t[2:9],f.round(2)) for t,f in zip(ts,fr)]
    for j,n in enumerate(('2+','1-','0+')): 
        if c[j]>0: wr(f'part_{tag}_{n}',[ts[j]],[c[j]],q,len(p)-3)
    for d in range(3): s=[t for i,t in enumerate(ts) if i!=d]; c2,q2,_=fit(s); print('   without',('2+','1-','0+')[d],'chi2 %.1f'%q2,c2.round(2))
