"""mesh trigger efficiency from events that the downscaled beam trigger recorded anyway: tracks in type 3 (mesh fired) over types 2+3, elastic-like protons (any beam: same MeV/u, m/M small change) and other tracks"""
import numpy as np,glob,os
exec(open('/home/yassid/spyral_be12/runpid/runpid.py').read().split("rng=")[0]); B=[]; nrun=0
for f in sorted(glob.glob('trg/*.ok')):
    r=int(os.path.basename(f)[:-3]); a=np.loadtxt(f'trg/{r}.txt'); a=a[a[:,1]>=0]; s=np.load(f'/home/yassid/a1954_Be12_reco_fb/norm/ds_{r}.npy'); o={142:10,212:6}.get(r,0); T={int(q[4])+o:(q[1],q[2]) for q in s}; nrun+=1
    B+=[(r,*T[int(q[0])],*q) for q in a if int(q[0]) in T]
B=np.array(B,float); ty,ic,sd,b,th,n=B[:,1],B[:,2],B[:,4],B[:,5],180-B[:,6],B[:,7]; r=sd/y(b,1.00728); mp=938.27; p=b*299.79; ke=np.sqrt(p*p+mp*mp)-mp; kel=44*np.cos(np.radians(th))**2
pr=(r>.5)&(r<1.55)&(b>.1)&(b<1.1); el=pr&(abs(ke-kel)<.2*kel+.6)&(th>40)&(th<87); print('runs',nrun,'tracks in beam triggers: type 2',(ty==2).sum(),'type 3',(ty==3).sum())
def row(l,m): a,c=(m&(ty==3)).sum(),(m&(ty==2)).sum(); e=(a+.0)/max(a+c,1); print(f'{l:34s} fired {a:4d} missed {c:4d}  eff {e:.2f} +- {np.sqrt(max(e*(1-e),.25/max(a+c,1))/max(a+c,1)):.2f}')
row('all valid tracks',b>0); row('proton band',pr); row('elastic-like p',el); row('d/t/He side ratio>1.55',(r>1.55)&(b>.1)&(b<2.3))
for u,v in ((.1,.18),(.18,.22),(.22,.26),(.26,.3),(.3,.35),(.35,.45),(.45,1.1)): row(f'  elastic p, Brho {u}-{v} KE {((u*299.79)**2)/2/mp:.1f}-{((v*299.79)**2)/2/mp:.1f}',el&(b>=u)&(b<v))
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); g=G.contains_points(np.c_[sd,b])&(th>10)&(th<42)&(b>.8)&(b<1.5); row('triton gate, lab 10-42, KE 10-30',g); row('  same, 12Be IC',g&(ic>500)&(ic<800)); row('12Be IC elastic',el&(ic>500)&(ic<800)); w=(th>10)&(th<42)&(b>.8)&(b<1.5)
for u,v in ((0,8),(8,12),(12,16),(16,20),(20,30),(30,60)): row(f'  lab 10-42 Brho .8-1.5 sqrt(dE/dx) {u}-{v}',w&(sd>=u)&(sd<v))
print('--- tracks: ratio to p line hist .25 steps 0-4, fired / missed'); q=(b>.1)&(b<2.3)
for t in (3,2): print(int(t),np.histogram(r[q&(ty==t)],np.arange(0,4.1,.25))[0])
print('sqrt(dE/dx) by 5 from 0'); [print(t,np.histogram(sd[ty==t],np.arange(0,61,5))[0]) for t in (3,2)]
print('lab angle by 15'); [print(t,np.histogram(th[ty==t],np.arange(0,181,15))[0]) for t in (3,2)]
print('n points by 50'); [print(t,np.histogram(n[ty==t],np.arange(0,1001,50))[0]) for t in (3,2)]
