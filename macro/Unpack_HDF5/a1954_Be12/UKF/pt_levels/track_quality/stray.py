"""Does the 9.5 MeV peak survive stray-hit removal? Same production GENFIT fit, arms: ctrl (re-clustered only), repo rule, circle rule, TC repo rule."""
import numpy as np
u=931.49401
def Ex(T,th,k):
    mB,mp,mt,m4=12.026921*u,1.007825*u,3.016049*u,10.013534*u; E=T+mB+mp-k-mt; P=np.sqrt(T*T+2*T*mB); p=np.sqrt(k*k+2*k*mt); return np.sqrt(np.abs(E*E-(P*P+p*p-2*P*p*np.cos(np.radians(th)))))-m4
def load(n):
    a,b=(.71,-.013) if n.startswith('tc') else (.65,-.041); I={}
    for l in open(f'stray/in/{n}.idx'): q=l.split(','); I[(int(q[0]),int(q[3]))]=(int(q[1]),int(q[2]),int(q[4]),int(q[5]))
    R={}
    for l in open(f'stray/{n}.csv'):
        q=l.split(','); k=(int(q[0]),int(q[1])); ke,th,phi,vz,c2=map(float,q[2:7]); t=th-a-b*(ke-20)
        if k in I and np.isfinite([ke,th,vz,c2]).all(): R[k]=(Ex(155-9.1*(vz-500)/1000,t,ke),t,ke,vz,c2,phi,*I[k])   # run entry nrem nhit
    return R
A={n:load(n) for n in ('hdb_ctrl','hdb_repo','hdb_circ','tc_repo')}
ok=lambda v,lo=15:v[4]<5 and v[3]>0 and lo<v[1]<42 and 10<v[2]<30
print("windows: valley 8.5-9 | peak 9.25-10 | above 10-10.75;  histogram Ex 5..13 by 0.25")
for lo in (15,10):
    for n,R in A.items():
        x=np.array([v[0] for v in R.values() if ok(v,lo)]); w=lambda a,b:((x>=a)&(x<b)).sum(); md=lambda a,b:np.median(x[(x>a)&(x<b)])
        print(f"th>{lo} {n:9s} fitted {len(R):4d} sel {len(x):4d} gs {w(-1,1)} at {md(-1,1):+.2f}, 3.37 {w(2.6,4.2)} at {md(2.6,4.2):.2f}, 6 at {md(5.5,6.9):.2f} | v {w(8.5,9)} p {w(9.25,10)} a {w(10,10.75)} |",np.histogram(x,32,(5,13))[0])
        if lo==15: np.savetxt(f'stray/ex_{n}.txt',x)
        open(f'../a1954_Be12_globalfit/csv/data_{n}.csv','w').write("ex,th,ke\n"+"".join(f"{v[0]:.4f},{v[1]:.3f},{v[2]:.3f}\n" for v in R.values() if v[4]<5 and v[3]>0))
C=A['hdb_ctrl']
for n in ('hdb_repo','hdb_circ'):
    R=A[n]; K=[k for k,v in C.items() if ok(v) and 9<=v[0]<10.2]; f=[(C[k],R[k]) for k in K if k in R]; d=np.array([b[0]-a[0] for a,b in f]); r=np.array([b[8] for a,b in f])
    print(f"\n{n}: {len(K)} control events at 9-10.2, {len(f)} refitted; hits removed from {np.sum(r>0)}; dEx median {np.median(d):+.3f}, |dEx|>0.5: {np.sum(abs(d)>.5)}, still 9-10.2 and selected: {sum(ok(b) and 9<=b[0]<10.2 for a,b in f)}; chi2 median {np.median([a[4] for a,b in f]):.3f} -> {np.median([b[4] for a,b in f]):.3f}")
    inn=[k for k,v in R.items() if ok(v) and 9<=v[0]<10.2 and not(k in C and ok(C[k]) and 9<=C[k][0]<10.2)]; print(f"   moved in from outside: {len(inn)}")
T=A['tc_repo']; by={}
for v in T.values(): by.setdefault(v[6],[]).append(v)
for n in ('hdb_ctrl','hdb_repo','hdb_circ'):
    d=[]
    for v in A[n].values():
        if not(ok(v) and 9<=v[0]<10.2): continue
        m=[t for t in by.get(v[6],[]) if abs((t[5]-v[5]+180)%360-180)<15 and abs(t[3]-v[3])<80 and abs(t[1]-v[1])<8]
        if m: d.append(min((t[0]-v[0] for t in m),key=abs))
    d=np.array(d); print(f"{n} vs TC at 9-10.2: {len(d)} matched, |dEx|>0.5 in {np.sum(abs(d)>.5)}, 68% half-width {(np.percentile(d,84)-np.percentile(d,16))/2:.2f}")
