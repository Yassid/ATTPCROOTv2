"""Extra tracks per triton event vs Ex. Control = bound 10Be (g.s., 3.37, 6.0)."""
import glob, numpy as np
ev={}
for f in glob.glob('csv/run_*.csv'):
    for l in open(f):
        c=l.strip().split(',')
        if c[0]=='T': ev.setdefault((int(c[1]),int(c[2])),dict(t=[],x=[]))['t'].append([float(v) for v in c[3:]])
        else: ev.setdefault((int(c[1]),int(c[2])),dict(t=[],x=[]))['x'].append([float(v) for v in c[3:]])
for k,e in ev.items():      # extras are repeated once per triton of the event
    u=[]; [u.append(x) for x in e['x'] if x not in u]; e['x']=u
W=[('gs',-1,1),('3.37',2.6,4.2),('6.0',5.5,6.8),('7.5',7.1,8.2),('8.2-9',8.2,9),('9.5',9,10),('10-12',10,12)]
# x: nhit q rmin rmax zmin zmax phi valid sqrtdedx brho theta
def frag(x,vz): return x[0]>=10 and x[3]>45 and x[4]>vz-60 and x[2]<70     # after the vertex, starts near the hole, leaves it
def he(x,vz): return frag(x,vz) and x[7]==1 and x[10]<25
print(f"{'window':8s} {'events':>6s} {'any extra':>10s} {'fragment-like':>14s} {'fwd+PID':>8s} {'>=2 frag':>8s}")
for n,lo,hi in W:
    S=[(k,e) for k,e in ev.items() if len(e['t'])==1 and lo<=e['t'][0][0]<hi and 10<e['t'][0][1]<42 and 10<e['t'][0][2]<30 and e['t'][0][3]>0]
    N=len(S); a=sum(len(e['x'])>0 for _,e in S); b=[sum(frag(x,e['t'][0][3]) for x in e['x']) for _,e in S]; c=sum(any(he(x,e['t'][0][3]) for x in e['x']) for _,e in S); b=np.array(b)
    pc=lambda m:f"{m:3d} {100*m/max(N,1):3.0f}%"
    print(f"{n:8s} {N:6d} {pc(a):>10s} {pc((b>0).sum()):>14s} {pc(c):>8s} {pc((b>1).sum()):>8s}")
for n,lo,hi in W:
    print(f"\n{n}: fragment-like tracks (run ev | Ex th vz | nhit rmax zmin zmax | sqrtdEdx Brho theta)")
    m=0
    for k,e in sorted(ev.items()):
        if len(e['t'])!=1: continue
        t=e['t'][0]
        if not(lo<=t[0]<hi and 10<t[1]<42 and 10<t[2]<30 and t[3]>0): continue
        for x in e['x']:
            if he(x,t[3]) and m<30: m+=1; print(f"  {k[0]} {k[1]:6d} | {t[0]:5.2f} {t[1]:4.1f} {t[3]:4.0f} | {x[0]:3.0f} {x[3]:4.0f} {x[4]:4.0f} {x[5]:4.0f} | {x[8]:5.1f} {x[9]:.2f} {x[10]:4.1f}")
