"""Forward breakup tracks in coincidence with the triton: species, common vertex, Ex. Loose on Ex, cuts only on the extra track."""
import numpy as np
src=open('ana.py').read().split("W=[")[0]; exec(src)
C=299.792458; u=931.49401
def beta(br,Z,m): p=br*Z*C; return p/np.hypot(p,m)
# dE/dx scale from the fitted tritons' own gate centre line (sqrtdEdx ~ k/beta) : k from triton gate mid-points
gate=[(2.8,7.1),(1.68,6.9),(1.19,10.6),(0.86,16.6),(0.6,23.5)]
mid=[(1.09,12.9),(0.86,16.6)]; kt=np.mean([s*beta(b,1,3.016*u) for b,s in mid]); print(f"triton gate centre gives sqrtdEdx = Z*{kt:.2f}/beta (no log term)")
for b in (1.0,1.2,1.4): print(f" Brho {b}: expected sqrtdEdx  alpha {2*kt/beta(b,2,4.0015*u):.1f}  6He {2*kt/beta(b,2,6.0178*u):.1f}  9Be {4*kt/beta(b,4,9.0100*u):.1f}")
R=[]; 
for k,e in ev.items():
    if len(e['t'])!=1: continue
    t=e['t'][0]
    for x in e['x']:
        if x[7]==1 and x[0]>=60 and x[3]>60 and 4<x[10]<30 and .7<x[9]<1.9 and x[5]>750: R.append((k,t,x))
R=[r for r in R if r[1][3]>0]
print(len(R),"forward long tracks with any triton (vz>0), no vertex cut"); s=np.array([r[2][8] for r in R]); print("sqrtdEdx hist 0..50 by 2:",np.histogram(s,25,(0,50))[0])
A=[r for r in R if 14<r[2][8]<22]; dz=np.array([r[2][4]-r[1][3] for r in A]); print("Z=2-like (14-22):",len(A),"| start z - triton vz, -600..600 by 50:",np.histogram(dz,24,(-600,600))[0])
B=[r for r in A if -75<r[2][4]-r[1][3]<40]; print("common vertex (-75..+40 mm):",len(B)," accidental estimate from -375..-75 and 40..340 scaled:",round((((dz>-375)&(dz<=-75))|((dz>=40)&(dz<340))).sum()*115/600,1))
br=np.array([r[2][9] for r in B]); th=np.array([r[2][10] for r in B]); print("Brho hist .7..1.9 by .1:",np.histogram(br,12,(.7,1.9))[0]); print("theta hist 4..24 by 2:",np.histogram(th,10,(4,24))[0])
for nm,f in (("theta_t 10-42, KE 10-30",lambda t:10<t[1]<42 and 10<t[2]<30),("theta_t 10-42, KE 5-40",lambda t:10<t[1]<42 and 5<t[2]<40)):
    x=[r[1][0] for r in B if f(r[1])]; al=[e['t'][0][0] for e in ev.values() if len(e['t'])==1 and f(e['t'][0]) and e['t'][0][3]>0]
    h,_=np.histogram(x,18,(-2,16)); g,_=np.histogram(al,18,(-2,16)); print(nm,"\n  Ex bin low:"," ".join(f"{i:4d}" for i in range(-2,16)),"\n  tagged    :"," ".join(f"{i:4d}" for i in h),"\n  all       :"," ".join(f"{i:4d}" for i in g))
    print("  tagged Ex 7-12:",sorted(round(v,2) for v in x if 5<v<12))
