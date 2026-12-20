import numpy as np, itertools
exec(open('ana.py').read().split("W=[")[0]); C=299.792458; mt=3.016049*931.494
zs=[e['t'][0][3] for e in ev.values() if len(e['x'])+len(e['t'])>=3]; print("triton vz, events with >=3 tracks, -200..1000 by 100:",np.histogram(zs,12,(-200,1000))[0])
zs=[e['t'][0][3] for e in ev.values()]; print("all triton events                                 :",np.histogram(zs,12,(-200,1000))[0])
out=[]; nL=0
for (r,i),e in sorted(ev.items()):
    t=e['t'][0]
    if t[3]<30: continue
    f=[x for x in e['x'] if x[0]>=20 and x[2]<60 and x[3]>60 and -90<x[4]-t[3]<90]
    if len(f)+len(e['t'])-1>=2:
        nL+=1
        print(f"{r} {i} ntrit {len(e['t'])} Ex {t[0]:.1f} KE {t[2]:.1f} th {t[1]:.1f} vz {t[3]:.0f} phi {t[4]:.0f} |"," ; ".join(f"n{x[0]:.0f} r{x[2]:.0f}-{x[3]:.0f} z{x[4]:.0f}-{x[5]:.0f} phi{x[6]:.0f} ok{x[7]:.0f} s{x[8]:.1f} Br{x[9]:.2f} th{x[10]:.0f}" for x in f), "| other T:",[ (round(q[2],1),round(q[1],1),round(q[3])) for q in e['t'][1:]])
print(nL,"gas events with >=3 tracks from one vertex")
