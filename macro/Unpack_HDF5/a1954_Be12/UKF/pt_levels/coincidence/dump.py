import numpy as np
exec(open('ana.py').read().split("W=[")[0])
fa=open('p_all.txt','w'); ft=open('p_trk.txt','w')
ok=lambda t:10<t[1]<42 and 10<t[2]<30 and t[3]>0
for e in ev.values():
    if len(e['t'])!=1: continue
    t=e['t'][0]
    if ok(t): fa.write(f"{t[0]}\n")
    if t[3]<=0: continue
    for x in e['x']:
        if x[7]==1 and x[0]>=60 and x[3]>60 and 4<x[10]<30 and .7<x[9]<1.9 and x[5]>750:
            dz=x[4]-t[3]; ft.write(f"{t[0]} {int(ok(t))} {x[9]} {x[8]} {dz} {int(14<x[8]<22 and -75<dz<40)}\n")
