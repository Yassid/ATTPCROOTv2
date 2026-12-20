exec(open('ana.py').read().split("W=[")[0])
with open('frag_list.txt','w') as f:
    n=0
    for (r,i),e in sorted(ev.items()):
        if len(e['t'])!=1 or e['t'][0][3]<=0: continue
        for x in e['x']:
            if x[7]==1 and x[0]>=60 and x[3]>60 and 4<x[10]<30 and .7<x[9]<1.9 and x[5]>750 and 14<x[8]<22 and -75<x[4]-e['t'][0][3]<40: f.write(f"{r} {i} {int(x[0])} {x[1]:.0f}\n"); n+=1
print(n,"fragments")
