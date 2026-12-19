import collections
exec(open('ana.py').read().split("W=[")[0]); L=collections.defaultdict(list)
for (r,i),e in sorted(ev.items()):
    if len(e['t'])!=1: continue
    t=e['t'][0]
    if t[3]>0 and ((10<t[1]<42 and 10<t[2]<30) or any(x[7]==1 and 14<x[8]<22 and x[3]>60 for x in e['x'])): L[r].append(i)
for r,v in L.items(): open(f'ang/list_{r}.txt','w').write('\n'.join(map(str,v))+'\n')
print(len(L),'runs',sum(map(len,L.values())),'events')
