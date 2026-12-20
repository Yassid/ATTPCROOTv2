import numpy as np, itertools, collections
exec(open('ana.py').read().split("W=[")[0]); C=299.792458; M=931.494; mt=3.016049*M
P0=lambda T:np.sqrt(T*T+2*T*12.026921*M)
mult=collections.Counter(); cand=[]; pairs=0
for (r,i),e in sorted(ev.items()):
    if e['t'][0][3]<30: continue
    nT=len(e['t']); X=e['x']       # with nT>1 the extras already contain the gated tracks themselves
    v=e['t'][0][3]; good=[x for x in X if x[0]>=15 and x[2]<80 and x[3]>50 and -90<x[4]-v<120]
    n=len(good)+(1 if nT==1 else 0); mult[min(n,6)]+=1
    if nT==2 and n==2: pairs+=1
    if n<3: continue
    th=[round(x[10]) if x[7]==1 else None for x in good]; s=[round(x[8],1) for x in good]; br=[round(x[9],2) for x in good]
    fwd=[x for x in good if (x[7]==1 and x[10]<20 and x[8]>12) or (x[7]==0 and x[3]<120 and x[5]-x[4]>60)]
    cand.append((r,i,nT,n,len(fwd),e['t'][0],th,s,br,[int(x[0]) for x in good]))
print("distinct tracks from one vertex, vz>30:",dict(sorted(mult.items()))," events where both tracks pass the triton gate:",pairs)
print("\n>=3 distinct tracks:",len(cand)); print(" of which all valid tracks forward (<35 deg):",sum(all(t is None or t<35 for t in c[6]) for c in cand))
for c in sorted(cand,key=lambda c:-c[4]): print(c[0],c[1],f"gatedT {c[2]} tracks {c[3]} fwd-heavy {c[4]} | Ex {c[5][0]:.1f} KE {c[5][2]:.1f} th {c[5][1]:.1f} vz {c[5][3]:.0f} | th",c[6],"s",c[7],"Br",c[8],"n",c[9])
