"""Where does each Spyral-only track (in cuts, no GENFIT v2 partner) die in the ATTPCROOT chain?"""
import re, numpy as np, collections
L='/home/yassid/spyral_be12/lost2/'
ex=np.loadtxt(L+'ex.txt')[:,0]
fits=collections.defaultdict(list)
for l in open(L+'map_v2.csv'):
    r,e,k,t,z=l.split(','); fits[(int(r),int(e))].append((float(k),float(t),float(z)))
rows=[]
for i,l in enumerate(open(L+'trace.txt')):
    f=l.split(); r,e,ke,th,vz=int(f[0]),int(f[1]),float(f[2]),float(f[3]),float(f[4])
    d=dict(re.findall(r'(IC|pulses|ntrk|best|npts|brho|sqd|pol|valid30|ingate|fitted) (-?[0-9.e+]+)',l)); d={k:float(v) for k,v in d.items()}
    if   not (500<=d['IC']<=800) or d['pulses']!=1: c='1 IC gate (amplitude or pulses)'
    elif d['ntrk']==0 or d['best']>2:            c='2 finder: no matching track'
    elif d['npts']<30:                            c='3 fewer than 30 points'
    elif not d['ingate']:                         c='4 outside v2 PID gate'
    elif not d['fitted']:                         c='5 gated, fit failed or chi2>5'
    else:
        g=fits[(r,e)]; ok=[x for x in g if abs(x[1]-th)<3 and abs(x[0]/ke-1)<.15 and abs(x[2]-vz)<20]
        if ok: c='6 fitted and matching (should have matched?)'
        else:
            gk=min(g,key=lambda x:abs(x[1]-th)/3+abs(x[0]/ke-1)/.15)
            inc=10<gk[1]<42 and 10<gk[0]<30 and gk[2]>=116.1
            c='7 fitted, different kinematics'+(' (GENFIT in cuts)' if inc else ' (GENFIT out of cuts)')
            d['gk']=gk
    rows.append((c,ex[i],ke,th,vz,d))
C=collections.Counter(x[0] for x in rows); n=len(rows)
W=[("all",-9,99),("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
print(f"{'stage':48s}"+"".join(f"{w[0]:>8s}" for w in W))
for c in sorted(C):
    print(f"{c:48s}"+"".join(f"{sum(1 for x in rows if x[0]==c and w[1]<x[1]<w[2]):8d}" for w in W))
print(f"{'total':48s}"+"".join(f"{sum(1 for x in rows if w[1]<x[1]<w[2]):8d}" for w in W))
# details
for c in sorted(C):
    s=[x for x in rows if x[0]==c]
    print(f"\n{c}: n {len(s)}  KE med {np.median([x[2] for x in s]):.1f}  th med {np.median([x[3] for x in s]):.1f}  vz med {np.median([x[4] for x in s]):.0f}",end='')
    if c.startswith('3'): print(f"  npts med {np.median([x[5]['npts'] for x in s]):.0f}",end='')
    if c.startswith('7'):
        dk=[x[5]['gk'][0]-x[2] for x in s]; dt=[x[5]['gk'][1]-x[3] for x in s]; dz=[x[5]['gk'][2]-x[4] for x in s]
        print(f"  GENFIT-Spyral: dKE med {np.median(dk):+.1f} [{np.percentile(dk,16):+.1f},{np.percentile(dk,84):+.1f}]  dth med {np.median(dt):+.1f} [{np.percentile(dt,16):+.1f},{np.percentile(dt,84):+.1f}]  dvz med {np.median(dz):+.0f}",end='')
    if c.startswith('4'):
        print(f"  ATTPCROOT sqd med {np.median([x[5]['sqd'] for x in s]):.2f} brho {np.median([x[5]['brho'] for x in s]):.3f}",end='')
print()
import json; json.dump([(x[0],x[1],x[2],x[3],x[4],{k:v for k,v in x[5].items() if k!='gk'}) for x in rows],open(L+'classified.json','w'))
