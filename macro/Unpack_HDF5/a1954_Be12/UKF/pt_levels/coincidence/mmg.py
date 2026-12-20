"""Missing mass 12Be(p,t f)X with GENFIT fragments (vertex kinematics, a and 6He hypotheses)."""
import glob, numpy as np
exec(open('mm2.py').read().split("R=np.load")[0])
exec(open('ana.py').read().split("W=[")[0]); evT=ev
def T(d):
    o={}
    for f in glob.glob(d+'/run_*.csv'):
        for l in open(f):
            c=l.split(',')
            if c[0]=='T': o.setdefault((int(c[1]),int(c[2])),[]).append([float(v) for v in c[3:]])
    return o
H=T('csv_hdb'); F={}
for l in open('fit/fits.csv'):
    c=l.strip().split(','); v=[float(x) for x in c[4:]]; F.setdefault((c[0],int(c[2]),int(c[3])),v)   # chi2 | ke th ph | keX thX phX | vx vy vz
rows=[]
for l in open('frag_list.txt'):
    r,i=map(int,l.split()[:2]); a,h,t=(F.get((k,r,i)) for k in ("alpha","he6","triton"))
    if not(a and h and t) or a[0]>5 or h[0]>5 or t[0]>5: continue
    tc=evT[(r,i)]['t'][0]; hd=H.get((r,i)); hd=hd[0] if hd and len(hd)==1 else None
    pa=np.sqrt(a[4]**2+2*a[4]*ma); ph=np.sqrt(h[4]**2+2*h[4]*m6); s=[]
    for q in (tc,hd):
        if q is None: s+= [np.nan]*5; continue
        pt=t[6]; f=lambda p,th,fi,m: mm(np.array([q[1]]),np.array([q[2]]),np.array([pt]),np.array([t[9]]),np.array([p/2/C]),np.array([th]),np.array([fi]),m)[0]
        s+=[q[0],q[1],q[2],f(pa,a[5],a[6],ma)-m6,f(ph,h[5],h[6],m6)-ma]
    rows.append([r,i,a[0],h[0],pa/2/C,a[5],wrap(a[6]-t[6])%360,t[9],a[9],*s])
D=np.array(rows); np.savetxt('mmg.txt',D,fmt='%.4f'); print(len(D),"events; with HDBSCAN triton",np.isfinite(D[:,14-0]).sum())
print("dphi 16/50/84",np.percentile(D[:,6],[16,50,84]),"dz vertex frag-trit",np.percentile(D[:,8]-D[:,7],[16,50,84]))
b=D[:,4]
for nm,o in (("TC",9),("HDB",14)):
    ok=np.isfinite(D[:,o])&(D[:,o+2]>10)&(D[:,o+2]<30)&(D[:,o+1]>10)&(D[:,o+1]<42)
    print(f"\n{nm} triton, KE 10-30 th 10-42: {ok.sum()}"); 
    for n,k,c in (("as a, Brho<1.35",ok&(b<1.35),3),("as 6He, Brho>1.35",ok&(b>=1.35),4)):
        x=D[k,o+c]; print(f"  {n}: n {k.sum()} 16/50/84 {np.round(np.percentile(x,[16,50,84]),2) if len(x) else ''}\n    hist -20..14 by 2: {np.histogram(x,17,(-20,14))[0]}")
    k=ok&(b<1.35)&(abs(D[:,o+3])<6)
    for lo,hi in ((7,11),(11,12),(12,13),(13,15)): q=k&(D[:,o]>=lo)&(D[:,o]<hi); print(f"    Ex {lo}-{hi}: n {q.sum()} med MM {np.median(D[q,o+3]) if q.any() else 0:.2f}")
    print("  Ex tagged:",np.sort(np.round(D[ok,o],1)))
