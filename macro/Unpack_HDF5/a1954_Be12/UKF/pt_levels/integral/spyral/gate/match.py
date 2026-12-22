"""Spyral (Yassid's gate) vs GENFIT (v2 gate, ms8) track by track, 63 runs, adopted cuts on EACH side.
Match within a run: vertex z (Spyral + 173.9 mm) within 20 mm, theta_lab within 3 deg, KE within 15 %."""
import glob, sys, numpy as np, polars as pl
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); import os; os.chdir('/home/yassid/a1954_Be12_reco_int/ana'); import mkcsv
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
R=set(range(142,160))|set(range(162,177))|set(range(195,225))
S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob("/home/yassid/spyral_be12/workspace/InterpSolver/run_*_3H.parquet"))) if d.width>0]).filter(pl.col("orig_run").is_in(list(R)))
sr=S["orig_run"].to_numpy(); sth=S["polar"].to_numpy()*57.29578; ske=S["ke"].to_numpy(); svz=S["vertex_z"].to_numpy()*1000+173.9; sx=Ex(155-9.1*(svz-616.1)/1000,sth,ske)
x,a=mkcsv.get('v2'); gr=a[:,0]; k=np.isin(gr,list(R)); x,a=x[k],a[k]; gth,gke,gvz,gx=x[:,1],x[:,2],a[:,8],x[:,0]; gr=a[:,0]
cut=lambda th,ke,vz:(th>10)&(th<42)&(ke>10)&(ke<30)&(vz>=116.1)
cs=cut(sth,ske,svz); cg=cut(gth,gke,gvz)
def match(r1,t1,k1,z1,r2,t2,k2,z2):
    o=np.full(len(r1),-1)
    for i in range(len(r1)):
        c=np.where((r2==r1[i])&(abs(z2-z1[i])<20)&(abs(t2-t1[i])<3)&(abs(k2/k1[i]-1)<.15))[0]
        if len(c): o[i]=c[np.argmin(abs(z2[c]-z1[i])/20+abs(t2[c]-t1[i])/3)]
    return o
mg=match(gr,gth,gke,gvz,sr,sth,ske,svz)    # GENFIT -> any Spyral track (no cuts on the Spyral side)
ms=match(sr,sth,ske,svz,gr,gth,gke,gvz)    # Spyral -> any GENFIT track
W=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
print(f"in cuts: GENFIT {cg.sum()}  Spyral {cs.sum()}")
print("window  | GENFIT  also in Spyral (Spyral Ex same window) | Spyral  also in GENFIT (GENFIT Ex same window) | Spyral-only")
for n,l,h in W:
    ig=cg&(gx>l)&(gx<h); iS=cs&(sx>l)&(sx<h)
    a1=ig&(mg>=0); a2=np.array([ (mg[i]>=0) and (l<sx[mg[i]]<h) for i in range(len(gx))])&ig
    b1=iS&(ms>=0); b2=np.array([ (ms[i]>=0) and (l<gx[ms[i]]<h) for i in range(len(sx))])&iS
    print(f"{n:7s} | {ig.sum():4d}  {a1.sum():4d} ({a2.sum():3d}) | {iS.sum():4d}  {b1.sum():4d} ({b2.sum():3d}) | {(iS&(ms<0)).sum():4d}")
k=cg&(mg>=0); d=sx[mg[k]]-gx[k]; print(f"matched Ex Spyral - GENFIT: median {np.median(d):+.3f}, 16-84 % {np.percentile(d,16):+.2f} {np.percentile(d,84):+.2f}")
for lo,hi in ((-1,1),(2.6,4.1),(5.5,6.9),(7.2,8.1),(9.2,10.2)):
    kk=k&(gx>lo)&(gx<hi); dd=sx[mg[kk]]-gx[kk]; print(f"  GENFIT Ex {lo}-{hi}: n {kk.sum()} median Spyral-GENFIT {np.median(dd):+.3f}")
# where are the Spyral-only 9.5 tracks in GENFIT? any GENFIT track in that event region in another gate is unknown here; record their KE/theta
o=cs&(sx>9.2)&(sx<10.2)&(ms<0); print(f"Spyral-only 9.5 tracks: {o.sum()}, KE median {np.median(ske[o]):.1f}, theta median {np.median(sth[o]):.1f}; all Spyral 9.5: KE {np.median(ske[cs&(sx>9.2)&(sx<10.2)]):.1f} theta {np.median(sth[cs&(sx>9.2)&(sx<10.2)]):.1f}")
# disjoint samples for an independent test: Spyral tracks with no GENFIT partner (any Ex), in the cuts
only=cs&(ms<0); np.savetxt('/home/yassid/a1954_Be12_reco_int/ana/csv/data_spyonly.csv',np.c_[sx[only],sth[only],ske[only]],delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
print("Spyral-only tracks written:", only.sum())
