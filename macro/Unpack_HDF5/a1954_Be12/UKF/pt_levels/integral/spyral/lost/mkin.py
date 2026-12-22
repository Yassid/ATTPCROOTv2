"""Spyral-only tracks (no GENFIT v2 partner) in the adopted cuts -> trace input: r e ke th vz br sd ica icm pe, plus Ex in a side file."""
import glob, sys, os, numpy as np, polars as pl
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); os.chdir('/home/yassid/a1954_Be12_reco_int/ana'); import mkcsv
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
R=set(range(142,160))|set(range(162,177))|set(range(195,225)); W="/home/yassid/spyral_be12/workspace"
F=[]
for f in sorted(glob.glob(W+"/InterpSolver/run_*_3H.parquet")):
    s=pl.read_parquet(f)
    if s.width==0: continue
    r=f.split("run_")[1][:4]; e=pl.read_parquet(f"{W}/Estimation/run_{r}.parquet").select("event","cluster_index","sqrt_dEdx","ic_amplitude","ic_multiplicity")
    F.append(s.join(e,on=["event","cluster_index"],how="left"))
S=pl.concat(F).filter(pl.col("orig_run").is_in(list(R)))
sr=S["orig_run"].to_numpy(); ev=S["event"].to_numpy(); th=S["polar"].to_numpy()*57.29578; ke=S["ke"].to_numpy(); vz=S["vertex_z"].to_numpy()*1000+173.9; x=Ex(155-9.1*(vz-616.1)/1000,th,ke)
cs=(th>10)&(th<42)&(ke>10)&(ke<30)&(vz>=116.1)
g,a=mkcsv.get('v2'); k=np.isin(a[:,0],list(R)); g,a=g[k],a[k]
gc=(g[:,1]>10)&(g[:,1]<42)&(g[:,2]>10)&(g[:,2]<30)&(a[:,8]>=116.1)
def has(i,sel):
    c=sel&(a[:,0]==sr[i])&(abs(a[:,8]-vz[i])<20)&(abs(g[:,1]-th[i])<3)&(abs(g[:,2]/ke[i]-1)<.15); return c.any()
only=np.array([cs[i] and not has(i,gc) for i in range(len(sr))])
# loose: any GENFIT v2 track in the same run with vz within 40 mm (fitted but out of cuts / bad chi2 / different kinematics)
raw=np.loadtxt('v2.txt',ndmin=2); raw=raw[np.isin(raw[:,0],list(R))]
o=open('/home/yassid/spyral_be12/lost2/in.txt','w'); x2=open('/home/yassid/spyral_be12/lost2/ex.txt','w')
for i in np.where(only)[0]:
    nn=((raw[:,0]==sr[i])&(abs(raw[:,8]-vz[i])<40)).sum()
    o.write(f"{sr[i]} {ev[i]} {ke[i]:.3f} {th[i]:.3f} {vz[i]:.1f} {S['brho'][int(i)]:.4f} {S['sqrt_dEdx'][int(i)]:.3f} {S['ic_amplitude'][int(i)]:.0f} {S['ic_multiplicity'][int(i)]:.0f} {th[i]:.3f}\n")
    x2.write(f"{x[i]:.3f} {nn}\n")
print("Spyral in cuts",cs.sum(),"Spyral-only",only.sum())
