"""Spyral with Yassid's gate (pid/triton_pt.json) vs GENFIT with the v2 gate, 63 runs, adopted cuts: theta_lab 10-42, KE 10-30,
vz >= 116.1 (Spyral vertex_z + 173.9 mm), Ebeam(vz). Spyral without theta correction, GENFIT with it (data_v2sim.csv)."""
import glob, numpy as np, polars as pl
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
R=set(range(142,160))|set(range(162,177))|set(range(195,225))
S=pl.concat([d for d in (pl.read_parquet(f) for f in sorted(glob.glob("/home/yassid/spyral_be12/workspace/InterpSolver/run_*_3H.parquet"))) if d.width > 0]).filter(pl.col("orig_run").is_in(list(R)))
th=S["polar"].to_numpy()*57.29578; ke=S["ke"].to_numpy(); vz=S["vertex_z"].to_numpy()*1000+173.9
m=(ke>10)&(ke<30)&(th>10)&(th<42)&(vz>=116.1); xs=Ex(155-9.1*(vz[m]-616.1)/1000,th[m],ke[m])
g=np.loadtxt("/home/yassid/a1954_Be12_reco_int/ana/csv/data_v2sim.csv",delimiter=",",skiprows=1); g=g[(g[:,1]>10)&(g[:,1]<42)&(g[:,2]>10)&(g[:,2]<30)]; xg=g[:,0]
W=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
print(f"Spyral solved tracks {S.height} in {S['orig_run'].n_unique()} runs")
print(f"{'':18s} {'n':>5s} "+" ".join(f"{w[0]:>7s}" for w in W))
for n,x in (("Spyral, your gate",xs),("GENFIT, v2 gate",xg)): print(f"{n:18s} {len(x):5d} "+" ".join(f"{((x>l)&(x<h)).sum():7d}" for _,l,h in W))
np.savetxt("ex_spyral_gate.txt",xs,fmt="%.4f"); np.savetxt("ex_genfit_v2.txt",xg,fmt="%.4f")
