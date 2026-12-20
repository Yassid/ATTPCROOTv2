"""Spyral (p,t) Ex vs the GENFIT integral-gate analysis, same cuts: KE 10-30, theta_lab 10-42, vz >= 116.1 (new frame),
Ebeam = 155 - 9.1 (vz - 616.1)/1000. Spyral vertex_z is put in the GENFIT frame by the median offset of matched tracks.
GENFIT gets its adopted theta correction (a .65, b -.041); Spyral gets none (different fitter)."""
import glob, numpy as np, polars as pl
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
W="/home/yassid/spyral_be12/workspace/InterpSolver"; O="/home/yassid/spyral_be12/overnight"
RL=[int(x) for x in open("/home/yassid/a1954_Be12_second/pid/runs.txt").read().split()]
S=pl.concat([pl.read_parquet(f) for f in sorted(glob.glob(W+"/run_*_3H.parquet"))]).filter(pl.col("orig_run").is_in(RL)).with_columns((pl.col("polar")*57.29578).alias("th"),(pl.col("vertex_z")*1000).alias("vzs"))
G=pl.read_csv(f"{O}/map.csv",has_header=False,new_columns=["run","evid","ke_g","th_g","vz_g"])
j=S.join(G,left_on=["orig_run","event"],right_on=["run","evid"])
j=j.filter((abs(pl.col("th")-pl.col("th_g"))<3)&(abs(pl.col("ke")/pl.col("ke_g")-1)<.2))
off=float(np.median(j["vz_g"]-j["vzs"])); print(f"Spyral solved tracks {S.height} in {S['orig_run'].n_unique()} runs | matched to GENFIT {j.height} | vz offset GENFIT - Spyral {off:.1f} mm")
print(f"matched medians: KE Spyral/GENFIT {np.median(j['ke']/j['ke_g']):.4f}, theta Spyral-GENFIT {np.median(j['th']-j['th_g']):+.2f} deg")
def sel(ke,th,vz): return (ke>10)&(ke<30)&(th>10)&(th<42)&(vz>=116.1)
vz=S["vzs"].to_numpy()+off; ke=S["ke"].to_numpy(); th=S["th"].to_numpy(); m=sel(ke,th,vz); xs=Ex(155-9.1*(vz[m]-616.1)/1000,th[m],ke[m])
kg,tg,zg=G["ke_g"].to_numpy(),G["th_g"].to_numpy(),G["vz_g"].to_numpy(); tc=tg-.65+.041*(kg-20); mg=sel(kg,tc,zg); xg=Ex(155-9.1*(zg[mg]-616.1)/1000,tc[mg],kg[mg])
runs=sorted(set(S["orig_run"].to_list())); xg_same=xg[np.isin(G["run"].to_numpy()[mg],runs)]
W_=[("g.s.",-.6,.6),("3.37",2.7,4),("~6",5.6,6.8),("7.5",7.25,8),("9.5",9.25,10),("10-12",10,12)]
print("\n                      all | "+" | ".join(w[0] for w in W_))
for n,x in (("Spyral",xs),("GENFIT same runs",xg_same)): print(f"{n:18s} {len(x):6d} "+" ".join(f"{((x>l)&(x<h)).sum():6d}" for _,l,h in W_))
jm=j.filter(True); vzj=jm["vzs"].to_numpy()+off; a=Ex(155-9.1*(vzj-616.1)/1000,jm["th"].to_numpy(),jm["ke"].to_numpy()); tcj=jm["th_g"].to_numpy()-.65+.041*(jm["ke_g"].to_numpy()-20)
b=Ex(155-9.1*(jm["vz_g"].to_numpy()-616.1)/1000,tcj,jm["ke_g"].to_numpy()); k=sel(jm["ke"].to_numpy(),jm["th"].to_numpy(),vzj)
if k.sum(): print(f"matched tracks in cuts {k.sum()}: Ex Spyral - GENFIT median {np.median(a[k]-b[k]):+.3f} MeV, 16-84 % {np.percentile(a[k]-b[k],16):+.2f} {np.percentile(a[k]-b[k],84):+.2f}")
np.savetxt(f"{O}/ex_spyral.txt",xs,fmt="%.4f"); np.savetxt(f"{O}/ex_genfit.txt",xg_same,fmt="%.4f")
