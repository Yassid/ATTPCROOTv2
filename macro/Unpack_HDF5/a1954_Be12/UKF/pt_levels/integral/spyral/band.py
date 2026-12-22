"""Spyral (p,t) solved tracks (wide provisional gate) split by their sqrt(dE/dx) relative to the Spyral triton ridge.
Which bands carry 10Be peaks (tritons) and which are shifted (deuterons read as tritons)? Same cuts and Ex as ex_spyral.py."""
import glob, numpy as np, polars as pl
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
W="/home/yassid/spyral_be12/workspace"; OFF=173.9
RL=[int(x) for x in open("/home/yassid/fair_install/ATTPCROOTv2-OpenKF/macro/Unpack_HDF5/a1954_Be12/UKF/pt_levels/integral/runs_63.txt").read().split()[9:] if x.isdigit()]
F=[]
for f in sorted(glob.glob(W+"/InterpSolver/run_*_3H.parquet")):
    r=f.split("run_")[1][:4]; s=pl.read_parquet(f); e=pl.read_parquet(f"{W}/Estimation/run_{r}.parquet").select("event","cluster_index","sqrt_dEdx")
    F.append(s.join(e,on=["event","cluster_index"],how="left"))
S=pl.concat(F).filter(pl.col("orig_run").is_in(RL))
th=S["polar"].to_numpy()*57.29578; ke=S["ke"].to_numpy(); vz=S["vertex_z"].to_numpy()*1000+OFF; br=S["brho"].to_numpy(); sd=S["sqrt_dEdx"].to_numpy()
m=(ke>10)&(ke<30)&(th>10)&(th<42)&(vz>=116.1)&np.isfinite(sd); x=Ex(155-9.1*(vz-616.1)/1000,th,ke)
# triton ridge: running median of sqrt(dE/dx) in Brho slices, iterated on the upper band
g=m.copy(); 
for it in range(3):
    b,a=np.polyfit(np.log(br[g]),np.log(sd[g]),1); r=sd/np.exp(a)/br**b; g=m&(r>.92)&(r<1.1)
print(f"runs {len(set(S['orig_run'].to_list()))}, tracks in cuts {m.sum()}, ridge sqrt(dE/dx) = {np.exp(a):.2f} Brho^{b:.2f}")
W_=[("g.s.",-.6,.6),("3.37",2.7,4),("~6",5.6,6.8),("7.5",7.25,8),("9.5",9.25,10)]
print("band        n   " + "  ".join(f"{w[0]:>5s}" for w in W_)+"   median Ex")
for lo,hi in ((0,.75),(.75,.85),(.85,.92),(.92,1.1),(1.1,1.25),(1.25,9)):
    k=m&(r>=lo)&(r<hi); xx=x[k]; print(f"{lo:.2f}-{hi:.2f} {k.sum():5d}  "+"  ".join(f"{((xx>l)&(xx<h)).sum():5d}" for _,l,h in W_)+f"   {np.median(xx):.2f}")
    np.savetxt(f"ex_{lo:.2f}_{hi:.2f}.txt",xx,fmt="%.4f")
