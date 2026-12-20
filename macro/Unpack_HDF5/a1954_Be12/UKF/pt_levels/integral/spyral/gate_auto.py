"""PROVISIONAL Spyral triton gate from the GENFIT tritons of the integral gate (Yassid's triton_12Be_int.json), matched by
run + event (map.csv from evmap.C) and agreement in angle (3 deg) and Brho (10 %). Band per Brho slice: 2-98 % of
sqrt(dE/dx), widened 10 % each side. Writes pid/triton_pt_provisional.json (Z 1, A 3), pid_all.txt, pid_tri.txt.
Yassid should redraw/approve in triton_gate_12Be.ipynb; only the solver then reruns."""
import sys, glob, json, numpy as np, polars as pl
from matplotlib.path import Path
W="/home/yassid/spyral_be12/workspace"; O="/home/yassid/spyral_be12/overnight"
f=pl.read_csv(f"{O}/map.csv",has_header=False,new_columns=["run","evid","ke","theta","vz"])
A=[]; T=[]; nm=ng=0
for p in sorted(glob.glob(f"{W}/Estimation/run_*.parquet")):
    r=int(p[-12:-8]); e=pl.read_parquet(p).filter((pl.col("ic_amplitude")>500)&(pl.col("ic_amplitude")<800)&(pl.col("dEdx")>0)&(pl.col("brho")>0))
    A.append(np.c_[e["sqrt_dEdx"].to_numpy(),e["brho"].to_numpy(),np.degrees(e["polar"].to_numpy()),np.full(e.height,r)])
    g=f.filter(pl.col("run")==r); ng+=g.height
    j=g.join(e.with_columns(pl.col("event").cast(pl.Int64)),left_on="evid",right_on="event")
    br=np.sqrt(j["ke"].to_numpy()**2+2*j["ke"].to_numpy()*2808.92)/299.792458
    ok=(abs(np.degrees(j["polar"].to_numpy())-j["theta"].to_numpy())<3)&(abs(j["brho"].to_numpy()/br-1)<.1)
    T.append(np.c_[j["sqrt_dEdx"].to_numpy()[ok],j["brho"].to_numpy()[ok],j["ke"].to_numpy()[ok],j["theta"].to_numpy()[ok]]); nm+=ok.sum()
A=np.vstack(A); T=np.vstack(T); np.savetxt(f"{O}/pid_all.txt",A[:,:3],fmt="%.4f"); np.savetxt(f"{O}/pid_tri.txt",T,fmt="%.4f")
print(f"runs {len(glob.glob(W+'/Estimation/run_*.parquet'))} | Spyral 12Be-IC estimates {len(A)} | GENFIT tritons {ng}, matched in Spyral {nm} ({100*nm/max(ng,1):.1f} %)")
lo,hi=[],[]
NMIN=int(sys.argv[1]) if len(sys.argv)>1 else 10
for b in np.arange(0.5,2.4,0.05):
    k=(T[:,1]>=b-.05)&(T[:,1]<b+.1)
    if k.sum()<NMIN: continue
    q=np.percentile(T[k,0],[2,98]); lo.append((q[0]*.9,b+.025)); hi.append((q[1]*1.1,b+.025)); print(f"  Brho {b:.1f}: n {k.sum():4d} sqrt(dE/dx) {q[0]:.2f}-{q[1]:.2f}")
v=lo+hi[::-1]; v.append(v[0]); P=Path(v)
print(f"matched tritons inside {P.contains_points(T[:,:2]).mean()*100:.1f} % | all estimates inside {P.contains_points(A[:,:2]).sum()}")
np.savetxt(f"{O}/gate_vertices.txt",np.array(v),fmt="%.4f"); json.dump({"name":"triton_pt_provisional","xaxis":"sqrt_dEdx","yaxis":"brho","vertices":[list(map(float,x)) for x in v],"Z":1,"A":3},open("/home/yassid/spyral_be12/pid/triton_pt_provisional.json","w"),indent=1)
