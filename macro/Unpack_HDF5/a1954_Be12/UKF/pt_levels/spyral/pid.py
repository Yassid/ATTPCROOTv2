import polars as pl, numpy as np, os
WS="/home/yassid/spyral_be12/workspace"; f=pl.read_csv("fits_tc.csv").with_columns(pl.col("run").cast(pl.Int64),pl.col("evid").cast(pl.Int64)); a=open("pid_all.txt","w"); t=open("pid_tri.txt","w"); n=m=0; first=1
for r in (216,217,218):
    e=pl.read_parquet(f"{WS}/Estimation/run_{r:04d}.parquet").with_columns(pl.col("event").cast(pl.Int64))
    if first: print(e.columns); first=0
    e=e.filter((pl.col("ic_amplitude")>500)&(pl.col("ic_amplitude")<800)&(pl.col("dEdx")>0)&(pl.col("brho")>0)); pol=np.degrees(e["polar"].to_numpy())
    for d,b,p in zip(np.sqrt(e["dEdx"].to_numpy()),e["brho"].to_numpy(),pol): a.write(f"{d:.4f} {b:.4f} {p:.2f}\n"); n+=1
    j=f.filter(pl.col("run")==r).join(e,left_on="evid",right_on="event"); br=np.sqrt(j["ke"].to_numpy()**2+2*j["ke"].to_numpy()*2809.43)/299.792458
    ok=(abs(np.degrees(j["polar"].to_numpy())-j["theta"].to_numpy())<3)&(abs(j["brho"].to_numpy()/br-1)<.1)
    for d,b,k in zip(np.sqrt(j["dEdx"].to_numpy())[ok],j["brho"].to_numpy()[ok],j["ke"].to_numpy()[ok]): t.write(f"{d:.4f} {b:.4f} {k:.2f}\n"); m+=1
print("estimates",n,"GENFIT tritons",m)
D=np.loadtxt("pid_tri.txt"); A=np.loadtxt("pid_all.txt"); print("sqrt dEdx all 1/50/99%",np.percentile(A[:,0],[1,50,99]))
for lo,hi in ((.5,.7),(.7,.9),(.9,1.1),(1.1,1.3),(1.3,1.6),(1.6,2.0),(2,2.6)):
    k=(D[:,1]>=lo)&(D[:,1]<hi); print(f"Brho {lo}-{hi}: n {k.sum()} sqrt_dEdx 5/50/95%",np.round(np.percentile(D[k,0],[5,50,95]),1) if k.sum()>3 else "")
