"""Check Spyral 12Be estimates against the GENFIT fits of the same events: angle convention, z and Brho scale.
   python a1954_be12_check.py WORKSPACE fits.csv RUN [RUN..]   fits.csv: run,evid,ke,theta,vz (tritons, chi2<5)"""
import sys, polars as pl, numpy as np
ws, csv, runs = sys.argv[1], sys.argv[2], [int(r) for r in sys.argv[3:]]
fit = pl.read_csv(csv).with_columns(pl.col("run").cast(pl.Int64), pl.col("evid").cast(pl.Int64))
for r in runs:
    e = pl.read_parquet(f"{ws}/Estimation/run_{r:04d}.parquet")
    icg = e.filter((pl.col("ic_amplitude") > 500) & (pl.col("ic_amplitude") < 800))
    print(f"run {r}: {len(e)} estimates, {len(icg)} with IC 500-800, IC valid {len(e.filter(pl.col('ic_amplitude')>0))}")
    f = fit.filter(pl.col("run") == r)
    for off in (-1, 0, 1):
        m = f.with_columns((pl.col("evid") + off).alias("event")).join(e.with_columns(pl.col("event").cast(pl.Int64)), on="event")
        if not len(m): print("  offset", off, "no match"); continue
        pol = np.degrees(m["polar"].to_numpy()); th = m["theta"].to_numpy(); ke = m["ke"].to_numpy()
        br = np.sqrt(ke**2 + 2*ke*2809.43)/299.792458
        d1, d2 = np.abs(pol-th), np.abs(180-pol-th)
        ok = np.minimum(d1, d2) < 5
        print(f"  evt offset {off:+d}: pairs {len(m)} | |polar-th|<5: {(d1<5).sum()}  |180-polar-th|<5: {(d2<5).sum()}", end="")
        if ok.sum() > 2:
            dz = (m["vertex_z"].to_numpy()-m["vz"].to_numpy())[ok]; rb = (m["brho"].to_numpy()/br)[ok]
            print(f" | dz med {np.median(dz):.1f} mm, Brho ratio med {np.median(rb):.3f}", end="")
        print()
