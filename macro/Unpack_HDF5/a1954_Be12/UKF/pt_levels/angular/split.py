import numpy as np,glob,os
U=931.494; mb,mp,mt=12.0247267*U,1.0072765*U,3.0155007*U
def tc(th,ke,eb=155.):
    pb=np.sqrt(eb**2+2*eb*mb); bt=pb/(eb+mb+mp); g=1/np.sqrt(1-bt*bt); p=np.sqrt(ke**2+2*ke*mt); c=np.cos(np.radians(th)); pz=g*(p*c-bt*(ke+mt)); return 180-np.degrees(np.arctan2(p*np.sin(np.radians(th)),pz))
for c in ("hdb_ctrl","tc_repo"):
    for f in [f"csv/data_{c}.csv"]+glob.glob(f"csv/sim_*_{c}.csv"):
        L=open(f).read().splitlines(); i=[k for k,l in enumerate(L) if l.startswith("ex")][0]; d=np.array([list(map(float,l.split(","))) for l in L[i+1:]]); t=tc(d[:,1],d[:,2])
        for nm,k in (("fwd",t<45),("bwd",t>=45)): open(f.replace(c,f"{c}_{nm}"),"w").write("\n".join(L[:i+1]+[l for l,q in zip(L[i+1:],k) if q])+"\n")
    d=np.loadtxt(f"csv/data_{c}.csv",delimiter=",",skiprows=1); print(c,"data thcm in 7.2-8.3 (25-40-52-64-80):",np.histogram(tc(d[:,1],d[:,2])[(d[:,0]>7.2)&(d[:,0]<8.3)&(d[:,1]>15)&(d[:,1]<42)&(d[:,2]>10)&(d[:,2]<30)],[25,40,52,64,80])[0])
import re
for x,tags in (("3.368",("g_3.37_p_nominal","g_3.37_sd_nominal","g_3.37_p_CH89")),("7.542",("g_7.54_2+_p_nominal","g_7.54_2+_sd_nominal","g_7.54_2+_p_CH89","g_7.37_3-_p_nominal","g_7.37_3-_p_CH89","g_7.37_3-_p_post")),("9.560",("g_9.56_2+_p_nominal","g_9.56_2+_sd_nominal")),("0.000",("g_gs_p_nominal","g_gs_sd_nominal"))):
    q=np.loadtxt(f"../a1954_Be12_dwba/acc/{x}.txt")
    for t in tags:
        a=np.array([list(map(float,l.split()[:2])) for l in open(f"../a1954_Be12_dwba/runs/{t}/fort.202") if re.match(r"\s*[\d.]",l)]); w=np.interp(q[:,0],a[:,0],a[:,1])*q[:,1]; print("DWBA forward fraction (<45)",t,"%.2f"%(w[q[:,0]<45].sum()/w.sum()))
