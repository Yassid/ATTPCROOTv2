import numpy as np,re,glob
A={x:np.loadtxt(f"acc/{x}.txt") for x in ("3.368","7.542","9.560")}; E=[25,40,52,64,80]
def sh(t,x):
    a=np.array([list(map(float,l.split()[:2])) for l in open(f"runs/{t}/fort.202") if re.match(r"\s*[\d.]",l)]); q=A[x]; w=np.interp(q[:,0],a[:,0],a[:,1])*q[:,1]; h=np.array([w[(q[:,0]>=l)&(q[:,0]<u)].sum() for l,u in zip(E,E[1:])]); return (h/h.sum()).round(2)
print("fraction of accepted counts per theta_cm bin",E)
for s,x,c in (("3.37","3.368",("p","sd")),("7.54_2+","7.542",("p","sd")),("7.37_3-","7.542",("p",)),("9.56_2+","9.560",("p","sd"))):
    for k in c:
        for v in ("nominal","CH89"): print(s,k,v,sh(f"g_{s}_{k}_{v}",x))
