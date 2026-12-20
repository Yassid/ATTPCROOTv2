import numpy as np,re
G="/home/yassid/a1954_Be12_globalfit/"
def cnt(f,lab):
    m=re.search(r"^  "+re.escape(lab)+r"\s+reactions.*?counts\s+([\d.]+)\(\s*([\d.]+)\)",open(G+f).read(),re.M); return float(m[1]),float(m[2])
X={"gs":("0.000","gs",["g_gs_p_nominal","g_gs_sd_nominal"]),"3.37":("3.368","3.37",["g_3.37_p_nominal","g_3.37_sd_nominal"]),"7.5":("7.542","7.5",["g_7.54_2+_p_nominal","g_7.54_2+_sd_nominal","g_7.37_3-_p_nominal"]),"9.5":("9.560","9.5",["g_9.56_2+_p_nominal","g_9.56_2+_sd_nominal"])}
for s,(x,lab,tags) in X.items():
    P=[]
    for ch,d in (("hdb_ctrl","acc"),("tc_repo","acctc")):
        q=np.loadtxt(f"{d}/{x}.txt"); 
        for h,k in (("fwd",q[:,0]<45),("bwd",q[:,0]>=45)):
            n,e=cnt(f"sp_{ch}_{h}_n.log",lab); acc=(q[:,1]*k).sum(); t=q[k&(q[:,1]>0),0]; P.append((0 if ch[0]=='h' else 1,t.mean(),*np.percentile(t,[5,95]),n/acc*len(q)/(4*np.pi),e/acc*len(q)/(4*np.pi),n))
    open(f"pt_{s}.txt","w").write("".join("%d %.2f %.2f %.2f %.4f %.4f\n"%p[:6] for p in P))
    q=np.loadtxt(f"acc/{x}.txt"); Nh=P[0][6]+P[1][6]; C=[]
    for t in tags:
        a=np.array([list(map(float,l.split()[:2])) for l in open(f"runs/{t}/fort.202") if re.match(r"\s*[\d.]",l)]); w=np.interp(q[:,0],a[:,0],a[:,1])*q[:,1]; C.append(a[:,1]*Nh/(w.sum()/len(q)*4*np.pi))   # HDBSCAN counts, same accepted total
    np.savetxt(f"cv_{s}.txt",np.c_[np.arange(1,len(C[0])+1),np.array(C).T],fmt="%.4f"); print(s,P)
