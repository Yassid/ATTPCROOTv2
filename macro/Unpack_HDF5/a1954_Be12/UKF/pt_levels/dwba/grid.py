import dwba; from dwba import *
from concurrent.futures import ThreadPoolExecutor as T
import itertools,json
ST={"gs":(0.,0,1,0,(2,3)),"3.37":(3.368,2,1,2,(1,2)),"7.54 2+":(7.542,2,1,2,(1,2)),"7.37 3-":(7.371,3,-1,3,(1,1)),"9.56 2+":(9.56,2,1,2,(1,2))}
V={"nominal":{},"CH89":dict(p='ch89'),"Wt x0.7":dict(wt=.7),"Wt x1.3":dict(wt=1.3),"Vt x0.95":dict(vt=.95),"Vt x1.05":dict(vt=1.05),"rb 1.15":dict(rb=1.15),"rb 1.40":dict(rb=1.4),"post":dict(post=1)}
def go(j):
    s,c,v=j; x,J,par,L,nn=ST[s]; k=dict(V[v]); pr=0 if k.pop('post',0) else 1
    d=deck(ex=x,J=J,par=par,L=L,nn=nn[c],**k).replace("ip1=0 ip2=0 ip3=0",f"ip1={pr} ip2=-1 ip3=5").replace("centre=0.0","centre=0.0 cutl=3")
    d=d.replace(" &pot /"," &pot kp=5 type=0 p(1:3)=10.0 0.0 1.25 /\n &pot kp=5 type=1 p(1:3)=53.0 1.25 0.65 /\n &pot kp=5 type=2 p(1:6)=0 0 0 13.5 1.25 0.47 /\n &pot /",1)
    t=f"g_{s}_{'p' if c==0 else 'sd'}_{v}".replace(' ','_'); os.makedirs("runs/"+t,exist_ok=True); [os.remove(f"runs/{t}/{q}") for q in os.listdir("runs/"+t)]; open(f"runs/{t}/in","w").write(d); subprocess.run("fresco<in>out 2>&1",shell=True,cwd="runs/"+t)
    o=open(f"runs/{t}/out").read(); m=re.search(r"DISCREPANCY =\s*(\S+)",o); a=np.array([list(map(float,l.split()[:2])) for l in open(f"runs/{t}/fort.202") if re.match(r"\s*[\d.]",l)]); return j,(abs(float(m[1])) if m else 0),a
A={s:np.loadtxt(f"acc/{ST[s][0]:.3f}.txt") for s in ST}
for s,a in A.items(): print(s,"accepted theta_cm 5/50/95 %",np.percentile(a[a[:,1]>0,0],[5,50,95]).round(1),"flat acceptance %.3f"%a[:,1].mean())
N={"gs":(41.3,7.6),"3.37":(37.7,7.4),"7.54 2+":(83,16),"7.37 3-":(83,16),"9.56 2+":(52,21)}; N1={"gs":40,"3.37":36.3,"7.54 2+":59,"7.37 3-":59,"9.56 2+":30.3}   # three phase spaces / 9Be+n only
R={}; bad=0
for (s,c,v),q,a in T(7).map(go,list(itertools.product(ST,(0,1),V))):
    bad=max(bad,q); w=np.interp(A[s][:,0],a[:,0],a[:,1]); R[s,c,v]=4*np.pi*np.mean(w*A[s][:,1])
print("max discrepancy",bad)
for c,cn in ((0,"p-shell pair"),(1,"sd-shell pair")):
    print("\n"+cn+": accepted DWBA sigma (mb) and strength relative to the 3.37 2+ in the same configuration")
    for v in V: print("%-9s"%v," ".join("%s %.3f"%(s,R[s,c,v]) for s in ST)," | rel S:"," ".join("%s %.2f"%(s,(N[s][0]/R[s,c,v])/(N["3.37"][0]/R["3.37",0 if False else c,v])) for s in ST if s!="3.37"))
print("\n9.56 sd-pair / 3.37 p-pair: ",["%.2f"%((N["9.56 2+"][0]/R["9.56 2+",1,v])/(N["3.37"][0]/R["3.37",0,v])) for v in V])
print("7.54 sd-pair / 3.37 p-pair: ",["%.2f"%((N["7.54 2+"][0]/R["7.54 2+",1,v])/(N["3.37"][0]/R["3.37",0,v])) for v in V])
r=lambda s:np.hypot(N[s][1]/N[s][0],N["3.37"][1]/N["3.37"][0]); print("statistical relative error: 7.54 %.2f, 9.56 %.2f; yield with 9Be+n only: 7.54 x%.2f, 9.56 x%.2f"%(r("7.54 2+"),r("9.56 2+"),(59/36.3)/(83/37.7),(30.3/36.3)/(52/37.7)))
