"""Track-level comparison of the ms8 (reco_int) and ms3 (reco_ms3) productions, adopted cuts, by Ex window.
Tracks are matched within a run by vertex z (10 mm), theta (2 deg), KE (10 %)."""
import sys, numpy as np
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); import mkcsv
R=set(list(range(142,160))+list(range(162,177))+list(range(195,225)))
def load(d):
    import os; os.chdir(d); x,a=mkcsv.get('t'); k=np.array([int(r) in R for r in a[:,0]])&(x[:,1]>10)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30); return x[k],a[k]
x8,a8=load('/home/yassid/a1954_Be12_reco_int/ana'); x3,a3=load('/home/yassid/a1954_Be12_reco_ms3/ana')
def match(xa,aa,xb,ab):
    out=np.full(len(xa),-1)
    for i in range(len(xa)):
        c=np.where((ab[:,0]==aa[i,0])&(abs(ab[:,8]-aa[i,8])<10)&(abs(xb[:,1]-xa[i,1])<2)&(abs(xb[:,2]/xa[i,2]-1)<.1))[0]
        if len(c): out[i]=c[np.argmin(abs(xb[c,0]-xa[i,0]))]
    return out
m83=match(x8,a8,x3,a3); m38=match(x3,a3,x8,a8)
W=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
print(f"in cuts: ms8 {len(x8)}  ms3 {len(x3)}  ms8 matched in ms3 {(m83>=0).sum()}  ms3 matched in ms8 {(m38>=0).sum()}")
print("window   ms8  ms3 | ms8 lost in ms3 | ms3 new | ms8 tracks found in ms3 but moved out of the window (Ex shift)")
for n,l,h in W:
    i8=(x8[:,0]>l)&(x8[:,0]<h); i3=(x3[:,0]>l)&(x3[:,0]<h)
    lost=(i8&(m83<0)).sum(); new=(i3&(m38<0)).sum(); mv=[x3[m83[i],0] for i in np.where(i8&(m83>=0))[0] if not (l<x3[m83[i],0]<h)]
    print(f"{n:7s} {i8.sum():4d} {i3.sum():4d} | {lost:4d} | {new:4d} | {len(mv)} -> "+" ".join(f"{v:.1f}" for v in mv))
k=m83>=0; d=x3[m83[k],0]-x8[k,0]; print(f"matched Ex difference ms3-ms8: median {np.median(d):+.3f}, 16-84 % {np.percentile(d,16):+.2f} {np.percentile(d,84):+.2f}")
