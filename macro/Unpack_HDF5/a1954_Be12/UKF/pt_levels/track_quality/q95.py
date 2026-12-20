import numpy as np
D=np.genfromtxt('all.csv',delimiter=','); n="p run ev ex th ke phi vz c2 nhit ncl rmin rmax z0 zlen maxgap g15 g30 circ out share par pex q".split(); c={k:i for i,k in enumerate(n)}
g=lambda d,k:d[:,c[k]]; cut=lambda d:(g(d,'th')>15)&(g(d,'th')<42)&(g(d,'ke')>10)&(g(d,'ke')<30)
w=(D[:,c['ex']]>=9)&(D[:,c['ex']]<10.2)&cut(D); H=D[w&(D[:,0]==0)]; T=D[w&(D[:,0]==1)]; A=D[D[:,0]==1]
# TC partner of each HDB event
pr=[]
for h in H:
    k=A[(A[:,1]==h[1])&(abs(A[:,c['vz']]-h[c['vz']])<150)&(A[:,c['nhit']]==h[c['par']])&(abs(A[:,c['ex']]-h[c['pex']])<.002)]
    if h[c['share']]>.5 and len(k): pr.append((h,k[0]))
a=np.array([x[0] for x in pr]); b=np.array([x[1] for x in pr]); only=T[g(T,'share')<.5]; moved=T[(g(T,'share')>=.5)&((g(T,'pex')<9)|(g(T,'pex')>=10.2))]; both=T[(g(T,'share')>=.5)&(g(T,'pex')>=9)&(g(T,'pex')<10.2)]
print(f"9.0-10.2 MeV: HDBSCAN {len(H)} events, {len(pr)} with the same triton in TC (share >50% hits); TC {len(T)} events: {len(both)} also in HDB window, {len(moved)} HDB has it at another Ex / {len(only)} not in HDB fits")
L=[("points","nhit"),("clusters","ncl"),("start radius mm","rmin"),("outer radius mm","rmax"),("length in z mm","zlen"),("largest gap mm","maxgap"),("gaps >15 mm","g15"),("circle resid 68% mm","circ"),("stray >12 mm","out"),("chi2/ndf","c2"),("charge","q")]
f=lambda v:"%7.1f (%5.1f-%5.1f)"%(np.median(v),*np.percentile(v,[16,84])) if len(v) else "-"
print(f"{'median (16-84%)':22s}{'HDB same triton':>24s}{'TC same triton':>24s}{'TC minus HDB':>24s}{'TC only in window':>24s}")
for l,k in L:
    s=(lambda v:v/1000) if k=='q' else (lambda v:v*(100 if k=='c2' else 1)); print(f"{l+(' x100' if k=='c2' else ' /1000' if k=='q' else ''):22s}{f(s(g(a,k))):>24s}{f(s(g(b,k))):>24s}{f(s(g(b,k))-s(g(a,k))):>24s}{f(s(g(only,k))):>24s}")
print("hits shared: HDB in TC %.2f, TC in HDB %.2f (medians)"%(np.median(g(a,'share')),np.median(g(b,'share'))))
for nm,d in (("HDB",a),("TC",b),("TC only",only)): print(f"  {nm:8s} gap>15: {np.mean(g(d,'g15')>0):.2f}  gap>30: {np.mean(g(d,'g30')>0):.2f}  any stray: {np.mean(g(d,'out')>0):.2f}  nhit<50: {np.mean(g(d,'nhit')<50):.2f}")
dx=g(b,'ex')-g(a,'ex'); big=abs(dx)>.5; print(f"TC Ex - HDB Ex: median {np.median(dx):+.2f}, |d|>0.5 in {big.sum()}/{len(dx)}")
for l,k in (("points","nhit"),("largest gap","maxgap"),("stray","out"),("start radius","rmin"),("zlen","zlen"),("KE","ke")): print(f"   {l:13s} agree: HDB {np.median(g(a,k)[~big]):.1f} TC {np.median(g(b,k)[~big]):.1f} | differ: HDB {np.median(g(a,k)[big]):.1f} TC {np.median(g(b,k)[big]):.1f}")
print("moved TC events: their HDB Ex",np.sort(np.round(g(moved,'pex'),1)))
print("TC-only: KE med",np.median(g(only,'ke')),"th",np.median(g(only,'th')),"vz",np.median(g(only,'vz'))," HDB: ",np.median(g(H,'ke')),np.median(g(H,'th')),np.median(g(H,'vz')))
np.savez('q95.npz',a=a,b=b,only=only)
