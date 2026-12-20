exec(open('q95.py').read().split("print(f\"9.0-10.2")[0])
def hist(d): return np.histogram(g(d,'ex'),24,(7,13))[0]
S=D[cut(D)]
def sel(p,m): return S[(S[:,0]==p)&m(S)]
C={"all":lambda d:d[:,1]>0,"clean (0 stray)":lambda d:g(d,'out')==0,"with stray":lambda d:g(d,'out')>0,"clean + gap<30":lambda d:(g(d,'out')==0)&(g(d,'maxgap')<30),"stray<=5% hits":lambda d:g(d,'out')<=.05*g(d,'nhit')}
print("Ex 7..13 by 0.25; windows: valley 8.5-9.0 | peak 9.25-10 | above 10-10.75")
for p in (0,1):
    for n,m in C.items():
        d=sel(p,m); x=g(d,'ex'); print(f"{'TC ' if p else 'HDB'} {n:16s} N {len(d):4d} v {((x>=8.5)&(x<9)).sum():3d} p {((x>=9.25)&(x<10)).sum():3d} a {((x>=10)&(x<10.75)).sum():3d}",hist(d))
a=np.load('q95.npz')['a']; b=np.load('q95.npz')['b']; dx=b[:,3]-a[:,3]; k=abs(dx)>.5; print("14 disagreeing: HDB Ex, TC Ex, HDB stray, TC stray, HDB chi2, TC chi2"); print(np.round(np.c_[a[k][:,3],b[k][:,3],a[k][:,c['out']],b[k][:,c['out']],a[k][:,c['c2']],b[k][:,c['c2']]],2))
h=S[(S[:,0]==0)&(g(S,'share')>.5)&(g(S,'pex')>-50)]; x=g(h,'pex'); print("HDB-selected tritons, Ex taken from TC:",np.histogram(x,24,(7,13))[0],"v",((x>=8.5)&(x<9)).sum(),"p",((x>=9.25)&(x<10)).sum(),"a",((x>=10)&(x<10.75)).sum())
x=g(h,'ex'); print("same tritons, Ex from HDB             :",np.histogram(x,24,(7,13))[0])
np.savetxt('hc.txt',g(sel(0,C["clean (0 stray)"]),'ex')); np.savetxt('hs.txt',g(sel(0,C["with stray"]),'ex')); np.savetxt('ht.txt',g(h,'pex')); np.savetxt('hh.txt',g(h,'ex'))
