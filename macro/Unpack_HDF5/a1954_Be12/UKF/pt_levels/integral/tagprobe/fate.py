import numpy as np,glob,collections
exec(open('tagprobe.py').read().split('T=np.array(T)')[0])
F=np.concatenate([np.loadtxt(f,ndmin=2) for f in glob.glob('out/fate_*.txt')]); MT=3.0155007*U
s=(F[:,3]>10)&(F[:,3]<30)&(F[:,4]>10)&(F[:,4]<42)&(F[:,5]>0)&(F[:,6]>=60); F=F[s]; hit=lambda t:any(abs(k/t[3]-1)<.15 and abs(h-t[4])<3 for k,h in N.get((int(t[0]),int(t[1])),[]))
def cls(t):
    if hit(t): return 'found'
    if (int(t[0]),int(t[1])) in N: return 'fitted, other KE/theta'
    c,pu=t[8]/max(t[7],1),t[8]/max(t[9],1)
    if c<.6: return 'finder: split/lost'
    if pu<.6: return 'finder: merged'
    if not t[10]: return 'PID invalid'
    if not t[11]: return 'outside gate'
    return 'in gate, no good fit'
K=[cls(t) for t in F]; O=['found','fitted, other KE/theta','finder: split/lost','finder: merged','PID invalid','outside gate','in gate, no good fit']
for l,a,b in (("g.s.+3.37",-1,4.3),("~6",5.4,6.9),("7-8.3",7,8.3),("8.5-10.5",8.5,10.5),("10.5-12.5",10.5,12.5)):
    r=[k for k,t in zip(K,F) if a<t[2]<b]; print(f'{l:10s} {len(r):4d} '+' | '.join(f'{o} {r.count(o)} ({100*r.count(o)//len(r)}%)' for o in O))
g=[t for k,t in zip(K,F) if k=='outside gate' and t[2]>7]; br=lambda ke:np.sqrt(ke*ke+2*ke*MT)/299.792458
print('outside gate, Ex>7: brho_attpc/brho_spyral',np.percentile([t[13]/br(t[3]) for t in g],[16,50,84]).round(2),'sqrt(dE/dx)',np.percentile([t[12] for t in g],[16,50,84]).round(1),'KE',np.percentile([t[3] for t in g],[16,50,84]).round(1))
d=[(min(N[(int(t[0]),int(t[1]))],key=lambda q:abs(q[0]/t[3]-1)),t) for k,t in zip(K,F) if k=='fitted, other KE/theta' and t[2]>7]
print('fitted other: KE ratio',np.percentile([q[0]/t[3] for q,t in d],[10,25,50,75,90]).round(2),'dtheta',np.percentile([q[1]-t[4] for q,t in d],[10,25,50,75,90]).round(1))
