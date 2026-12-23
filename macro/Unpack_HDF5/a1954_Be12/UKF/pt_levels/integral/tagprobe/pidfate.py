import json; from matplotlib.path import Path
exec(open('fate.py').read().split("for l,a,b in")[0])
def y(b): C,me=299.792458,.510999; p=b*C; be=p/np.hypot(p,MT); G=1/np.sqrt(1-be**2); return np.sqrt(1/be**2*np.maximum(np.log(2*me*1e6*be**2*G**2/19.2)-be**2,.3))
K=np.array(K); R=F[:,12]/y(np.maximum(F[:,13],.3))/.8923   # 1 = triton line in data
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_int/triton_12Be_int_v2.json'))['vertices'])
b=np.array([.0,.6,.7,.8,.88,1.,1.12,1.25,1.4,1.7,9]); print('ratio to triton line, bins',b)
for l,a,c in (("Ex<4.3",-1,4.3),("~6",5.4,6.9),("Ex 7-12.5",7,12.5)):
    m=(F[:,2]>a)&(F[:,2]<c); 
    for k in ('found','outside gate'): print(f'{l:10s} {k:13s}',np.histogram(R[m&(K==k)],b)[0])
rng=lambda q:(F[:,13]>q[0])&(F[:,13]<q[1])
o=(K=='outside gate')&(F[:,2]>7)
print('outside, Ex>7 by brho:'); 
for q in ((.6,.9),(.9,1.1),(1.1,1.3),(1.3,1.5),(1.5,2.5)): print(q,'n',(o&rng(q)).sum(),'ratios',np.sort(R[o&rng(q)]).round(2)); xs=[x for x in np.arange(5,60,.1) if G.contains_point((x,sum(q)/2))]; print('    gate at mid brho, ratio %.2f-%.2f'%(min(xs)/y(sum(q)/2)/.8923,max(xs)/y(sum(q)/2)/.8923) if xs else '    gate closed')
br=np.sqrt(F[:,3]**2+2*F[:,3]*MT)/299.792458; print('outside Ex>7: |brho ratio-1|>.1 ->',(abs(F[o,13]/br[o]-1)>.1).sum(),'of',o.sum())
np.savetxt('pidfate.txt',np.c_[F[:,12],F[:,13],F[:,2],[{'found':0,'outside gate':1}.get(k,2) for k in K]],fmt='%.3f')
