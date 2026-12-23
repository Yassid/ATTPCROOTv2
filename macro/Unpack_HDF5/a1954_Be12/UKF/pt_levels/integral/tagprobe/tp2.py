exec(open('tagprobe.py').read().split('print(f"{\'Ex\':10s}')[0].replace("a1954_Be12_sim_{d}/reco/","a1954_Be12_sim_emb0/reco/"))
r=np.array([hit(N,t) for t in T]); print('new finder: probability that a tagged triton is fitted (KE 10-30, theta 10-42, >= 60 hits)'); print(f"{'':12s} tags  data          plain  ours   SpyralHosts")
def row(l,s,ns): k=s.sum(); p=r[s].mean(); v=[sim(d,ns) for d in ('fb','emb','embB')]; print(f"{l:12s} {k:4d}  {p:.3f}({np.sqrt(p*(1-p)/k):.3f})  "+'  '.join(f'{x:.3f}' for x in v)); return v
X=T[:,2]
row('Ex<4.3',(X>-1)&(X<4.3),['pt_gs','pt_ex3368']); row('~6',(X>5.4)&(X<6.9),['EX06000']); row('Ex<6.9',(X>-1)&(X<6.9),['pt_gs','pt_ex3368','EX06000','EX07000']); row('7-8.3',(X>7)&(X<8.3),['EX07371','EX07542']); row('8.5-12.5',(X>8.5)&(X<12.5),['EX09000','EX09560','EX10000','EX11000','EX11500'])
print('ATTPCROOT dE/dx ratio < 0.8, tagged tracks Ex<6.9:')
exec(open('pidfate.py').read().split("G=Path(")[0]); s=(F[:,2]>-1)&(F[:,2]<6.9)&(F[:,8]/np.maximum(F[:,9],1)>.6)&(F[:,10]>0); print(f'  data {(R[s]<.8).sum()} of {s.sum()} = {(R[s]<.8).mean():.3f}; sim plain .015, our hosts .050, Spyral hosts .080')
